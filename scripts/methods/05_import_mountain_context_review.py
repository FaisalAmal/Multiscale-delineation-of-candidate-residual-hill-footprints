#!/usr/bin/env python3
"""Audit context labels and prepare missing hill-context confirmations.

Patch classes describe terrain context, not exact whole-object boundaries or
mineral potential. Flat/transition are never silently converted to hill labels.
No classifier or inventory exclusion is produced by this import step.
"""
import argparse
import hashlib
import json
import logging
import math
import shutil
import sqlite3
from pathlib import Path

import fiona
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
from rasterio.warp import Resampling
from shapely.geometry import Point, box

LOG = logging.getLogger("context_label_import")
CLASSES = {"hill", "mountain_range", "flat", "transition", "unsure"}
ALIASES = {"montain_range": "mountain_range", "mountain range": "mountain_range"}
CONFIDENCE = {"high", "medium", "low"}
FEATURES = ["relief_p95_p05_1000m", "mean_slope_p50_1000m",
            "coarse_steep_fraction_gt15deg_1000m", "mean_tri_p50_1000m",
            "relief_p95_p05_2000m", "mean_slope_p50_2000m"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")


def snapshot(source, dest):
    members = [source]
    wal = Path(str(source) + "-wal")
    if wal.exists():
        members.append(wal)
    before = {str(p): (p.stat().st_size, p.stat().st_mtime_ns) for p in members}
    for p in members:
        shutil.copy2(p, Path(str(dest) + ("-wal" if p == wal else "")))
    if before != {str(p): (p.stat().st_size, p.stat().st_mtime_ns) for p in members}:
        raise ValueError("Review changed while copying. Save edits and retry in a new output folder.")
    conn = sqlite3.connect(dest)
    try:
        if conn.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
            raise ValueError("GeoPackage snapshot failed integrity check")
        conn.execute("PRAGMA wal_checkpoint(TRUNCATE)").fetchall()
    finally:
        conn.close()


def normalize_class(value):
    text = str(value or "").strip().lower().replace("-", "_")
    text = ALIASES.get(text, text)
    if text not in CLASSES:
        raise ValueError(f"Unknown/blank manual_class {value!r}; allowed: {sorted(CLASSES)}")
    return text


def normalize_labels(frame, features):
    required = {"sample_id", "candidate_id", "manual_class", "confidence", "notes"}
    if frame.empty:
        raise ValueError("Reviewed layer has no records")
    if not required.issubset(frame.columns):
        raise ValueError(f"Missing review fields: {sorted(required - set(frame.columns))}")
    if frame.sample_id.duplicated().any() or frame.candidate_id.duplicated().any():
        raise ValueError("Review sample_id and candidate_id must be unique")
    if frame.geometry.is_empty.any() or not frame.geometry.is_valid.all():
        raise ValueError("Review contains empty or invalid geometries")
    out = frame.copy()
    out["manual_class_raw"] = out.manual_class.fillna("").astype(str)
    out["confidence_raw"] = out.confidence.fillna("").astype(str)
    out["manual_class"] = out.manual_class_raw.map(normalize_class)
    out["confidence"] = out.confidence_raw.str.strip().str.lower()
    if not out.confidence.isin(CONFIDENCE).all():
        raise ValueError("confidence must be high, medium or low for every reviewed patch")
    out["label_normalized"] = out.manual_class != out.manual_class_raw
    missing = set(out.candidate_id) - set(features.candidate_id)
    if missing:
        raise ValueError(f"Review references candidate IDs missing from descriptors: {sorted(missing)}")
    joined = out.merge(features, on="candidate_id", how="left", validate="one_to_one")
    points = gpd.points_from_xy(joined.context_point_x, joined.context_point_y, crs=out.crs)
    if not np.all([g.covers(p) for g, p in zip(joined.geometry, points)]):
        raise ValueError("A patch no longer contains its referenced candidate context point. "
                         "Recalculate features for edited geometry before assigning its label.")
    joined["binary_calibration_eligible"] = (joined.manual_class.isin(["hill", "mountain_range"])
                                               & joined.confidence.isin(["high", "medium"]))
    joined["automatic_exclusion"] = False
    return joined


def readiness(labels):
    eligible = labels[labels.binary_calibration_eligible]
    counts = eligible.manual_class.value_counts().to_dict()
    missing = [name for name in ("hill", "mountain_range") if counts.get(name, 0) == 0]
    return {"eligible_patch_counts": counts, "missing_binary_classes": missing,
            "binary_contrast_present": not missing,
            "status": "missing_confirmed_hill_examples" if missing == ["hill"] else
                      "missing_binary_class" if missing else "contrast_present_requires_screen_design",
            "classifier_fitted": False, "automatic_exclusions": 0,
            "interpretation": "Class presence is a readiness check, not proof of sample adequacy. "
                              "No model or cross-validation accuracy is estimated by this import step."}


def choose_supplemental(features, labels, retained, count=8, separation=4000):
    eligible = features[(features.retained_overlap_fraction >= .8) & (features.reviewed_fraction >= .95)
                        & (features.context_support_2000m >= .95)
                        & features.context_review_priority.between(.15, .85)
                        & features.area_m2_recalculated.between(20000, 1000000)].copy()
    retained_index = retained.sindex
    eligible["source_review_id"] = [
        int(retained.iloc[hits[0]].review_id) if len(hits := retained_index.query(
            Point(x, y), predicate="intersects")) else 0
        for x, y in zip(eligible.context_point_x, eligible.context_point_y)]
    eligible = eligible[eligible.source_review_id > 0].copy()
    if eligible.empty:
        raise ValueError("No retained examples meet the declared supplemental sampling criteria")
    eligible["sampling_stratum"] = pd.qcut(eligible.context_review_priority.rank(method="first"), 4,
                                           labels=["lower_middle", "middle_low", "middle_high", "upper_middle"])
    centres = np.asarray([[g.centroid.x, g.centroid.y] for g in labels.geometry])
    selected, used = [], set()
    groups = {}
    for group, frame in eligible.groupby("sampling_stratum", observed=True):
        frame = frame.copy()
        frame["_distance_to_stratum_median"] = abs(frame.context_review_priority - frame.context_review_priority.median())
        groups[str(group)] = frame.sort_values(["_distance_to_stratum_median", "candidate_id"])
    for _ in range(count):
        changed = False
        for group in ("lower_middle", "middle_low", "middle_high", "upper_middle"):
            for _, row in groups.get(group, pd.DataFrame()).iterrows():
                candidate = int(row.candidate_id)
                point = np.array([row.context_point_x, row.context_point_y])
                if candidate in used or np.linalg.norm(centres - point, axis=1).min() < separation:
                    continue
                if selected and min(np.linalg.norm(point - np.array([r.context_point_x, r.context_point_y]))
                                    for r in selected) < separation:
                    continue
                selected.append(row)
                used.add(candidate)
                changed = True
                break
            if len(selected) >= count:
                break
        if len(selected) >= count or not changed:
            break
    if not selected:
        raise ValueError("No supplemental example meets the declared geographical spacing")
    result = pd.DataFrame(selected).drop(columns=["_distance_to_stratum_median"], errors="ignore")
    result.insert(0, "sample_id", np.arange(101, 101 + len(result)))
    result["sampling_stratum"] = result.sampling_stratum.astype(str)
    result["selection_hint"] = "retained_example_to_confirm"
    result["manual_class"], result["confidence"], result["notes"] = "", "", ""
    result["geometry"] = [box(x - 500, y - 500, x + 500, y + 500)
                          for x, y in zip(result.context_point_x, result.context_point_y)]
    return gpd.GeoDataFrame(result, geometry="geometry", crs=labels.crs), len(eligible)


def plot_feature_space(features, labels, supplemental, out):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    pairs = [("relief_p95_p05_1000m", "coarse_steep_fraction_gt15deg_1000m",
              "1 km neighbourhood relief (P95−P05, m)", "Fraction of coarse mean-slope cells >15°"),
             ("relief_p95_p05_1000m", "mean_slope_p50_1000m",
              "1 km neighbourhood relief (P95−P05, m)", "Median coarse mean slope (degrees)")]
    styles = {"mountain_range": ("#ae3b3b", "^", "Mountain range: confirmed context"),
              "flat": ("#4e6478", "s", "Flat: confirmed context"),
              "transition": ("#e0a12a", "D", "Transition: low confidence"),
              "hill": ("#20865e", "o", "Hill: confirmed context"),
              "unsure": ("#777777", "x", "Unsure")}
    for ax, (x, y, xlabel, ylabel) in zip(axes, pairs):
        ax.scatter(features[x], features[y], s=5, color="#bcbcbc", alpha=.22, label="All candidate contexts")
        for label, frame in labels.groupby("manual_class"):
            colour, marker, title = styles[label]
            ax.scatter(frame[x], frame[y], s=65, color=colour, marker=marker, edgecolors="white", linewidth=.5, label=title)
        ax.scatter(supplemental[x], supplemental[y], s=65, facecolors="none", edgecolors="black",
                   marker="o", label="Supplemental examples: unlabelled")
        for _, row in supplemental.iterrows():
            ax.annotate(str(int(row.sample_id)), (row[x], row[y]), xytext=(4, 5), textcoords="offset points", fontsize=7)
        ax.set_xlabel(xlabel); ax.set_ylabel(ylabel); ax.grid(alpha=.15)
    axes[0].legend(fontsize=7, loc="upper left")
    headline = ("Context review: terrain extremes are labelled; confirmed hill contexts are still missing"
                if not labels.manual_class.eq("hill").any() else "Context labels and supplemental review examples")
    fig.suptitle(headline + "\nThese selected examples are development data, not an independent validation sample", fontsize=11)
    fig.savefig(out / "label_feature_space.png", dpi=220)
    plt.close(fig)


def plot_supplemental(root, tile, patches, targets, retained, out):
    ncols = 4
    nrows = math.ceil(len(patches) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(14, 3.9 * nrows), constrained_layout=True, squeeze=False)
    with rasterio.open(root / f"01_data/prepared/dem/{tile}.tif") as source:
        for ax, (_, row) in zip(axes.ravel(), patches.iterrows()):
            b = row.geometry.bounds
            transform = from_origin(b[0], b[3], 8, 8)
            with WarpedVRT(source, crs=patches.crs, transform=transform, width=125, height=125,
                           dtype="float32", nodata=np.nan, resampling=Resampling.bilinear) as vrt:
                dem = vrt.read(1, masked=True).filled(np.nan)
            ax.imshow(dem, extent=[b[0], b[2], b[1], b[3]], cmap="terrain", origin="upper")
            targets[targets.sample_id == row.sample_id].boundary.plot(ax=ax, color="#00d9e0", linewidth=1.2)
            near = retained.iloc[retained.sindex.query(row.geometry, predicate="intersects")]
            if len(near):
                near.boundary.plot(ax=ax, color="#f6dc32", linewidth=.6)
            ax.set_xlim(b[0], b[2]); ax.set_ylim(b[1], b[3])
            ax.xaxis.set_major_locator(MaxNLocator(3)); ax.yaxis.set_major_locator(MaxNLocator(3))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v/1000:.1f}"))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v/1000:.1f}"))
            ax.tick_params(labelsize=7)
            ax.set_title(f"Sample {int(row.sample_id)} | candidate {int(row.candidate_id)}\nContext relief {row.relief_p95_p05_1000m:.0f} m; mean-slope median {row.mean_slope_p50_1000m:.1f}°", fontsize=8)
            ax.set_xlabel("Easting (km)", fontsize=8)
        for ax in axes.ravel()[len(patches):]:
            ax.set_visible(False)
    fig.suptitle("Supplemental retained examples to confirm — class fields intentionally empty\nCyan: target candidate; yellow: previous retained footprints; colours show local elevation", fontsize=12)
    fig.savefig(out / "hill_confirmation_overview.png", dpi=200)
    plt.close(fig)


def run(args):
    root, experiment, source, out = args.root.resolve(), args.experiment.resolve(), args.audit_gpkg.resolve(), args.out.resolve()
    if not source.is_file():
        raise ValueError(f"Reviewed GeoPackage not found: {source}")
    if out.exists() and any(out.iterdir()):
        raise ValueError("Choose a new output folder; existing label imports are not overwritten")
    for name in ("candidate_context_descriptors.csv", "candidate_context.gpkg", "review_reference.gpkg"):
        if not (experiment / name).is_file():
            raise ValueError(f"Missing experiment input: {experiment/name}")
    out.mkdir(parents=True, exist_ok=True)
    (out / "inputs").mkdir()
    handler = logging.FileHandler(out / "label_import.log", encoding="utf-8")
    LOG.addHandler(handler)
    try:
        snap = out / "inputs/mountain_context_review.gpkg"
        snapshot(source, snap)
        labels = gpd.read_file(snap, layer=args.audit_layer, engine="fiona")
        if labels.crs is None or not labels.crs.is_projected:
            raise ValueError("Reviewed patches need a declared projected CRS")
        mapped = gpd.read_file(experiment / "candidate_context.gpkg", layer="context_candidates", engine="fiona")
        labels = labels.to_crs(mapped.crs)
        features = pd.read_csv(experiment / "candidate_context_descriptors.csv")
        if features.candidate_id.duplicated().any():
            raise ValueError("Candidate descriptors contain duplicate IDs")
        normalized = normalize_labels(labels, features)
        normalized.to_file(out / "reviewed_context_labels.gpkg", layer="reviewed_context", driver="GPKG", engine="fiona")
        normalized.drop(columns="geometry").to_csv(out / "reviewed_context_features.csv", index=False)
        state = readiness(normalized)
        LOG.info("Imported classes: %s; readiness: %s", normalized.manual_class.value_counts().to_dict(), state["status"])
        summaries = []
        for label, frame in normalized.groupby("manual_class"):
            for feature in FEATURES:
                values = frame[feature].dropna()
                summaries.append({"manual_class": label, "feature": feature, "label_count": len(frame),
                                  "finite_feature_count": len(values), "minimum": values.min(),
                                  "median": values.median(), "maximum": values.max()})
        pd.DataFrame(summaries).to_csv(out / "label_feature_summary.csv", index=False)
        retained = gpd.read_file(experiment / "review_reference.gpkg", engine="fiona")
        supplemental, eligible_count = choose_supplemental(features, normalized, retained,
                                                         args.supplemental_count, args.minimum_spacing_m)
        targets = mapped.set_index("candidate_id").loc[supplemental.candidate_id].reset_index()
        targets = targets[["candidate_id", "geometry"]].merge(supplemental.drop(columns="geometry"), on="candidate_id", validate="one_to_one")
        targets = gpd.GeoDataFrame(targets, geometry="geometry", crs=mapped.crs)
        path = out / "hill_confirmation_review.gpkg"
        patch_fields = ["sample_id", "candidate_id", "source_review_id", "sampling_stratum", "selection_hint",
                        "manual_class", "confidence", "notes", "geometry"]
        supplemental[patch_fields].to_file(path, layer="review_patches", driver="GPKG", engine="fiona")
        targets[["sample_id", "candidate_id", "source_review_id", "area_m2_recalculated", "geometry"]].to_file(
            path, layer="target_candidates", driver="GPKG", engine="fiona")
        owners = retained[retained.review_id.isin(supplemental.source_review_id)]
        owners.to_file(path, layer="retained_reference", driver="GPKG", engine="fiona")
        plot_feature_space(features, normalized, supplemental, out)
        plot_supplemental(root, args.tile, supplemental, targets, retained, out)
        report = {"status": "complete", "reviewed_patch_count": len(normalized),
                  "class_counts": {str(k): int(v) for k, v in normalized.manual_class.value_counts().items()},
                  "confidence_counts": {str(k): int(v) for k, v in normalized.confidence.value_counts().items()},
                  "normalized_label_count": int(normalized.label_normalized.sum()),
                  "blank_notes_count": int(normalized.notes.fillna("").str.strip().eq("").sum()),
                  "readiness": state, "supplemental_patch_count": len(supplemental),
                  "eligible_retained_candidates": eligible_count, "minimum_spacing_m": args.minimum_spacing_m,
                  "selection": "Retained overlap >=0.8; reviewed fraction >=0.95; 2 km support >=0.95; "
                               "context priority 0.15..0.85; area 20000..1000000 m2; representative point inside retained reference; "
                               "four middle-context strata, with blank classes and no automatic hill assignment.",
                  "missing_2km_relief_sample_ids": normalized.loc[normalized.relief_p95_p05_2000m.isna(), "sample_id"].astype(int).tolist(),
                  "source_gpkg": str(source), "source_sha256": sha(source), "snapshot_sha256": sha(snap),
                  "descriptor_sha256": sha(experiment / "candidate_context_descriptors.csv"), "code_sha256": sha(Path(__file__)),
                  "limits": ["Eight selected terrain extremes and two flat controls do not estimate hill retention.",
                             "Patch labels describe the local landscape setting, not the complete candidate polygon or exact natural boundaries.",
                             "Transition/low-confidence labels are retained, not forced into a binary class.",
                             "Flat is a separate morphology class, not a positive hill example.",
                             "Sampled classes follow deliberate terrain-based selection; apparent separation is not independent validation.",
                             "No model, probability, threshold optimization, validation accuracy or inventory exclusion was produced."]}
        save_json(out / "label_import_report.json", report)
        opening = ("The label import is complete. The hill-versus-mountain screen is not fitted because the current patch labels contain no confirmed hill contexts."
                   if state["status"] == "missing_confirmed_hill_examples" else
                   "The label import is complete. This import step does not fit a screen; consult readiness in label_import_report.json for available classes.")
        text = ["# Reviewed mountain-context labels", "", opening, "",
                f"Imported: {report['class_counts']}. Confidence: {report['confidence_counts']}.",
                "The spelling montain_range was normalized to mountain_range only in derived outputs. Original values are retained in manual_class_raw and the source file is unchanged. Flat is preserved as a separate class. Blank notes were accepted.", "",
                "## What the labels establish", "", "The selected high-context examples were confirmed as mountain range. The low-context controls were labelled flat. Two previously retained examples were labelled low-confidence transition at the landscape-context scale. Those transition labels do not automatically invalidate their detailed retained footprints.",
                "This is consistent with the first sample's deliberate focus on extremes. It does not establish a terrain cutoff that preserves genuine hills, nor a held-out validation score.", "",
                "## Next action", "", f"Open hill_confirmation_review.gpkg and add review_patches, target_candidates and retained_reference. There are {len(supplemental)} supplemental patches, with sample IDs 101 onward. Labels are blank; they are retained examples to confirm, not automatic hill labels.",
                "For each patch, classify the landscape setting of the central outlined candidate: hill, mountain_range, flat, transition or unsure. Hill means a bounded hill or ridge with identifiable lower adjoining terrain; surrounding flat ground is compatible with this setting. Do not label a context flat just because much of the square is flat if the central object is a clear hill. Flat applies where no distinct hill form is supported at the target location. Use transition/unsure for mixed or ambiguous settings.",
                "Fill confidence (high/medium/low), and notes when they help explain the judgment. Do not force hill because the example came from the retained review. The square is a context window, not a proposed landform boundary. Large target candidates may extend beyond it; inspect their full outline and neighbours.",
                "Save this supplemental file and provide its path. The original twelve patches and 1728 retained footprints do not need to be redrawn. Confirmed hill contexts are needed before testing how safely a screen could exclude mountain settings. Later checks must remain geographically separate from calibration data.", "",
                "## Files", "", "- reviewed_context_labels.gpkg / reviewed_context_features.csv: normalized labels linked to existing context descriptors.",
                "- label_feature_summary.csv / label_feature_space.png: descriptive distributions, not classifier accuracy.",
                "- hill_confirmation_review.gpkg / hill_confirmation_overview.png: targeted supplemental review.",
                "- label_import_report.json: provenance, readiness, missing support and interpretation limits.", "",
                "## Limits", ""] + ["- " + item for item in report["limits"]]
        (out / "LABEL_IMPORT_RESULTS.md").write_text("\n".join(text), encoding="utf-8")
        LOG.info("Complete: %d supplemental contexts; no classifier or exclusions", len(supplemental))
        return report
    finally:
        LOG.removeHandler(handler)
        handler.close()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--tile", default="tile_5-6")
    p.add_argument("--experiment", type=Path, required=True)
    p.add_argument("--audit-gpkg", type=Path, required=True)
    p.add_argument("--audit-layer", default="review_patches")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--supplemental-count", type=int, default=8)
    p.add_argument("--minimum-spacing-m", type=float, default=4000)
    args = p.parse_args()
    if not 1 <= args.supplemental_count <= 20 or not math.isfinite(args.minimum_spacing_m) or args.minimum_spacing_m <= 0:
        p.error("supplemental-count must be 1..20; minimum-spacing-m must be finite and positive")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    try:
        run(args)
    except Exception:
        LOG.exception("Context label import failed")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
