#!/usr/bin/env python3
"""Prototype context screen from explicit manual patch labels.

Twelve deliberately selected binary examples support a development contrast,
not independent validation or calibrated range probabilities. Flat, transition
and unsure labels are preserved. No source geometry or inventory is deleted.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import logging
import math
from pathlib import Path

import geopandas as gpd
import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
import scipy
import shapely
import sklearn
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
from rasterio.warp import Resampling
from scipy.spatial import Delaunay, QhullError
from shapely.geometry import Point
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, confusion_matrix
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

LOG = logging.getLogger("mountain_context_screen")
FEATURES = ["relief_p95_p05_1000m", "coarse_steep_fraction_gt15deg_1000m"]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for b in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")


def new_model():
    return make_pipeline(StandardScaler(), LogisticRegression(
        C=1.0, class_weight="balanced", solver="lbfgs", penalty="l2", max_iter=2000, random_state=42))


def score(model, values):
    return model.predict_proba(values)[:, list(model.classes_).index(1)]


def in_feature_hull(model, training, values):
    """Geometric interpolation support; not density, calibration or certainty."""
    scaler = model.named_steps["standardscaler"]
    a = scaler.transform(training)
    b = scaler.transform(values)
    try:
        return Delaunay(a).find_simplex(b, tol=1e-8) >= 0
    except QhullError:
        return np.zeros(len(b), dtype=bool)


def buffered_training_mask(xy, held_out, buffer_m):
    distances = np.linalg.norm(xy - xy[held_out], axis=1)
    return distances > buffer_m


def development_checks(training, buffer_m, out):
    xy = training[["context_point_x", "context_point_y"]].to_numpy()
    y = training.manual_class.eq("mountain_range").astype(int).to_numpy()
    rows = []
    for k in range(len(training)):
        mask = buffered_training_mask(xy, k, buffer_m)
        counts = np.bincount(y[mask], minlength=2)
        row = {"held_out_sample_id": int(training.iloc[k].sample_id),
               "held_out_class": training.iloc[k].manual_class, "train_hill": int(counts[0]),
               "train_range": int(counts[1]), "buffered_out_other_samples": int((~mask).sum() - 1),
               "training_sample_ids": ",".join(map(str, training.loc[mask, "sample_id"].astype(int))),
               "buffer_m": buffer_m}
        if min(counts) < 2:
            row.update(status="skipped_insufficient_class", range_score=np.nan,
                       predicted_range=np.nan, inside_fold_feature_hull=False)
        else:
            model = new_model().fit(training.loc[mask, FEATURES], y[mask])
            held = training.iloc[[k]][FEATURES]
            value = float(score(model, held)[0])
            row.update(status="checked", range_score=value, predicted_range=int(value >= .5),
                       inside_fold_feature_hull=bool(in_feature_hull(model, training.loc[mask, FEATURES], held)[0]))
            # Save train-only scaling so preprocessing leakage can be audited.
            for name, mean in zip(FEATURES, model.named_steps["standardscaler"].mean_):
                row["train_mean_" + name] = float(mean)
        rows.append(row)
    frame = pd.DataFrame(rows)
    frame.to_csv(out / "buffered_development_checks.csv", index=False)
    good = frame[frame.status == "checked"]
    if len(good):
        truth = good.held_out_class.eq("mountain_range").astype(int)
        predicted = good.predicted_range.astype(int)
        confusion = confusion_matrix(truth, predicted, labels=[0, 1])
        results = {"checked_samples": len(good), "skipped_samples": len(frame) - len(good),
                   "forced_binary_balanced_accuracy_at_05": float(balanced_accuracy_score(truth, predicted)),
                   "confusion_rows_hill_range_columns_hill_range": confusion.tolist(),
                   "inside_fold_feature_hull_count": int(good.inside_fold_feature_hull.sum()),
                   "buffer_m": buffer_m,
                   "interpretation": "Buffered leave-one-reviewed-location-out development check. "
                                     "Labels were selected using terrain features and are not an untouched test. "
                                     "Scores at 0.5 force a binary decision even when feature support is absent; "
                                     "this is not production performance or calibrated uncertainty."}
    else:
        results = {"checked_samples": 0, "skipped_samples": len(frame), "buffer_m": buffer_m,
                   "interpretation": "No fold had sufficient classes after buffering."}
    save_json(out / "development_check_report.json", results)
    return results


def coarse_grids(root, tile, experiment):
    with rasterio.open(experiment / "sigma_500/seed_regions.tif") as s:
        profile = s.profile
    transform = from_origin(profile["transform"].c, profile["transform"].f, 100, 100)
    width = math.ceil(profile["width"] * profile["transform"].a / 100)
    height = math.ceil(profile["height"] * abs(profile["transform"].e) / 100)
    with rasterio.open(root / f"01_data/prepared/dem/{tile}.tif") as source:
        with WarpedVRT(source, crs=profile["crs"], transform=profile["transform"], width=profile["width"],
                       height=profile["height"], dtype="float32", nodata=np.nan, resampling=Resampling.bilinear) as native:
            with WarpedVRT(native, crs=profile["crs"], transform=transform, width=width, height=height,
                           dtype="float32", nodata=np.nan, resampling=Resampling.average) as coarse:
                elevation = coarse.read(1, masked=True).filled(np.nan)
    with rasterio.open(root / f"01_data/prepared/terrain/{tile}/slope.tif") as source:
        if (source.shape, source.transform, source.crs) != ((profile["height"], profile["width"]), profile["transform"], profile["crs"]):
            raise ValueError("Slope grid differs from the seed grid")
        with WarpedVRT(source, crs=profile["crs"], transform=transform, width=width, height=height,
                       dtype="float32", nodata=np.nan, resampling=Resampling.average) as coarse:
            slope = coarse.read(1, masked=True).filled(np.nan)
    return elevation, slope, transform, profile["crs"]


def local_context(points, elevation, slope, transform):
    """Exact original 1 km disk recipe on the same 100 m averaged rasters."""
    inv = ~transform
    rows = []
    for x, y in points:
        col, row = inv * (x, y)
        col, row = int(col), int(row)
        r0, r1 = max(0, row - 10), min(elevation.shape[0], row + 11)
        c0, c1 = max(0, col - 10), min(elevation.shape[1], col + 11)
        if r1 <= r0 or c1 <= c0:
            rows.append({FEATURES[0]: np.nan, FEATURES[1]: np.nan, "context_support": 0.0})
            continue
        yy, xx = np.ogrid[r0:r1, c0:c1]
        disk = (yy - row)**2 + (xx - col)**2 <= 100
        z = elevation[r0:r1, c0:c1]
        good = disk & np.isfinite(z)
        support = float(good.sum() / 317)
        values = slope[r0:r1, c0:c1][good]
        values = values[np.isfinite(values)]
        if support >= .8 and len(values):
            rows.append({FEATURES[0]: float(np.percentile(z[good], 95) - np.percentile(z[good], 5)),
                         FEATURES[1]: float(np.mean(values > 15)), "context_support": support})
        else:
            rows.append({FEATURES[0]: np.nan, FEATURES[1]: np.nan, "context_support": support})
    return pd.DataFrame(rows)


def interior_points(geometry, initial, transform, max_points):
    """Deterministic spatial sample, deduplicated by coarse context cell."""
    inv = ~transform
    xmin, ymin, xmax, ymax = geometry.bounds
    c0, r1 = inv * (xmin, ymin)
    c1, r0 = inv * (xmax, ymax)
    cc = np.arange(math.floor(c0), math.ceil(c1) + 1)
    rr = np.arange(math.floor(r0), math.ceil(r1) + 1)
    xx, yy = np.meshgrid(transform.c + (cc + .5)*100, transform.f - (rr + .5)*100)
    keep = shapely.contains_xy(geometry, xx.ravel(), yy.ravel())
    choices = np.column_stack([xx.ravel()[keep], yy.ravel()[keep]])
    result = [np.asarray(initial, dtype=float)]
    if len(choices):
        ids = np.linspace(0, len(choices) - 1, min(len(choices), max_points * 2), dtype=int)
        seen = {tuple(np.floor(inv * tuple(result[0])).astype(int))}
        for p in choices[ids]:
            key = tuple(np.floor(inv * tuple(p)).astype(int))
            if key not in seen:
                result.append(p)
                seen.add(key)
            if len(result) >= max_points:
                break
    return np.asarray(result)


def whole_object_result(samples, score_threshold=.8):
    valid = np.isfinite(samples.range_score)
    finite = int(valid.sum())
    supported_range = valid & samples.inside_feature_hull & (samples.range_score >= score_threshold)
    n = len(samples)
    fraction = float(supported_range.sum() / finite) if finite else 0.0
    good = n >= 3 and finite / max(n, 1) >= .8 and fraction >= .8
    return {"context_sample_count": n, "valid_context_sample_count": finite,
            "supported_range_sample_fraction": fraction,
            "whole_range_context_supported": bool(good),
            "object_context_check": "mostly_range_samples" if good else
                                    "insufficient_samples" if n < 3 or finite / max(n, 1) < .8 else
                                    "heterogeneous_or_extrapolated"}


def classify_candidates(frame, high=.8, low=.2):
    result = frame.copy()
    finite = result.range_score.notna()
    result["screen_state"] = "missing_context"
    result.loc[finite, "screen_state"] = "outside_reviewed_feature_hull"
    supported = finite & result.inside_feature_hull
    result.loc[supported, "screen_state"] = "context_uncertain"
    result.loc[supported & (result.range_score <= low), "screen_state"] = "non_range_context_unresolved"
    result.loc[finite & ~result.inside_feature_hull & (result.range_score >= high), "screen_state"] = "high_score_extrapolation"
    nominated = supported & (result.range_score >= high)
    result.loc[nominated, "screen_state"] = "range_context_needs_review"
    confirmed = nominated & result.whole_range_context_supported
    conflict = confirmed & (result.retained_overlap_fraction > .1)
    result.loc[confirmed & ~conflict, "screen_state"] = "range_context_candidate"
    result.loc[conflict, "screen_state"] = "range_retained_conflict"
    # Explicit patch contexts are retained as metadata, not whole-object truth.
    for label in ("hill", "mountain_range", "flat", "transition", "unsure"):
        result.loc[result.manual_context_class.eq(label), "screen_state"] = "reviewed_" + label + "_context"
    result["range_candidate_flag"] = confirmed & ~conflict
    explicit_other = result.manual_context_class.isin(["hill", "flat", "transition", "unsure"])
    result.loc[explicit_other, "range_candidate_flag"] = False
    result["range_retained_conflict"] = conflict
    result["automatic_exclusion"] = False
    return result


def model_plot(training, all_labels, model, checks, out):
    a, b = FEATURES
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    xx, yy = np.meshgrid(np.linspace(0, 620, 250), np.linspace(0, 1, 150))
    values = pd.DataFrame({a: xx.ravel(), b: yy.ravel()})
    zz = score(model, values).reshape(xx.shape)
    supported = in_feature_hull(model, training[FEATURES], values).reshape(xx.shape)
    zz = np.ma.masked_where(~supported, zz)
    im = axes[0].contourf(xx, yy, zz, levels=np.linspace(0, 1, 11), cmap="RdBu_r", alpha=.65)
    axes[0].contour(xx, yy, zz, levels=[.2, .5, .8], colors="grey", linewidths=.7)
    styles = {"hill": ("o", "#176b40"), "mountain_range": ("^", "#aa2530"),
              "flat": ("s", "#333333"), "transition": ("D", "#dc9a26"), "unsure": ("x", "#5b529b")}
    for label, group in all_labels.groupby("manual_class"):
        marker, colour = styles[label]
        axes[0].scatter(group[a], group[b], s=55, marker=marker, c=colour, label=label)
    axes[0].set_xlabel("1 km context relief (P95−P05, m)")
    axes[0].set_ylabel("Coarse mean-slope cells >15° (fraction)")
    axes[0].legend(fontsize=8)
    axes[0].set_title("Prototype score surface; empty feature space is unverified", fontsize=10)
    fig.colorbar(im, ax=axes[0], label="Uncalibrated range model score")
    tested = pd.read_csv(out / "buffered_development_checks.csv")
    visible = tested[tested.status == "checked"].reset_index(drop=True)
    for index, row in visible.iterrows():
        colour = "#aa2530" if row.held_out_class == "mountain_range" else "#176b40"
        axes[1].scatter(index + 1, row.range_score, color=colour,
                        marker="o" if row.inside_fold_feature_hull else "x", s=50)
    axes[1].axhline(.5, color="grey", linestyle="--", linewidth=.7)
    axes[1].set_ylim(-.03, 1.03)
    # Ordinal positions prevent a large empty 12..101 interval in the display.
    axes[1].set_xlabel("Reviewed sample ID")
    axes[1].set_xticks(np.arange(1, len(visible) + 1), visible.held_out_sample_id.astype(int).astype(str), rotation=45)
    axes[1].set_ylabel("Buffered held-location range score")
    axes[1].set_title("Development checks only; x = outside fold feature hull", fontsize=10)
    fig.suptitle("Tile 5–6: 4 confirmed hill and 8 mountain-range contexts\nDeliberately selected small sample; no independent validation or inventory deletions", fontsize=12)
    fig.savefig(out / "prototype_diagnostics.png", dpi=220)
    plt.close(fig)


def load_helper(path):
    spec = importlib.util.spec_from_file_location("context_label_helper", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(args):
    root, experiment, out = args.root.resolve(), args.experiment.resolve(), args.out.resolve()
    helper_path = args.import_script.resolve()
    helper = load_helper(helper_path)
    descriptors = experiment / "candidate_context_descriptors.csv"
    vectors = experiment / "candidate_context.gpkg"
    sources = [args.first_review.resolve(), args.hill_review.resolve()]
    for p in [helper_path, descriptors, vectors, *sources]:
        if not p.is_file():
            raise ValueError(f"Missing input: {p}")
    if out.exists() and any(out.iterdir()):
        raise ValueError("Use a new experiment output folder; existing screens are not overwritten")
    out.mkdir(parents=True, exist_ok=True)
    (out / "inputs").mkdir()
    handler = logging.FileHandler(out / "screen.log", encoding="utf-8")
    LOG.addHandler(handler)
    try:
        features = pd.read_csv(descriptors)
        objects = gpd.read_file(vectors, layer="context_candidates", engine="fiona")
        if len(objects) != len(features) or not np.array_equal(objects.candidate_id, features.candidate_id):
            raise ValueError("Candidate vector and descriptor order/IDs differ")
        imported = []
        source_info = []
        for k, source in enumerate(sources, start=1):
            snap = out / "inputs" / source.name
            helper.snapshot(source, snap)
            labels = gpd.read_file(snap, layer="review_patches", engine="fiona").to_crs(objects.crs)
            normalized = helper.normalize_labels(labels, features)
            normalized["source_collection"] = "initial_context" if k == 1 else "hill_confirmation"
            imported.append(normalized)
            members = [source] + ([Path(str(source) + "-wal")] if Path(str(source) + "-wal").exists() else [])
            source_info.append({"source": str(source), "snapshot_sha256": sha(snap),
                                "source_members": {str(p): sha(p) for p in members}})
        combined = gpd.GeoDataFrame(pd.concat(imported, ignore_index=True), geometry="geometry", crs=objects.crs)
        if combined.candidate_id.duplicated().any() or combined.sample_id.duplicated().any():
            raise ValueError("Combined reviews have duplicate candidate/sample IDs; resolve revisions explicitly")
        combined.drop(columns="geometry").to_csv(out / "combined_review_features.csv", index=False)
        training = combined[combined.binary_calibration_eligible & combined[FEATURES].notna().all(axis=1)].copy().reset_index(drop=True)
        y = training.manual_class.eq("mountain_range").astype(int).to_numpy()
        if min(np.bincount(y, minlength=2)) < 3:
            raise ValueError("Prototype requires at least three explicit hill and range contexts each; no provisional labels substituted")
        LOG.info("Combined classes %s; binary training %s", combined.manual_class.value_counts().to_dict(), training.manual_class.value_counts().to_dict())
        checks = development_checks(training, args.cv_buffer_m, out)
        model = new_model().fit(training[FEATURES], y)
        joblib.dump(model, out / "prototype_context_model.joblib")
        scaler, logistic = model.named_steps["standardscaler"], model.named_steps["logisticregression"]
        model_info = {"features": FEATURES, "classes": {"0": "hill_context", "1": "mountain_range_context"},
                      "standardization_mean": scaler.mean_.tolist(), "standardization_scale": scaler.scale_.tolist(),
                      "standardized_coefficients": logistic.coef_[0].tolist(), "intercept": float(logistic.intercept_[0]),
                      "C": 1, "penalty": "l2", "class_weight": "balanced", "score_thresholds": [args.low_score, args.high_score],
                      "score_calibrated": False, "cv_buffer_m": args.cv_buffer_m,
                      "binary_training_patch_counts": training.manual_class.value_counts().astype(int).to_dict()}
        save_json(out / "model_specification.json", model_info)
        result = features.copy()
        finite = result[FEATURES].notna().all(axis=1)
        result["range_score"] = np.nan
        result["inside_feature_hull"] = False
        result.loc[finite, "range_score"] = score(model, result.loc[finite, FEATURES])
        result.loc[finite, "inside_feature_hull"] = in_feature_hull(model, training[FEATURES], result.loc[finite, FEATURES])
        result["manual_context_class"] = ""
        result["manual_context_confidence"] = ""
        result["review_sample_id"] = 0
        for _, row in combined.iterrows():
            mask = result.candidate_id.eq(row.candidate_id)
            result.loc[mask, "manual_context_class"] = row.manual_class
            result.loc[mask, "manual_context_confidence"] = row.confidence
            result.loc[mask, "review_sample_id"] = int(row.sample_id)
        elevation, slope, transform, crs = coarse_grids(root, args.tile, root / "03_runs/pilot" / args.tile)
        check_features = local_context(training[["context_point_x", "context_point_y"]].to_numpy(), elevation, slope, transform)
        if not np.allclose(check_features[FEATURES], training[FEATURES], rtol=0, atol=.005, equal_nan=True):
            raise ValueError("Recomputed context features disagree with saved descriptors; check DEM/terrain provenance")
        result["context_sample_count"] = 0
        result["valid_context_sample_count"] = 0
        result["supported_range_sample_fraction"] = np.nan
        result["whole_range_context_supported"] = False
        result["object_context_check"] = "not_range_nominated"
        point_records = []
        nominations = result.index[result.range_score >= args.high_score]
        for index in nominations:
            row = result.loc[index]
            geometry = objects.iloc[index].geometry
            points = interior_points(geometry, [row.context_point_x, row.context_point_y], transform, args.max_object_samples)
            samples = local_context(points, elevation, slope, transform)
            valid = samples[FEATURES].notna().all(axis=1)
            samples["range_score"] = np.nan
            samples["inside_feature_hull"] = False
            if valid.any():
                samples.loc[valid, "range_score"] = score(model, samples.loc[valid, FEATURES])
                samples.loc[valid, "inside_feature_hull"] = in_feature_hull(model, training[FEATURES], samples.loc[valid, FEATURES])
            summary = whole_object_result(samples, args.high_score)
            for name, value in summary.items():
                result.loc[index, name] = value
            for k, sample in samples.iterrows():
                point_records.append({**sample.to_dict(), "candidate_id": int(row.candidate_id),
                                      "object_sample_id": int(k + 1), "geometry": Point(points[k])})
            LOG.info("Candidate %d: %d locations; supported range fraction %.2f", row.candidate_id, len(samples), summary["supported_range_sample_fraction"])
        result = classify_candidates(result, args.high_score, args.low_score)
        result.to_csv(out / "candidate_context_screen.csv", index=False)
        mapped = gpd.GeoDataFrame(result, geometry=objects.geometry.values, crs=objects.crs)
        output = out / "context_screening.gpkg"
        mapped.to_file(output, layer="all_candidates", driver="GPKG", engine="fiona")
        mapped[mapped.range_candidate_flag].to_file(output, layer="range_context_candidates", driver="GPKG", engine="fiona")
        mapped[(mapped.range_score >= args.high_score) & ~mapped.range_candidate_flag].to_file(
            output, layer="range_context_needs_review", driver="GPKG", engine="fiona")
        mapped[mapped.screen_state.eq("non_range_context_unresolved")].to_file(
            output, layer="non_range_context_unresolved", driver="GPKG", engine="fiona")
        combined.to_file(output, layer="reviewed_contexts", driver="GPKG", engine="fiona")
        if point_records:
            gpd.GeoDataFrame(point_records, geometry="geometry", crs=objects.crs).to_file(
                output, layer="object_context_samples", driver="GPKG", engine="fiona")
        model_plot(training, combined, model, checks, out)
        report = {"status": "complete", "combined_patch_count": len(combined),
                  "class_counts": {str(k): int(v) for k, v in combined.manual_class.value_counts().items()},
                  "training_counts": model_info["binary_training_patch_counts"], "development_checks": checks,
                  "candidate_count": len(result), "range_score_nominations": len(nominations),
                  "range_context_candidate_count": int(result.range_candidate_flag.sum()),
                  "range_retained_conflict_count": int(result.range_retained_conflict.sum()),
                  "object_sample_point_count": len(point_records),
                  "screen_state_counts": {str(k): int(v) for k, v in result.screen_state.value_counts().items()},
                  "automatic_exclusions": 0, "source_reviews": source_info,
                  "code_sha256": sha(Path(__file__)), "import_helper_sha256": sha(helper_path),
                  "descriptor_sha256": sha(descriptors), "candidate_vector_sha256": sha(vectors),
                  "library_versions": {m.__name__: m.__version__ for m in (np, pd, sklearn, scipy, rasterio, gpd, shapely)},
                  "limits": ["Only 12 binary training locations, deliberately selected; no untouched external test.",
                             "Buffered development checks cannot undo feature-based selection bias or establish transfer accuracy.",
                             "A low range score does not distinguish a hill from flat ground; explicit flat/unsure/transition labels are preserved.",
                             "Feature-hull support is geometric interpolation only; the large gap between reviewed classes remains unverified.",
                             "At most 25 coarse-context interior points per nominated polygon are sampled; this is not exhaustive whole-object proof.",
                             "Scores are uncalibrated; no bauxite potential, grade, ore or residual genesis is predicted.",
                             "Range flags are review candidates in a separate file. No source inventory geometry was removed or changed."]}
        save_json(out / "context_screen_report.json", report)
        text = ["# Provisional mountain-context screen", "", "This is a small development prototype, not a validated residual-hill classifier or an automatic inventory update.", "",
                f"Combined patch classes: {report['class_counts']}. Binary fit: {report['training_counts']}. Flat, transition and unsure were not assigned binary training labels.",
                f"Applied to {len(result)} original 500 m candidates: {len(nominations)} high-score contexts, {report['range_context_candidate_count']} candidates passing the provisional within-object support checks, and zero automatic exclusions.", "",
                "## Open in QGIS", "", "Open context_screening.gpkg. Start with range_context_candidates and range_context_needs_review over the DEM and retained footprints. Use object_context_samples to inspect within-polygon variation. all_candidates contains all original geometries and context flags. non_range_context_unresolved is not a hill inventory or acceptance layer.",
                "reviewed_contexts preserves all twenty explicit context labels. Patch review labels apply locally, not necessarily to the full extent of a large candidate. Four unsure labels remain unsure, including their flat-versus-hill notes.", "",
                "## Development check", "",
                f"Checked {checks['checked_samples']} held locations with a {args.cv_buffer_m:g} m buffer; {checks['skipped_samples']} skipped. "
                f"Forced binary balanced accuracy at score 0.5: {checks.get('forced_binary_balanced_accuracy_at_05', float('nan')):.3f}. "
                f"Only {checks.get('inside_fold_feature_hull_count', 0)} checked locations were inside their fold's training-feature hull.",
                "A strong or perfect forced binary score here reflects a very small, feature-selected contrast. It does not establish generalization. Inspect fold feature-hull flags and buffering details, not only the forced score.", "",
                "## Model and safeguards", "", "Two 1 km descriptors are used: robust elevation relief and fraction of 100 m mean-slope cells over 15 degrees. StandardScaler and L2 logistic regression (C=1, class_weight=balanced) are fitted inside each development fold. No hyperparameter or score-threshold search was performed. The default held-location buffer is 2.5 km, exceeding the two 1 km context circles plus coarse-cell and native derivative margins. This does not guarantee independence of geology or longer-range spatial correlation.",
                "The final model is refitted on the twelve binary examples. Scores >=0.8 are provisional range nominations; scores <=0.2 indicate low range score, not confirmed hills. Geometric support is checked against the joint training-feature convex hull. High scores outside it are extrapolation flags, not automatic exclusions.",
                "Nominated polygons are checked at up to 25 deterministic interior context locations. A provisional range flag requires at least three points, 80% valid context coverage and 80% supported high-score samples. A retained overlap over 10% diverts a flag to conflict review. These declared safeguards are exploratory, not validated optimal thresholds.", "",
                "## Files", "", "- context_screen_report.json: complete counts, provenance and limits.",
                "- combined_review_features.csv: all explicit labels and the exact descriptors used.",
                "- buffered_development_checks.csv: held-out sample, training IDs, buffering and train-only scaler means.",
                "- model_specification.json and prototype_context_model.joblib: reproducible model; uncalibrated development use.",
                "- prototype_diagnostics.png: scores, selected labels and development checks.", "",
                "## Limits", ""] + ["- " + v for v in report["limits"]]
        (out / "CONTEXT_SCREEN_RESULTS.md").write_text("\n".join(text), encoding="utf-8")
        LOG.info("Complete: %d provisional range candidates; no inventory exclusions", report["range_context_candidate_count"])
        return report
    except Exception as exc:
        save_json(out / "failure.json", {"status": "failed", "error": str(exc)})
        raise
    finally:
        LOG.removeHandler(handler)
        handler.close()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--tile", default="tile_5-6")
    p.add_argument("--experiment", type=Path, required=True)
    p.add_argument("--first-review", type=Path, required=True)
    p.add_argument("--hill-review", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--import-script", type=Path, default=Path(__file__).with_name("05_import_mountain_context_review.py"))
    p.add_argument("--cv-buffer-m", type=float, default=2500)
    p.add_argument("--high-score", type=float, default=.8)
    p.add_argument("--low-score", type=float, default=.2)
    p.add_argument("--max-object-samples", type=int, default=25)
    args = p.parse_args()
    if not math.isfinite(args.cv_buffer_m) or args.cv_buffer_m < 2500:
        p.error("cv-buffer-m must be finite and at least 2500 m for the declared context recipe")
    if not 0 < args.low_score < .5 < args.high_score < 1:
        p.error("Require 0 < low-score < 0.5 < high-score < 1")
    if not 3 <= args.max_object_samples <= 100:
        p.error("max-object-samples must be 3..100")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    run(args)


if __name__ == "__main__":
    main()
