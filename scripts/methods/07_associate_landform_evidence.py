#!/usr/bin/env python3
"""Record an explicit object review and associate unchanged landforms with evidence.

No geometry fitting, evidence-driven expansion, classifier training or genetic
validation is performed. Each segmentation collection is analysed separately.
Requires the existing geopandas/Fiona/Shapely/pandas stack (Shapely >= 2).
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import logging
import math
from pathlib import Path
import shutil
import sqlite3

import fiona
import geopandas as gpd
import numpy as np
import pandas as pd
import pyproj
import shapely
from shapely import force_2d
from shapely.geometry import shape
from shapely.ops import unary_union

LOG = logging.getLogger("evidence_association")
EPS_AREA = 1e-6  # Numerical zero in m2; not a meaningful geological threshold.
EVIDENCE_TYPES = ("collars", "resources", "mined")


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def save_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")


def snapshot(source, dest):
    """Copy committed WAL edits, validate/checkpoint the COPY; never write source."""
    members = [source]
    wal = Path(str(source) + "-wal")
    if wal.exists():
        members.append(wal)
    before = {str(p): (p.stat().st_size, p.stat().st_mtime_ns) for p in members}
    hashes = {str(p): sha(p) for p in members}
    for p in members:
        shutil.copy2(p, Path(str(dest) + ("-wal" if p == wal else "")))
    if before != {str(p): (p.stat().st_size, p.stat().st_mtime_ns) for p in members}:
        raise ValueError(f"Input changed while copying: {source}. Save edits and retry.")
    conn = sqlite3.connect(dest)
    try:
        if conn.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
            raise ValueError(f"Snapshot integrity check failed: {source}")
        conn.execute("PRAGMA wal_checkpoint(TRUNCATE)").fetchall()
    finally:
        conn.close()
    return {"source": str(source), "source_members_sha256": hashes,
            "snapshot": str(dest), "snapshot_sha256": sha(dest)}


class Inputs:
    def __init__(self, root, out):
        self.root, self.out = root, out
        self.records, self.copies = [], {}
        (out / "input_snapshots").mkdir()

    def path(self, value):
        path = Path(value)
        return (self.root / path).resolve() if not path.is_absolute() else path.resolve()

    def read(self, spec):
        source = self.path(spec["path"])
        if source not in self.copies:
            if not source.is_file():
                raise ValueError(f"Required GeoPackage does not exist: {source}")
            dest = self.out / "input_snapshots" / f"{len(self.copies)+1:02d}_{source.name}"
            record = snapshot(source, dest)
            self.records.append(record)
            self.copies[source] = dest
        dest = self.copies[source]
        if spec["layer"] not in fiona.listlayers(dest):
            raise ValueError(f"Missing layer {spec['layer']!r} in {source}")
        # Fiona exposes true source FIDs, including non-consecutive/deleted IDs.
        with fiona.open(dest, layer=spec["layer"]) as src:
            crs = src.crs_wkt
            rows = [dict(f["properties"], _source_fid=str(f.id),
                         geometry=shape(f["geometry"]) if f["geometry"] else None) for f in src]
        if not rows:
            raise ValueError(f"Empty required layer: {source}:{spec['layer']}")
        frame = gpd.GeoDataFrame(rows, geometry="geometry", crs=crs)
        if frame.crs is None:
            raise ValueError(f"Missing CRS: {source}:{spec['layer']}; declare the correct CRS first")
        bad = frame.geometry.isna() | frame.geometry.is_empty | ~frame.geometry.is_valid
        if bad.any():
            raise ValueError(f"{bad.sum()} invalid/empty geometries in {source}:{spec['layer']}; "
                             "repair a separate prepared copy before association")
        return frame


def require_metric(frame):
    crs = pyproj.CRS(frame.crs)
    if not crs.is_projected or len(crs.axis_info) < 2 or any(
            abs(a.unit_conversion_factor - 1) > 1e-12 for a in crs.axis_info[:2]):
        raise ValueError(f"Geometry analysis requires a projected CRS in metres, got {crs}")
    if not frame.geom_type.isin(["Polygon", "MultiPolygon"]).all():
        raise ValueError("Candidate/domain layer must contain polygons only")


def write_layer(frame, path, name):
    # Empty layers are omitted and their zero counts are explicit in the report.
    if len(frame):
        frame.to_file(path, layer=name, driver="GPKG", engine="fiona", index=False)


def record_review(inputs, config, out):
    review = config["manual_review"]
    all_objects = inputs.read(review["source"])
    require_metric(all_objects)
    id_col = review["id_field"]
    if id_col not in all_objects or all_objects[id_col].isna().any() or all_objects[id_col].duplicated().any():
        raise ValueError("Review source IDs must exist and be unique/nonempty")
    nominated = inputs.read({**review["source"], "layer": review["reviewed_layer"]})
    ids = review["confirmed_ids"]
    if len(ids) != len(set(ids)) or set(ids) != set(nominated[id_col]):
        raise ValueError("Confirmed IDs must match exactly the specified reviewed layer. "
                         "Do not extend a blanket statement to other candidates.")
    selected = all_objects[id_col].isin(ids)
    if int(selected.sum()) != len(ids):
        raise ValueError("Confirmed review IDs are missing from all_candidates")
    nominated_by_id = nominated.set_index(id_col)
    for _, row in all_objects.loc[selected].iterrows():
        if not row.geometry.equals_exact(nominated_by_id.loc[row[id_col]].geometry, 0):
            raise ValueError("Reviewed-layer geometry differs from all_candidates")
    all_objects["manual_object_class"] = ""
    all_objects["manual_object_review_date"] = ""
    all_objects["manual_object_review_source"] = ""
    all_objects["manual_object_confidence"] = "not_recorded"
    all_objects["manual_inventory_decision"] = "not_decided"
    all_objects.loc[selected, "manual_object_class"] = "mountain_range"
    all_objects.loc[selected, "manual_object_review_date"] = review["date"]
    all_objects.loc[selected, "manual_object_review_source"] = "user_statement_whole_polygon"
    all_objects.loc[selected, "manual_inventory_decision"] = "exclude_from_hill_case_set_keep_comparison"
    gpkg = out / "object_review.gpkg"
    write_layer(all_objects, gpkg, "all_context_candidates")
    confirmed = all_objects.loc[selected].copy()
    write_layer(confirmed, gpkg, "confirmed_ranges")
    if "range_candidate_flag" in all_objects:
        write_layer(all_objects.loc[all_objects.range_candidate_flag.astype(bool) & ~selected],
                    gpkg, "provisional_range_flags")
    ledger = confirmed.drop(columns="geometry")
    ledger["review_scope"] = "entire_candidate_polygon"
    ledger["source_statement"] = review["statement"]
    ledger.to_csv(out / "manual_object_review.csv", index=False)
    return all_objects, confirmed


def evidence_frame(inputs, spec, kind, crs):
    if spec is None:
        return None  # Unavailable is distinct from zero observed intersections.
    frame = inputs.read(spec).to_crs(crs)
    expected = ["Point"] if kind == "collars" else ["Polygon", "MultiPolygon"]
    if not frame.geom_type.isin(expected).all():
        raise ValueError(f"{kind} requires {expected}, got {frame.geom_type.unique()}")
    result = frame[["_source_fid", "geometry"]].copy()
    result.geometry = force_2d(result.geometry.values)
    result["evidence_id"] = [f"{kind}:{spec['layer']}:{fid}" for fid in result._source_fid]
    return result


def associate(geometries, evidence, min_overlap_m2=0):
    """Measure only analysis-support geometries; inputs and outlines stay unchanged.

    Points on the boundary count (covers). Polygon touches have zero evidence area.
    Polygon coverage is unioned, avoiding double-counting overlapping evidence.
    """
    if not math.isfinite(min_overlap_m2) or min_overlap_m2 < 0:
        raise ValueError("Minimum polygon overlap must be finite and nonnegative")
    rows, links = [], []
    for object_id, geom in geometries.items():
        row = {"object_id": object_id}
        for kind in EVIDENCE_TYPES:
            ev = evidence[kind]
            row[f"{kind}_available"] = ev is not None
            if ev is None:
                row[f"{kind}_record_count"] = None
                if kind == "collars":
                    row["collars_unique_xy_count"] = None
                else:
                    row[f"{kind}_union_overlap_m2"] = None
                    row[f"{kind}_fraction_of_analysis_geometry"] = None
                    row[f"{kind}_touch_only_count"] = None
                continue
            indices = ev.sindex.query(geom, predicate="intersects")
            hits = ev.iloc[indices]
            if kind == "collars":
                hits = hits.loc[np.asarray([geom.covers(p) for p in hits.geometry], dtype=bool)]
                row["collars_record_count"] = len(hits)
                row["collars_unique_xy_count"] = len({(p.x, p.y) for p in hits.geometry})
                links.extend({"object_id": object_id, "evidence_type": kind,
                              "evidence_id": h.evidence_id, "source_fid": h._source_fid,
                              "predicate": "covered_point", "overlap_m2": None,
                              "point_x": h.geometry.x, "point_y": h.geometry.y}
                             for _, h in hits.iterrows())
            else:
                areas, pieces = [], []
                for _, h in hits.iterrows():
                    piece = geom.intersection(h.geometry)
                    area = piece.area
                    areas.append(area)
                    if area > EPS_AREA:
                        pieces.append(piece)
                    links.append({"object_id": object_id, "evidence_type": kind,
                                  "evidence_id": h.evidence_id, "source_fid": h._source_fid,
                                  "predicate": "positive_area" if area > EPS_AREA else "touch_only",
                                  "overlap_m2": area, "point_x": None, "point_y": None})
                area = unary_union(pieces).area if pieces else 0.
                row[f"{kind}_record_count"] = sum(a > EPS_AREA for a in areas)
                row[f"{kind}_touch_only_count"] = sum(a <= EPS_AREA for a in areas)
                row[f"{kind}_union_overlap_m2"] = area
                row[f"{kind}_fraction_of_analysis_geometry"] = area / geom.area if geom.area else 0.
        basis = []
        if (row.get("collars_record_count") or 0) > 0:
            basis.append("collars")
        for kind in ("resources", "mined"):
            area = row.get(f"{kind}_union_overlap_m2")
            if area is not None and area > max(EPS_AREA, min_overlap_m2):
                basis.append(kind)
        row["evidence_associated"] = bool(basis)
        row["association_basis"] = "+".join(basis) if basis else "no_recorded_association"
        rows.append(row)
    return pd.DataFrame(rows), pd.DataFrame(links, columns=[
        "object_id", "evidence_type", "evidence_id", "source_fid", "predicate", "overlap_m2", "point_x", "point_y"])


def range_overlaps(frame, confirmed):
    confirmed = confirmed.to_crs(frame.crs)
    records, fractions = [], []
    for _, obj in frame.iterrows():
        pieces = []
        for _, rng in confirmed.iloc[confirmed.sindex.query(obj.geometry, predicate="intersects")].iterrows():
            piece = force_2d(obj.geometry).intersection(force_2d(rng.geometry))
            if piece.area > EPS_AREA:
                pieces.append(piece)
                records.append({"object_id": obj.object_id, "confirmed_range_candidate_id": int(rng.candidate_id),
                                "intersection_m2": piece.area, "fraction_of_object": piece.area / obj.geometry.area})
        fractions.append(unary_union(pieces).area / obj.geometry.area if pieces else 0.)
    return fractions, records


def analyse_collection(inputs, spec, evidence_config, reviewed, confirmed, config, out):
    key = spec["key"]
    source = inputs.read(spec)
    require_metric(source)
    source_count = len(source)
    id_field = spec.get("id_field", "_source_fid")
    if id_field not in source or source[id_field].isna().any() or source[id_field].duplicated().any():
        raise ValueError(f"{key}: object ID field must be unique and nonempty")
    source["object_id"] = [f"{key}:{v}" for v in source[id_field]]
    source["source_object_id"] = source[id_field].astype(str)
    source["source_fid"] = source._source_fid
    source = source.drop(columns="_source_fid")
    source["collection"] = key
    source["tile"] = spec["tile"]
    source["boundary_method"] = spec["method"]
    source["area_m2_recomputed"] = source.geometry.area
    if spec.get("domain"):
        domain_frame = inputs.read(spec["domain"]).to_crs(source.crs)
        require_metric(domain_frame)
        domain = unary_union(force_2d(domain_frame.geometry.values))
        analysis = shapely.intersection(force_2d(source.geometry.values), domain)
    else:
        domain = None
        analysis = force_2d(source.geometry.values)
    source["analysis_area_m2"] = shapely.area(analysis)
    source["analysis_fraction_of_object"] = source.analysis_area_m2 / source.area_m2_recomputed
    keep = source.analysis_area_m2 > EPS_AREA
    source = source.loc[keep].copy()
    analysis = analysis[np.asarray(keep)]
    if source.empty:
        raise ValueError(f"{key}: no polygons intersect the declared analysis domain")
    evidence = {kind: evidence_frame(inputs, evidence_config.get(kind), kind, source.crs) for kind in EVIDENCE_TYPES}
    measurements, links = associate(pd.Series(analysis, index=source.object_id), evidence,
                                    config.get("min_polygon_overlap_m2", 0))
    mapped = source.merge(measurements, on="object_id", validate="one_to_one")
    mapped["manual_object_class"] = ""
    mapped["local_context_class"] = ""
    mapped["provisional_range_flag"] = False
    if spec.get("canonical_context_source", False):
        if reviewed.crs != source.crs:
            raise ValueError("Canonical context CRS differs from candidate source")
        lookup = reviewed.set_index("source_region_id")
        if set(source[id_field]) != set(lookup.index):
            raise ValueError("Canonical raw candidates and reviewed context IDs differ")
        for _, row in source.iterrows():
            if not row.geometry.equals_exact(lookup.loc[row[id_field]].geometry, 0):
                raise ValueError("Cannot transfer canonical labels: source geometry differs")
        mapped["manual_object_class"] = mapped[id_field].map(lookup.manual_object_class)
        mapped["local_context_class"] = mapped[id_field].map(lookup.manual_context_class).fillna("")
        mapped["provisional_range_flag"] = mapped[id_field].map(lookup.range_candidate_flag).astype(bool)
    fractions, overlap_records = range_overlaps(mapped, confirmed) if spec["tile"] == config["manual_review"]["tile"] else ([0.] * len(mapped), [])
    mapped["confirmed_range_overlap_fraction"] = fractions
    mapped["confirmed_range_overlap_m2"] = mapped.confirmed_range_overlap_fraction * mapped.area_m2_recomputed
    mapped["small_fragment_lt_cell"] = mapped.area_m2_recomputed < spec["cell_area_m2"]
    mapped["tiny_polygon_evidence_overlap"] = False
    for kind in ("resources", "mined"):
        overlap = pd.to_numeric(mapped[f"{kind}_union_overlap_m2"], errors="coerce")
        mapped["tiny_polygon_evidence_overlap"] |= (overlap.fillna(0) > EPS_AREA) & (overlap.fillna(0) < spec["cell_area_m2"])
    mapped["paper_role"] = "no_recorded_evidence_unknown"
    associated = mapped.evidence_associated
    mapped.loc[associated, "paper_role"] = "unreviewed_evidence_associated_candidate"
    if spec["method"] == "manual_retained":
        mapped.loc[associated, "paper_role"] = "retained_evidence_associated_case_candidate"
    mapped.loc[associated & (mapped.confirmed_range_overlap_m2 > EPS_AREA), "paper_role"] = "range_overlap_requires_resolution"
    mapped.loc[associated & mapped.provisional_range_flag, "paper_role"] = "provisional_range_context_hold"
    manual_range = mapped.manual_object_class.eq("mountain_range")
    mapped.loc[manual_range, "paper_role"] = "manual_mountain_range_comparison"
    # Explicit non-hill/ambiguous local contexts remain visible even with evidence.
    mapped.loc[associated & ~manual_range & mapped.local_context_class.isin(["flat", "transition", "unsure"]), "paper_role"] = "ambiguous_local_morphology_hold"
    gpkg = out / "evidence_association.gpkg"
    write_layer(mapped, gpkg, key)
    folder = out / "tables" / key
    folder.mkdir(parents=True)
    mapped.drop(columns="geometry").to_csv(folder / "objects.csv", index=False)
    links.to_csv(folder / "evidence_links.csv", index=False)
    pd.DataFrame(overlap_records, columns=["object_id", "confirmed_range_candidate_id", "intersection_m2", "fraction_of_object"]).to_csv(folder / "range_overlap_links.csv", index=False)
    # Output geometry is preserved; analysis-domain clipping was measurement-only.
    if not all(a.equals_exact(b, 0) for a, b in zip(source.geometry, mapped.geometry)):
        raise AssertionError(f"{key}: geometry changed during association")
    evidence_summary = {}
    for kind, ev in evidence.items():
        if ev is None:
            evidence_summary[kind] = {"available": False}
            continue
        within = ev if domain is None else ev.loc[ev.intersects(domain)]
        if kind != "collars" and domain is not None:
            within = within.loc[within.intersection(domain).area > EPS_AREA]
        selected_links = links.loc[(links.evidence_type == kind) & links.predicate.ne("touch_only")]
        detail = {"available": True, "records_in_source_layer": len(ev),
                  "records_in_analysis_domain": len(within),
                  "distinct_records_associated_any_object": int(selected_links.evidence_id.nunique())}
        if kind == "collars":
            detail["unique_xy_in_analysis_domain"] = len({(p.x, p.y) for p in within.geometry})
            detail["unique_xy_associated_any_object"] = len(set(zip(selected_links.point_x, selected_links.point_y)))
        evidence_summary[kind] = detail
    summary = {"collection": key, "tile": spec["tile"], "method": spec["method"],
               "source_objects": source_count, "objects_in_analysis_domain": len(mapped),
               "objects_outside_domain_omitted": source_count - len(mapped),
               "associated_objects": int(associated.sum()), "manual_ranges": int(manual_range.sum()),
               "associated_manual_ranges": int((manual_range & associated).sum()),
               "provisional_range_flags": int(mapped.provisional_range_flag.sum()),
               "range_overlap_objects": int((mapped.confirmed_range_overlap_m2 > EPS_AREA).sum()),
               "small_fragments_lt_cell": int(mapped.small_fragment_lt_cell.sum()),
               "paper_role_counts": {str(k): int(v) for k, v in mapped.paper_role.value_counts().items()},
               "evidence": evidence_summary, "analysis_geometry_area_sum_km2": float(mapped.analysis_area_m2.sum() / 1e6),
               "analysis_union_area_km2": float(unary_union(analysis).area / 1e6),
               "all_output_geometries_unchanged": True, "domain": spec.get("domain"),
               "no_domain_denominator_meaning": "All records of each tile evidence layer; survey coverage is not known" if domain is None else None}
    LOG.info("%s: %d/%d objects associated; %d associated manually confirmed ranges", key,
             summary["associated_objects"], len(mapped), summary["associated_manual_ranges"])
    return summary


def run(args):
    config = json.loads(args.config.read_text(encoding="utf-8-sig"))
    keys = [s["key"] for s in config["collections"]]
    if len(keys) != len(set(keys)) or any(not k.replace("_", "").isalnum() for k in keys):
        raise ValueError("Collection keys must be unique simple alphanumeric/underscore layer names")
    if args.out.exists():
        raise ValueError("Output exists; use a new directory. Inputs and prior runs are never overwritten.")
    args.out.mkdir(parents=True)
    handler = logging.FileHandler(args.out / "run.log", encoding="utf-8")
    LOG.addHandler(handler)
    inputs = Inputs(args.root.resolve(), args.out.resolve())
    try:
        shutil.copy2(args.config, args.out / "association_config.json")
        reviewed, confirmed = record_review(inputs, config, args.out)
        summaries = [analyse_collection(inputs, s, config["evidence"][s["tile"]],
                                        reviewed, confirmed, config, args.out) for s in config["collections"]]
        # Check all source database/WAL bytes after the complete analysis.
        for rec in inputs.records:
            for path, expected in rec["source_members_sha256"].items():
                if sha(path) != expected:
                    raise ValueError(f"Source changed during analysis: {path}. Results must be rerun.")
        report = {"status": "complete", "finished_utc": datetime.now(timezone.utc).isoformat(),
                  "manual_confirmed_range_count": len(confirmed), "manual_review": config["manual_review"],
                  "collections": summaries, "inputs": inputs.records,
                  "code_sha256": sha(Path(__file__)), "config_sha256": sha(args.config),
                  "libraries": {m.__name__: m.__version__ for m in (gpd, pd, np, shapely, fiona, pyproj)},
                  "thresholds": {"min_polygon_overlap_m2": config.get("min_polygon_overlap_m2", 0),
                                 "numerical_zero_area_m2": EPS_AREA, "point_rule": "covers_including_boundary"},
                  "limitations": ["Association does not validate exact hill boundaries, residual genesis or mineral encounters.",
                                  "Related collar/resource/mined sources are not independent confirmations.",
                                  "No association means unknown; an unavailable evidence type is not a negative observation.",
                                  "Alternative scale/method collections overlap; never sum them into an inventory.",
                                  "Association-based case selection cannot validate itself by its evidence presence.",
                                  "Larger polygons capture more evidence by construction; these counts do not rank methods.",
                                  "The 13 whole-polygon labels do not automatically classify overlapping alternative boundaries.",
                                  "No context model was retrained or automatically deployed to new tiles."]}
        save_json(args.out / "association_report.json", report)
        flat = [{k: s[k] for k in ("collection", "tile", "method", "objects_in_analysis_domain", "associated_objects", "manual_ranges", "associated_manual_ranges", "range_overlap_objects", "analysis_union_area_km2")} for s in summaries]
        pd.DataFrame(flat).to_csv(args.out / "collection_summary.csv", index=False)
        LOG.info("Finished %s", args.out)
        return report
    except Exception as exc:
        save_json(args.out / "failure.json", {"status": "failed", "error": str(exc), "inputs": inputs.records})
        raise
    finally:
        LOG.removeHandler(handler)
        handler.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True, help="Project root; relative configuration paths resolve here")
    parser.add_argument("--config", type=Path, required=True, help="JSON collection, evidence and explicit review specifications")
    parser.add_argument("--out", type=Path, required=True, help="New output directory; overwrite is refused")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    run(args)


if __name__ == "__main__":
    main()
