#!/usr/bin/env python3
"""Associate multi-scale footprints, match their counterparts, and measure terrain form."""
import argparse
from collections import Counter
from contextlib import ExitStack
from itertools import combinations
import logging
from pathlib import Path
import json

import fiona
import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.features import geometry_mask, geometry_window
from rasterio.vrt import WarpedVRT
from rasterio.windows import Window
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from shapely.geometry import mapping

from importlib import import_module


LOG = logging.getLogger(__name__)
SIGMAS = (250, 500, 1000)
MATCH_FRACTION = .5
FULL_FOOTPRINT_FRACTION = .95
TERRAIN_SUPPORT = .8
RING_M = 250
MIN_ZONE_CELLS = 20
METRICS = ("area_km2", "relief_to_ring_m", "upper_slope_deg", "middle_slope_deg",
           "middle_minus_upper_deg", "upper_gentle_pct", "context_relief_1km_m")
EVIDENCE_FILES = {"collars": "collars", "resources": "resource_area", "mined": "mined_area"}


def measure(geom, dem, slope):
    outer = geom.buffer(RING_M)
    window = geometry_window(dem, [mapping(outer)], boundless=True)
    clipped = window.intersection(Window(0, 0, dem.width, dem.height))
    shape = int(window.height), int(window.width)
    transform = dem.window_transform(window)
    foot = geometry_mask([mapping(geom)], shape, transform, invert=True)
    ring = geometry_mask([mapping(outer)], shape, transform, invert=True) & ~foot
    row, col = int(clipped.row_off-window.row_off), int(clipped.col_off-window.col_off)
    section = np.s_[row:row+int(clipped.height), col:col+int(clipped.width)]
    z = dem.read(1, window=clipped, masked=True).astype("float32").filled(np.nan)
    z = z * np.float32(dem.scales[0]) + np.float32(dem.offsets[0])
    s = slope.read(1, window=clipped, masked=True).astype("float32").filled(np.nan)
    s = s * np.float32(slope.scales[0]) + np.float32(slope.offsets[0])
    valid_foot = foot[section] & np.isfinite(z) & np.isfinite(s)
    valid_ring = ring[section] & np.isfinite(z)
    result = {name: np.nan for name in METRICS}
    result.update(area_km2=geom.area/1e6, valid_foot_fraction=valid_foot.sum()/max(1, foot.sum()),
                  valid_ring_fraction=valid_ring.sum()/max(1, ring.sum()), upper_cells=0,
                  middle_cells=0, terrain_measured=False, context_support_1km=np.nan)
    if min(result["valid_foot_fraction"], result["valid_ring_fraction"]) >= TERRAIN_SUPPORT:
        values, slopes = z[valid_foot], s[valid_foot]
        result["relief_to_ring_m"] = np.percentile(values, 90) - np.median(z[valid_ring])
        lo, hi = np.percentile(values, [5, 95])
        if hi > lo:
            relative = (values-lo)/(hi-lo)
            upper = relative >= .8
            middle = (relative >= .2) & (relative < .8)
            result.update(upper_cells=int(upper.sum()), middle_cells=int(middle.sum()))
            if upper.sum() >= MIN_ZONE_CELLS and middle.sum() >= MIN_ZONE_CELLS:
                upper_slope, middle_slope = np.median(slopes[upper]), np.median(slopes[middle])
                result.update(upper_slope_deg=upper_slope, middle_slope_deg=middle_slope,
                              middle_minus_upper_deg=middle_slope-upper_slope,
                              upper_gentle_pct=100*np.mean(slopes[upper] <= 5), terrain_measured=True)
    return result


def attach_metrics(frame, dem_path, slope_path, grid_path, context_module):
    measured = frame.loc[frame.evidence_associated | frame.manual_object_class.eq("mountain_range")]
    if measured.empty:
        return frame.assign(**{m: np.nan for m in METRICS}, terrain_measured=False)
    with ExitStack() as stack:
        src = stack.enter_context(rasterio.open(dem_path))
        grid = stack.enter_context(rasterio.open(grid_path))
        slope = stack.enter_context(rasterio.open(slope_path))
        dem = src
        if (src.shape, src.transform, src.crs) != (grid.shape, grid.transform, grid.crs):
            dem = stack.enter_context(WarpedVRT(src, crs=grid.crs, transform=grid.transform,
                                               width=grid.width, height=grid.height, dtype="float32",
                                               nodata=np.nan, resampling=Resampling.bilinear))
        if (dem.shape, dem.transform, dem.crs) != (slope.shape, slope.transform, slope.crs):
            raise ValueError(f"Slope raster differs from label grid: {slope_path}")
        measures = pd.DataFrame([measure(g, dem, slope) for g in measured.geometry], index=measured.index)
        transform = rasterio.transform.from_origin(grid.transform.c, grid.transform.f, 100, 100)
        w = int(np.ceil(grid.width*grid.res[0]/100))
        h = int(np.ceil(grid.height*grid.res[1]/100))
        with WarpedVRT(dem, crs=grid.crs, transform=transform, width=w, height=h,
                       dtype="float32", nodata=np.nan, resampling=Resampling.average) as coarse:
            elevation = coarse.read(1, masked=True).filled(np.nan)
        with WarpedVRT(slope, crs=grid.crs, transform=transform, width=w, height=h,
                       dtype="float32", nodata=np.nan, resampling=Resampling.average) as coarse:
            coarse_slope = coarse.read(1, masked=True).filled(np.nan)
        locations = measured.geometry.representative_point()
        points = np.column_stack([locations.x, locations.y])
        context = context_module.local_context(points, elevation, coarse_slope, transform)
        measures["context_relief_1km_m"] = context.relief_p95_p05_1000m.to_numpy()
        measures["context_support_1km"] = context.context_support.to_numpy()
    return frame.join(measures)


def overlap_counts(left, right, right_max):
    """Count shared positive label cells using row strips on their exact common grid."""
    counts = Counter()
    stride = right_max + 1
    with rasterio.open(left) as a, rasterio.open(right) as b:
        if (a.shape, a.transform, a.crs) != (b.shape, b.transform, b.crs):
            raise ValueError("Label grids differ within a tile")
        for row in range(0, a.height, 256):
            window = Window(0, row, a.width, min(256, a.height-row))
            x, y = a.read(1, window=window), b.read(1, window=window)
            positive = (x > 0) & (y > 0)
            code, n = np.unique(x[positive].astype("int64")*stride+y[positive], return_counts=True)
            counts.update(dict(zip(code.tolist(), n.tolist())))
    return ((i//stride, i%stride, n) for i, n in counts.items())


def match(frame, info):
    by_scale = {s: frame.loc[frame.sigma_m.eq(s)].set_index("region_id") for s in SIGMAS}
    cell_area = np.prod(info["res_m"])
    links = []
    for a, b in combinations(SIGMAS, 2):
        left, right = by_scale[a], by_scale[b]
        if left.empty or right.empty:
            continue
        left_n = (left.area_m2/cell_area).round().astype(int).to_dict()
        right_n = (right.area_m2/cell_area).round().astype(int).to_dict()
        left_id, right_id = left.node_id.to_dict(), right.node_id.to_dict()
        for i, j, n in overlap_counts(info["scales"][str(a)]["labels"], info["scales"][str(b)]["labels"], max(right_n)):
            f, g = n/left_n[i], n/right_n[j]
            if max(f,g) >= MATCH_FRACTION:
                links.append((left_id[i], right_id[j], n, f, g, n/(left_n[i]+right_n[j]-n)))
    pairs = pd.DataFrame(links, columns=["a", "b", "overlap_cells", "fraction_a", "fraction_b", "iou"])
    graph = coo_matrix((np.ones(len(pairs)), (pairs.a.to_numpy(dtype=int), pairs.b.to_numpy(dtype=int))),
                       shape=(len(frame),len(frame))).tocsr()
    _, component = connected_components(graph, directed=False)
    frame["group_id"] = [f"{info['tile']}:G{n+1:05d}" for n in component]
    pairs["group_id"] = frame.group_id.to_numpy()[pairs.a.to_numpy(dtype=int)]
    return pairs


def select_representatives(frame, links):
    relevant = frame.loc[frame.group_id.isin(frame.loc[frame.evidence_associated, "group_id"])]
    grouped_links = {key: group for key, group in links.groupby("group_id")}
    frame["representative"] = False
    frame["group_status"] = "no_recorded_evidence"
    rows = []
    for group_id, group in relevant.groupby("group_id", sort=False):
        connected = grouped_links.get(group_id, links.iloc[:0])
        associated = group.loc[group.evidence_associated]
        candidates = associated.loc[associated.full_support_frac.ge(FULL_FOOTPRINT_FRACTION)
                                    & ~associated.work_edge.astype(bool)
                                    & associated.terrain_measured.eq(True)]
        chosen = None
        if group.manual_object_class.eq("mountain_range").any():
            status = "reviewed_range_overlap"
        elif group.provisional_range_flag.any():
            status = "provisional_range_overlap"
        elif group.sigma_m.duplicated().any():
            status = "split_or_merge"
        elif len(connected) != len(group)*(len(group)-1)//2 or (connected[["fraction_a","fraction_b"]] < MATCH_FRACTION).any().any():
            status = "boundary_disagreement"
        elif candidates.empty:
            status = "limited_terrain_support"
        else:
            status = "single_scale" if len(group)==1 else "matched_scales"
            scores = pd.concat([connected.set_index("a").iou, connected.set_index("b").iou]).groupby(level=0).mean()
            ranked = candidates.assign(mean_iou=candidates.node_id.map(scores).fillna(0),
                                       distance_from_500=(candidates.sigma_m-500).abs())
            chosen = ranked.sort_values(["mean_iou", "distance_from_500", "sigma_m", "region_id"],
                                        ascending=[False,True,True,True]).iloc[0]
            frame.loc[chosen.name, "representative"] = True
        frame.loc[group.index,"group_status"] = status
        rows.append({"tile": group.tile.iloc[0], "group_id": group_id, "status": status,
                     "alternatives": len(group), "scales": "+".join(map(str, sorted(group.sigma_m.unique()))),
                     "associated_alternatives": len(associated), "representative_id": "" if chosen is None else chosen.object_id})
    return pd.DataFrame(rows)


def evidence_counts(links):
    points = links.loc[links.predicate.eq("covered_point")]
    return {"unique_collar_xy": len(points[["point_x","point_y"]].drop_duplicates()),
            "collar_records": int(points.evidence_id.nunique()),
            "resource_records": int(links.loc[links.evidence_type.eq("resources") & links.predicate.eq("positive_area"),"evidence_id"].nunique()),
            "mine_records": int(links.loc[links.evidence_type.eq("mined") & links.predicate.eq("positive_area"),"evidence_id"].nunique())}


def load_tile(info, inputs, association, sources, old_review):
    tile = info["tile"]
    scales = []
    for sigma in SIGMAS:
        spec = info["scales"][str(sigma)]
        frame = inputs.read({"path":spec["vectors"],"layer":"seed_regions"})
        frame["work_edge"] = frame.get("work_edge", frame.get("context_edge", 0))
        frame["object_id"] = [f"{tile}:s{sigma}:{rid}" for rid in frame.region_id]
        frame["sigma_m"] = sigma
        frame["tile"] = tile
        frame["manual_object_class"] = ""
        frame["provisional_range_flag"] = False
        if tile == "tile_5-6" and sigma == 500:
            source = frame.set_index("region_id")
            for _, row in old_review.iterrows():
                fid = int(row.source_region_id)
                if not source.loc[fid].geometry.equals_exact(row.geometry, 0):
                    raise ValueError(f"Archived range geometry changed for region {fid}")
            index = old_review.set_index("source_region_id")
            frame["manual_object_class"] = frame.region_id.map(index.manual_object_class).fillna("")
            frame["provisional_range_flag"] = frame.region_id.isin(index.index[index.range_candidate_flag.astype(bool)])
        scales.append(frame)
    frame = gpd.GeoDataFrame(pd.concat(scales, ignore_index=True), crs=scales[0].crs)
    frame["node_id"] = np.arange(len(frame))
    evidence = {kind: association.evidence_frame(inputs, sources[kind], kind, frame.crs) for kind in sources}
    measures, links = association.associate(frame.set_index("object_id").geometry, evidence)
    frame = frame.merge(measures, on="object_id", validate="one_to_one")
    for kind in ("resources", "mined"):
        column = f"{kind}_union_overlap_m2"
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame["polygon_overlap_below_cell"] = any_positive_small_overlap(frame, np.prod(info["res_m"]))
    return frame, links, evidence


def any_positive_small_overlap(frame, cell_area):
    overlaps = frame[["resources_union_overlap_m2","mined_union_overlap_m2"]]
    return ((overlaps > 1e-6) & (overlaps < cell_area)).any(axis=1)


def summary_rows(frame, groups, links, info, evidence):
    tile = info["tile"]
    results = []
    for sigma, scale in frame.groupby("sigma_m"):
        subset = links.loc[links.object_id.isin(scale.object_id)]
        results.append({"tile": tile, "sigma_m": int(sigma), "raw_footprints": len(scale),
                        "associated_footprints": int(scale.evidence_associated.sum()),
                        "raw_mapped_km2": float(scale.area_m2.sum()/1e6),
                        **evidence_counts(subset)})
    representative = frame.loc[frame.representative]
    morph = []
    for name, group in (("representative", representative), ("reviewed_range", frame.loc[frame.manual_object_class.eq("mountain_range")])):
        if group.empty:
            continue
        observed = group.loc[group.terrain_measured.eq(True)]
        row = {"tile":tile, "population":name, "footprints":len(group), "measured":len(observed),
               "positive_relief_and_slope_difference":int(((observed.relief_to_ring_m>0) & (observed.middle_minus_upper_deg>0)).sum())}
        for field in METRICS:
            values = group[field].dropna()
            for quantile, label in ((.25,"q1"),(.5,"median"),(.75,"q3")):
                row[f"{field}_{label}"] = float(values.quantile(quantile)) if len(values) else np.nan
        morph.append(row)
    totals = {"tile": tile,"status":"complete","common_full_support_km2":info["common_full_support_km2"],
              "raw_footprints_all_scales":len(frame),"associated_alternatives":int(frame.evidence_associated.sum()),
              "associated_groups":len(groups),"representatives":len(representative),
              "unresolved_groups":len(groups)-len(representative),
              **{f"available_{k}_records": None if v is None else len(v) for k,v in evidence.items()},
              **{f"all_scales_{k}":v for k,v in evidence_counts(links).items()},
              **{f"representatives_{k}":v for k,v in evidence_counts(links.loc[links.object_id.isin(representative.object_id)]).items()}}
    return totals, results, morph


def run_tile(root, out, info, inputs, association, context, sources, old_review):
    tile = info["tile"]
    frame, links, evidence = load_tile(info, inputs, association, sources, old_review)
    frame = attach_metrics(frame, Path(info["source_dem"]), root / "01_data/prepared/terrain" / tile / "slope.tif",
                           Path(info["grid"]), context)
    pairs = match(frame, info)
    groups = select_representatives(frame, pairs)
    folder = out / tile
    folder.mkdir()
    frame.drop(columns="geometry").to_csv(folder / "candidate_index.csv", index=False)
    links.to_csv(folder / "evidence_links.csv", index=False)
    ids = frame.set_index("node_id").object_id
    pairs.assign(object_a=pairs.a.map(ids), object_b=pairs.b.map(ids)).drop(columns=["a","b"]).to_csv(folder / "scale_links.csv", index=False)
    selected = frame.loc[frame.evidence_associated | frame.manual_object_class.eq("mountain_range")].to_crs(4326)
    association.write_layer(selected, folder / "footprints.gpkg", "associated_and_reviewed")
    totals, scales, morph = summary_rows(frame, groups, links, info, evidence)
    LOG.info("%s: %d associated alternatives, %d representatives, %d unresolved groups", tile,
             totals["associated_alternatives"], totals["representatives"], totals["unresolved_groups"])
    return totals, scales, morph, groups, selected


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="New association output directory")
    p.add_argument("--delineations", type=Path, required=True, help="Completed delineation_report.json")
    args = p.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    root, out = args.root.resolve(), args.out.resolve()
    delineations = json.loads(args.delineations.read_text(encoding="utf-8"))
    if delineations["status"] != "complete":
        raise ValueError("Complete the delineation run first")
    # The numbered scripts share the same method directory.
    association = import_module("07_associate_landform_evidence")
    context = import_module("06_test_mountain_context_screen")
    out.mkdir(parents=True, exist_ok=False)
    inputs = association.Inputs(root, out)
    evidence_root = root / "01_data/prepared/evidence"
    sources = {kind:evidence_root/f"{name}.gpkg" for kind,name in EVIDENCE_FILES.items()}
    layers = {}
    for kind, source in sources.items():
        layers[kind] = set(fiona.listlayers(source)) if source.exists() else set()
    review = inputs.read({"path": "04_analysis/evidence_association/association_20261106/object_review.gpkg",
                          "layer": "all_context_candidates"})
    review = review.loc[review.manual_object_class.eq("mountain_range") | review.range_candidate_flag.astype(bool)]
    totals, scale_rows, morph_rows, group_frames, vectors = [], [], [], [], []
    for info in delineations["tiles"]:
        tile = info["tile"]
        if info["status"] == "skipped":
            totals.append({"tile":tile,"status":"skipped","reason":info["reason"]})
            continue
        tile_sources = {kind:{"path":str(path),"layer":tile} if tile in layers[kind] else None
                        for kind,path in sources.items()}
        result, scales, morph, groups, selected = run_tile(root, out, info, inputs, association, context, tile_sources, review)
        totals.append(result)
        scale_rows.extend(scales)
        morph_rows.extend(morph)
        group_frames.append(groups)
        vectors.append(selected)
    pd.DataFrame(totals).to_csv(out / "tile_summary.csv", index=False)
    pd.DataFrame(scale_rows).to_csv(out / "scale_summary.csv", index=False)
    pd.DataFrame(morph_rows).to_csv(out / "geomorphometry_by_tile.csv", index=False)
    pd.concat(group_frames, ignore_index=True).to_csv(out / "landform_groups.csv", index=False)
    footprints = gpd.GeoDataFrame(pd.concat(vectors, ignore_index=True), crs=4326)
    case_path = out / "multitile_footprints.gpkg"
    associated = footprints.loc[footprints.evidence_associated]
    association.write_layer(associated, case_path, "evidence_associated_alternatives")
    association.write_layer(associated.loc[associated.representative], case_path, "representative_candidates")
    association.write_layer(associated.loc[~associated.group_status.isin(["single_scale", "matched_scales"])], case_path, "unresolved_associated_alternatives")
    association.write_layer(footprints.loc[footprints.manual_object_class.eq("mountain_range")], case_path, "reviewed_ranges")
    for record in inputs.records:
        for path, expected in record["source_members_sha256"].items():
            if association.sha(path) != expected:
                raise ValueError(f"Source changed during the run: {path}")
    association.save_json(out / "inventory_report.json", {
        "status":"complete", "delineation_report":str(args.delineations.resolve()),
        "tiles":totals,"input_snapshots":inputs.records,"match_fraction":MATCH_FRACTION,
        "min_full_footprint_fraction":FULL_FOOTPRINT_FRACTION,"terrain_support":TERRAIN_SUPPORT,
        "ring_m":RING_M,"min_zone_cells":MIN_ZONE_CELLS,"code_sha256":association.sha(Path(__file__))})


if __name__ == "__main__":
    main()
