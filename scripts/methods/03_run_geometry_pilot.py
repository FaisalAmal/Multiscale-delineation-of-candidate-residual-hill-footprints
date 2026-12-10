#!/usr/bin/env python3
"""Compare continuous candidate regions at explicit Gaussian scales on a buffered pilot.

No watershed splitting, classification, mineral labels, or automatic best-method
selection. The pinned earlier boundary-growth implementation is reused unchanged.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import logging
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

import fiona
import geopandas as gpd
import numpy as np
import rasterio
import scipy
import shapely
import skimage
from rasterio.features import shapes
from rasterio.windows import Window, from_bounds, bounds as window_bounds
from scipy import ndimage as ndi
from shapely.geometry import MultiPolygon, box, mapping, shape
from shapely.ops import unary_union

LOG = logging.getLogger("geometry_pilot")
REGION_SCHEMA = {"geometry": "MultiPolygon", "properties": {
    "region_id": "int", "method": "str", "sigma_m": "float", "area_m2": "float",
    "added_m2": "float", "intersects_roi": "int", "inside_roi": "int",
    "work_edge": "int", "repaired_vector": "int"}}


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def json_write(path, data):
    tmp = path.with_name(path.name + ".writing")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    os.replace(tmp, path)


def write_raster(path, array, profile, nodata):
    tmp = path.with_name(path.stem + ".writing.tif")
    meta = profile.copy()
    meta.update(driver="GTiff", count=1, dtype=array.dtype.name, nodata=nodata,
                compress="deflate", tiled=True, blockxsize=256, blockysize=256, BIGTIFF="IF_SAFER")
    with rasterio.open(tmp, "w", **meta) as dst:
        dst.write(array, 1)
    os.replace(tmp, path)


def stage_valid(state, key, paths):
    saved = state.get("stages", {}).get(key, {})
    return bool(saved) and all(p.is_file() and saved.get(p.name) == digest(p) for p in paths)


def save_stage(state, path, key, paths):
    state.setdefault("stages", {})[key] = {p.name: digest(p) for p in paths}
    json_write(path, state)


def polygonal(geometry):
    if geometry.geom_type == "Polygon":
        return MultiPolygon([geometry])
    if geometry.geom_type == "MultiPolygon":
        return geometry
    polygons = []
    for part in getattr(geometry, "geoms", []):
        converted = polygonal(part)
        polygons.extend(converted.geoms)
    return MultiPolygon(polygons)


def mask_geometry(mask, transform):
    parts = [shape(g) for g, value in shapes(mask.astype("uint8"), mask=mask, transform=transform) if value == 1]
    return unary_union(parts) if parts else MultiPolygon([])


def seed_records(labels, profile):
    parts = defaultdict(list)
    for geometry, rid in shapes(labels, mask=labels > 0, transform=profile["transform"], connectivity=4):
        parts[int(rid)].append(shape(geometry))
    edge_ids = set(np.unique(np.concatenate([labels[0], labels[-1], labels[:, 0], labels[:, -1]])).tolist())
    for rid, components in sorted(parts.items()):
        geometry = MultiPolygon(components)
        repaired = 0
        if not geometry.is_valid:
            before_area = geometry.area
            geometry = polygonal(shapely.make_valid(geometry))
            if not math.isclose(before_area, geometry.area, rel_tol=1e-8, abs_tol=1e-4):
                raise ValueError("Raster polygon repair changed mapped area unexpectedly.")
            repaired = 1
        yield rid, geometry, rid in edge_ids, repaired


def write_seed_layer(path, labels, profile, sigma, roi):
    tmp = path.with_name(path.stem + ".writing.gpkg")
    if tmp.exists():
        tmp.unlink()
    with fiona.open(tmp, "w", driver="GPKG", layer="seed_regions", schema=REGION_SCHEMA,
                    crs_wkt=profile["crs"].to_wkt()) as dst:
        for rid, geometry, edge, repaired in seed_records(labels, profile):
            dst.write({"geometry": mapping(geometry), "properties": {
                "region_id": rid, "method": "seed", "sigma_m": sigma, "area_m2": geometry.area,
                "added_m2": 0.0, "intersects_roi": int(geometry.intersects(roi)),
                "inside_roi": int(roi.covers(geometry)), "work_edge": int(edge), "repaired_vector": repaired}})
    os.replace(tmp, path)


def select_windows(src, roi_size, roi_bounds, margin):
    if roi_bounds:
        if roi_bounds[0] >= roi_bounds[2] or roi_bounds[1] >= roi_bounds[3]:
            raise ValueError("ROI bounds require XMIN < XMAX and YMIN < YMAX.")
        requested = box(*roi_bounds)
    else:
        x, y = (src.bounds.left + src.bounds.right) / 2, (src.bounds.bottom + src.bounds.top) / 2
        requested = box(x - roi_size / 2, y - roi_size / 2, x + roi_size / 2, y + roi_size / 2)
    if requested.is_empty or requested.area <= 0 or not box(*src.bounds).covers(requested):
        raise ValueError("Pilot ROI must be a positive-area rectangle within the DEM.")
    floating = from_bounds(*requested.bounds, transform=src.transform)
    col0, row0 = max(0, math.floor(floating.col_off)), max(0, math.floor(floating.row_off))
    col1, row1 = min(src.width, math.ceil(floating.col_off + floating.width)), min(src.height, math.ceil(floating.row_off + floating.height))
    roi_window = Window(col0, row0, col1 - col0, row1 - row0)
    px, py = math.ceil(margin / src.res[0]), math.ceil(margin / src.res[1])
    left, top = max(0, col0 - px), max(0, row0 - py)
    right, bottom = min(src.width, col1 + px), min(src.height, row1 + py)
    work = Window(left, top, right - left, bottom - top)
    return roi_window, work, box(*window_bounds(roi_window, src.transform))


def input_setup(args):
    root, tile = args.root.resolve(), args.tile
    sources = {"dem": root / "01_data/prepared/dem" / f"{tile}.tif",
               "slope": root / "01_data/prepared/terrain" / tile / "slope.tif",
               "mrvbf": root / "01_data/prepared/terrain" / tile / "mrvbf.tif"}
    for name, path in sources.items():
        if not path.is_file():
            raise ValueError(f"Missing {name}: {path}")
    with rasterio.open(sources["dem"]) as src:
        if not src.crs or not src.crs.is_projected or src.crs.linear_units.lower() not in {"metre", "meter"}:
            raise ValueError("Use a projected DEM with metre coordinates.")
        if src.count != 1 or src.transform.b or src.transform.d:
            raise ValueError("DEM must be single-band and unrotated.")
        margin = 3 * max(args.sigmas_m) + args.max_growth_m + 3 * args.terrain_sigma_m + 4 * max(src.res)
        roi_window, work, roi = select_windows(src, args.roi_size_m, args.roi_bounds, margin)
        full_grid = (src.shape, src.crs, src.transform)
        profile = src.profile.copy()
        profile.update(height=int(work.height), width=int(work.width), transform=src.window_transform(work))
    for key in ("slope", "mrvbf"):
        with rasterio.open(sources[key]) as src:
            if (src.shape, src.crs, src.transform) != full_grid or src.count != 1:
                raise ValueError(f"{key} is not aligned with the DEM. Regenerate or align explicitly first.")
    cells = profile["width"] * profile["height"]
    estimated = cells * 320 / 1024 ** 3
    if estimated > args.max_memory_gb:
        raise ValueError(f"Pilot planning estimate {estimated:.2f} GiB exceeds memory budget. Reduce ROI or explicitly raise budget.")
    for filename in ("collars.gpkg", "resource_area.gpkg", "mined_area.gpkg"):
        path = root / "01_data/prepared/evidence" / filename
        if path.exists() and tile in fiona.listlayers(path):
            sources[filename.split(".")[0]] = path
    identity = {
        "code_sha256": digest(__file__), "legacy_sha256": digest(args.legacy_script),
        "inputs": {str(p): digest(p) for p in sources.values()},
        "sidecars": {str(side): digest(side) for p in sources.values()
                     for side in [Path(str(p) + ".msk"), Path(str(p) + ".aux.xml")] if side.exists()},
        "config": {k: str(v.resolve()) if isinstance(v, Path) else v for k, v in vars(args).items()
                   if k not in {"out", "resume", "max_memory_gb"}},
        "roi_bounds": list(roi.bounds), "work_window": [float(work.col_off), float(work.row_off), float(work.width), float(work.height)],
        "processing_margin_requested_m": margin, "estimated_memory_gib": estimated,
        "libraries": {m.__name__: m.__version__ for m in (np, scipy, rasterio, fiona, skimage, gpd, shapely)},
        "interpretation": "Scale and boundary experiment; no automatic best choice or mineral probability"}
    return sources, work, roi, profile, identity


def prepare_crops(args, sources, work, roi, profile, state, state_path):
    folder = args.out / "inputs"
    folder.mkdir(exist_ok=True)
    paths = [folder / f"{name}.tif" for name in ("dem", "slope", "mrvbf")]
    paths += [folder / "common_analysis_mask.tif"]
    if not stage_valid(state, "inputs", paths):
        validity = np.ones((profile["height"], profile["width"]), dtype=bool)
        for name in ("dem", "slope", "mrvbf"):
            with rasterio.open(sources[name]) as src:
                values = src.read(1, window=work, masked=True).astype("float32")
                array = values.filled(np.nan) * float(src.scales[0]) + float(src.offsets[0])
            validity &= np.isfinite(array)
            write_raster(folder / f"{name}.tif", array.astype("float32"), profile, np.nan)
        dx, dy = abs(profile["transform"].a), abs(profile["transform"].e)
        radius = 3 * max(args.sigmas_m) + args.max_growth_m + 3 * args.terrain_sigma_m + 2 * max(dx, dy)
        size = (2 * math.ceil(radius / dy) + 1, 2 * math.ceil(radius / dx) + 1)
        supported = ndi.minimum_filter(validity.astype("uint8"), size=size, mode="constant", cval=0).astype(bool)
        local = from_bounds(*roi.bounds, transform=profile["transform"])
        rows = slice(round(local.row_off), round(local.row_off + local.height))
        cols = slice(round(local.col_off), round(local.col_off + local.width))
        roi_mask = np.zeros(validity.shape, dtype=bool)
        roi_mask[rows, cols] = True
        common = supported & roi_mask
        if not common.any():
            raise ValueError("No common fully supported pilot area. Choose a larger DEM or a smaller background scale.")
        write_raster(paths[-1], common.astype("uint8"), profile, 255)
        save_stage(state, state_path, "inputs", paths)
    with rasterio.open(paths[-1]) as src:
        common = src.read(1) == 1
    return folder, common


def background_seeds(args, sigma, folder, inputs, profile, roi, state, state_path):
    folder.mkdir(exist_ok=True)
    paths = [folder / n for n in ("background_terrain.tif", "local_relief.tif", "candidate_mask.tif", "seed_regions.tif", "seed_regions.gpkg")]
    key = f"sigma_{sigma:g}_seeds"
    if stage_valid(state, key, paths):
        LOG.info("Reusing seed stage at sigma %g m", sigma)
        return
    with rasterio.open(inputs / "dem.tif") as src:
        dem = src.read(1).astype("float32")
    valid = np.isfinite(dem)
    dx, dy = abs(profile["transform"].a), abs(profile["transform"].e)
    scale = (sigma / dy, sigma / dx)
    support = ndi.gaussian_filter(valid.astype("float32"), scale, mode="constant", cval=0, truncate=3)
    numerator = ndi.gaussian_filter(np.where(valid, dem, 0), scale, mode="constant", cval=0, truncate=3)
    supported = valid & (support >= 0.8)
    background = np.divide(numerator, support, out=np.full_like(dem, np.nan), where=support > 1e-8)
    background[~supported] = np.nan
    relief = (dem - background).astype("float32")
    candidates = supported & (relief >= args.relief_threshold_m)
    labels, _ = ndi.label(candidates, structure=np.ones((3, 3), dtype="uint8"))
    sizes = np.bincount(labels.ravel())
    keep = sizes >= math.ceil(args.min_area_m2 / (dx * dy))
    keep[0] = False
    candidates = keep[labels]
    labels, count = ndi.label(candidates, structure=np.ones((3, 3), dtype="uint8"))
    labels = labels.astype("int32")
    LOG.info("Sigma %g m: %d continuous seed regions; no watershed splitting", sigma, count)
    write_raster(paths[0], background, profile, np.nan)
    write_raster(paths[1], relief, profile, np.nan)
    write_raster(paths[2], np.where(supported, candidates, 255).astype("uint8"), profile, 255)
    write_raster(paths[3], np.where(supported, labels, -1).astype("int32"), profile, -1)
    write_seed_layer(paths[4], labels, profile, sigma, roi)
    save_stage(state, state_path, key, paths)


def refine(args, folder, inputs, legacy):
    refined = folder / "terrain_refined"
    command = ["--candidate-mask", str(folder / "candidate_mask.tif"), "--dem", str(inputs / "dem.tif"),
               "--slope", str(inputs / "slope.tif"), "--mrvbf", str(inputs / "mrvbf.tif"),
               "--out-dir", str(refined), "--terrain-sigma-m", str(args.terrain_sigma_m),
               "--max-growth-fraction", str(args.growth_fraction), "--max-growth-m", str(args.max_growth_m),
               "--mrvbf-stop", "2", "--valley-slope-deg", "5", "--flat-slope-deg", "2",
               "--max-uphill-m", "1", "--max-memory-gb", str(args.max_memory_gb), "--resume"]
    legacy.run(legacy.parser().parse_args(command))
    return refined


def evidence_frames(sources, tile, crs, roi):
    frames = {}
    for key in ("collars", "resource_area", "mined_area"):
        if key in sources:
            frame = gpd.read_file(sources[key], layer=tile).to_crs(crs)
            if frame.geometry.isna().any() or frame.geometry.is_empty.any() or not frame.geometry.is_valid.all():
                raise ValueError(f"Invalid or empty {key} geometry. Prepare a documented copy before overlay.")
            frame = frame[frame.intersects(roi)].copy()
            if key != "collars":
                frame.geometry = frame.geometry.intersection(roi)
            frames[key] = frame
    return frames


def comparison(args, trials, sources, roi, profile, common, state, state_path):
    paths = [args.out / n for n in ("pilot_comparison.gpkg", "comparison_summary.csv", "seed_scale_agreement.tif", "refined_scale_agreement.tif", "pilot_report.json")]
    if stage_valid(state, "comparison", paths):
        LOG.info("All comparison outputs verified; nothing to recompute")
        return
    common_geometry = mask_geometry(common, profile["transform"])
    frames = evidence_frames(sources, args.tile, profile["crs"], roi)
    resources = unary_union(list(frames["resource_area"].geometry)).intersection(common_geometry) if "resource_area" in frames else None
    mined = unary_union(list(frames["mined_area"].geometry)).intersection(common_geometry) if "mined_area" in frames else None
    point_cells = None
    if "collars" in frames and len(frames["collars"]):
        points = frames["collars"].geometry
        rows, cols = rasterio.transform.rowcol(profile["transform"], points.x.to_numpy(), points.y.to_numpy())
        rows, cols = np.asarray(rows), np.asarray(cols)
        inside = (rows >= 0) & (rows < common.shape[0]) & (cols >= 0) & (cols < common.shape[1])
        rows, cols = rows[inside], cols[inside]
        inside = common[rows, cols]
        point_cells = (rows[inside], cols[inside])
    temporary = args.out / "pilot_comparison.writing.gpkg"
    if temporary.exists():
        temporary.unlink()
    polygon_schema = {"geometry": "MultiPolygon", "properties": {"meaning": "str"}}
    for layer_name, geometry, meaning in (
        ("pilot_roi", roi, "Requested pilot area rounded to DEM pixels"),
        ("common_analysis_area", common_geometry, "Shared full finite-neighbourhood support; use for comparison metrics"),
        ("processing_extent", box(*rasterio.transform.array_bounds(profile["height"], profile["width"], profile["transform"])), "Buffered working DEM extent")):
        with fiona.open(temporary, "w", driver="GPKG", layer=layer_name, schema=polygon_schema,
                        crs_wkt=profile["crs"].to_wkt()) as dst:
            dst.write({"geometry": mapping(polygonal(geometry)), "properties": {"meaning": meaning}})
    summary = []
    sums = {"seed": np.zeros(common.shape, dtype="uint8"), "refined": np.zeros(common.shape, dtype="uint8")}
    pixel_area = abs(profile["transform"].a * profile["transform"].e)
    common_area = float(common.sum() * pixel_area)
    for sigma, seed_folder, refined_folder in trials:
        for method, raster_path, vector_path, vector_layer in (
            ("seed", seed_folder / "seed_regions.tif", seed_folder / "seed_regions.gpkg", "seed_regions"),
            ("refined", refined_folder / "hill_regions.tif", refined_folder / "hill_regions.gpkg", "hill_regions")):
            with rasterio.open(raster_path) as src:
                labels = src.read(1)
            if np.any(labels[common] < 0):
                raise ValueError("A trial is missing data inside the common comparison area.")
            present = labels > 0
            sums[method] += present.astype("uint8")
            layer_name = f"{method}_s{sigma:g}".replace(".", "p")
            geometries, total, inside_count, work_edge_count = [], 0, 0, 0
            with fiona.open(vector_path, layer=vector_layer) as src, fiona.open(
                    temporary, "w", driver="GPKG", layer=layer_name, schema=REGION_SCHEMA,
                    crs_wkt=profile["crs"].to_wkt()) as dst:
                for feature in src:
                    geometry = shape(feature["geometry"])
                    if not geometry.intersects(roi):
                        continue
                    props = dict(feature["properties"])
                    rid = int(props["region_id"])
                    work_edge = int(props.get("work_edge", 0))
                    if method == "refined":
                        border = np.concatenate([labels[0], labels[-1], labels[:, 0], labels[:, -1]])
                        work_edge = int(rid in border)
                    repaired = 0
                    if not geometry.is_valid:
                        before_area = geometry.area
                        geometry = polygonal(shapely.make_valid(geometry))
                        if not math.isclose(before_area, geometry.area, rel_tol=1e-8, abs_tol=1e-4):
                            raise ValueError("Display polygon repair altered mapped area.")
                        repaired = 1
                    inside = int(roi.covers(geometry))
                    dst.write({"geometry": mapping(polygonal(geometry)), "properties": {
                        "region_id": rid, "method": method, "sigma_m": sigma, "area_m2": geometry.area,
                        "added_m2": float(props.get("added_m2", 0)), "intersects_roi": 1,
                        "inside_roi": inside, "work_edge": work_edge,
                        "repaired_vector": int(props.get("repaired_vector", repaired))}})
                    geometries.append(geometry)
                    total += 1
                    inside_count += inside
                    work_edge_count += work_edge
            mapped = unary_union(geometries).intersection(common_geometry)
            mapped_area = float((present & common).sum() * pixel_area)
            row = {"layer": layer_name, "method": method, "gaussian_sigma_m": sigma,
                   "roi_objects": total, "objects_fully_inside_roi": inside_count,
                   "objects_touching_processing_edge": work_edge_count,
                   "common_area_km2": common_area / 1e6, "mapped_area_common_km2": mapped_area / 1e6,
                   "mapped_fraction": mapped_area / common_area,
                   "eligible_collar_records": len(point_cells[0]) if point_cells is not None else 0,
                   "captured_collar_records": int(present[point_cells].sum()) if point_cells is not None else 0,
                   "resource_area_common_km2": resources.area / 1e6 if resources is not None else None,
                   "resource_capture_fraction": mapped.intersection(resources).area / resources.area if resources is not None and resources.area else None,
                   "mapped_mined_overlap_km2": mapped.intersection(mined).area / 1e6 if mined is not None else None}
            if row["eligible_collar_records"]:
                row["collar_capture_fraction"] = row["captured_collar_records"] / row["eligible_collar_records"]
            else:
                row["collar_capture_fraction"] = None
            summary.append(row)
    for key, frame in frames.items():
        if len(frame):
            frame.to_file(temporary, layer={"collars": "evidence_collars", "resource_area": "evidence_resources", "mined_area": "evidence_mined"}[key], driver="GPKG", index=False)
    os.replace(temporary, paths[0])
    with paths[1].open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    for method, target in (("seed", paths[2]), ("refined", paths[3])):
        array = np.where(common, sums[method] / len(trials), -9999).astype("float32")
        write_raster(target, array, profile, -9999.0)
    report = {"tile": args.tile, "roi_bounds": list(roi.bounds), "common_area_km2": common_area / 1e6,
              "trials": summary, "automatic_best_method": None,
              "notes": ["Gaussian sigma differs from a TPI radius or MRVBF coarse-cell spacing.",
                        "Relief threshold and area are held constant, not optimized.",
                        "Agreement rasters are inclusion frequencies across the tested scales, not hill probabilities.",
                        "Resource/collar capture is development association, not independent boundary accuracy.",
                        "Higher capture can result from larger mapped area; compare both and inspect mismatches.",
                        "Connected regions are retained; no summit splitting or rugged/flat classifier is applied.",
                        "Objects can extend beyond the ROI; inside_roi and work_edge flags identify completeness issues.",
                        "Growth capped at the processing boundary can affect truncated objects; use flags before object-level interpretation.",
                        "Mined outlines provide context; no pre-mining geometry is reconstructed."]}
    json_write(paths[4], report)
    save_stage(state, state_path, "comparison", paths)
    LOG.info("Comparison package ready: %s", paths[0])


def run(args):
    args.root = args.root.resolve()
    args.out = (args.out or args.root / "03_runs/pilot" / args.tile / "geometry_pilot").resolve()
    args.legacy_script = args.legacy_script.resolve()
    if not args.legacy_script.is_file():
        raise ValueError(f"Pinned refinement script missing: {args.legacy_script}")
    sources, work, roi, profile, identity = input_setup(args)
    if any(args.out == p.parent for p in sources.values()):
        raise ValueError("Use a dedicated pilot output folder separate from source files.")
    args.out.mkdir(parents=True, exist_ok=True)
    lock = args.out / ".pilot.lock"
    fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    os.write(fd, str(os.getpid()).encode())
    os.close(fd)
    handler = logging.FileHandler(args.out / "pilot.log", encoding="utf-8")
    handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    logging.getLogger().addHandler(handler)
    try:
        state_path = args.out / "pilot_manifest.json"
        if state_path.exists():
            if not args.resume:
                raise ValueError("Pilot exists. Rerun the identical command with --resume, or use a new folder.")
            state = json.loads(state_path.read_text(encoding="utf-8"))
            if state["identity"] != identity:
                raise ValueError("Pilot inputs, settings, code or versions changed. Choose a new output folder.")
        else:
            if any(p.name not in {".pilot.lock", "pilot.log"} for p in args.out.iterdir()):
                raise ValueError("Output folder is not empty and has no pilot manifest. Choose another folder.")
            state = {"identity": identity, "status": "running", "stages": {}}
        json_write(state_path, state)
        LOG.info("Pilot ROI %s; processing grid %d x %d; estimated memory %.2f GiB", roi.bounds,
                 profile["width"], profile["height"], identity["estimated_memory_gib"])
        inputs, common = prepare_crops(args, sources, work, roi, profile, state, state_path)
        spec = importlib.util.spec_from_file_location("pilot_refinement_reference", args.legacy_script)
        legacy = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(legacy)
        legacy.load_dependencies()
        trials = []
        for sigma in sorted(args.sigmas_m):
            folder = args.out / ("sigma_" + format(sigma, "g").replace(".", "p"))
            background_seeds(args, sigma, folder, inputs, profile, roi, state, state_path)
            refined = refine(args, folder, inputs, legacy)
            trials.append((sigma, folder, refined))
        comparison(args, trials, sources, roi, profile, common, state, state_path)
        state["status"] = "complete"
        json_write(state_path, state)
        LOG.info("Pilot complete; no method has been automatically selected")
    finally:
        logging.getLogger().removeHandler(handler)
        handler.close()
        lock.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--tile", default="tile_3")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--roi-size-m", type=float, default=10000)
    parser.add_argument("--roi-bounds", type=float, nargs=4, metavar=("XMIN", "YMIN", "XMAX", "YMAX"))
    parser.add_argument("--sigmas-m", type=float, nargs="+", default=[250, 500, 1000])
    parser.add_argument("--relief-threshold-m", type=float, default=5)
    parser.add_argument("--min-area-m2", type=float, default=10000)
    parser.add_argument("--growth-fraction", type=float, default=0.2)
    parser.add_argument("--max-growth-m", type=float, default=200)
    parser.add_argument("--terrain-sigma-m", type=float, default=25)
    parser.add_argument("--max-memory-gb", type=float, default=4)
    parser.add_argument("--legacy-script", type=Path,
                        default=Path(__file__).with_name("_geometry_reference") / "04b_refine_hill_boundaries.py")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    numeric = [args.roi_size_m, args.relief_threshold_m, args.min_area_m2, args.growth_fraction,
               args.max_growth_m, args.terrain_sigma_m, args.max_memory_gb, *args.sigmas_m]
    if not all(math.isfinite(x) and x > 0 for x in numeric):
        parser.error("All scales, thresholds, areas and budgets must be positive finite values.")
    if len(args.sigmas_m) > 10 or len(set(args.sigmas_m)) != len(args.sigmas_m):
        parser.error("Provide at most ten distinct background sigmas.")
    if args.roi_bounds and not all(math.isfinite(x) for x in args.roi_bounds):
        parser.error("ROI coordinates must be finite.")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    try:
        run(args)
    except Exception as exc:
        LOG.error("Pilot failed: %s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
