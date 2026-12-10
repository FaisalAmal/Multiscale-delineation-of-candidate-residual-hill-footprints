#!/usr/bin/env python3
"""Extend the archived positive-relief seed recipe to the prepared DEM tiles."""
import argparse
from importlib import import_module
import logging
from pathlib import Path

import fiona
import numpy as np
import rasterio
from scipy import ndimage as ndi
from shapely.geometry import mapping


SIGMAS = (250, 500, 1000)
TILES = ("tile_1", "tile_2", "tile_3", "tile_4", "tile_5-6", "tile_7", "tile_8")
RELIEF_M = 5
MIN_AREA_M2 = 10_000
MIN_WEIGHT = .8
LOG = logging.getLogger(__name__)


def radii(res, sigma):
    return tuple(int(3 * sigma / size + .5) for size in res[::-1])


def full_support(valid, radius):
    return ndi.minimum_filter(valid, size=tuple(2 * r + 1 for r in radius), mode="constant", cval=0)


def make_labels(dem, valid, res, sigma):
    pixels = tuple(sigma / size for size in res[::-1])
    support = ndi.gaussian_filter(valid.astype("float32"), pixels, mode="constant", cval=0, truncate=3)
    background = ndi.gaussian_filter(np.where(valid, dem, 0), pixels, mode="constant", cval=0, truncate=3)
    eligible = valid & (support >= MIN_WEIGHT)
    np.divide(background, support, out=background, where=eligible)
    labels, _ = ndi.label(eligible & (dem - background >= RELIEF_M), structure=np.ones((3, 3)))
    area = np.prod(res)
    keep = np.bincount(labels.ravel()) >= np.ceil(MIN_AREA_M2 / area)
    keep[0] = False
    labels, _ = ndi.label(keep[labels], structure=np.ones((3, 3)))
    return np.where(eligible, labels, -1).astype("int32")


def support_counts(labels, mask, size):
    return np.bincount(labels[mask & (labels > 0)], minlength=size)


def write_vectors(path, labels, profile, sigma, support, common, pilot):
    size = int(labels.max()) + 1
    count = np.bincount(np.maximum(labels, 0).ravel(), minlength=size)
    fully = support_counts(labels, support, size)
    common_count = support_counts(labels, common, size)
    schema = {"geometry": "MultiPolygon", "properties": {
        "region_id": "int", "sigma_m": "int", "area_m2": "float", "work_edge": "int",
        "full_support_frac": "float", "common_support_frac": "float", "vector_repaired": "int"}}
    with fiona.open(path, "w", driver="GPKG", layer="seed_regions", schema=schema,
                    crs_wkt=profile["crs"].to_wkt()) as dst:
        records = []
        for rid, geom, edge, repaired in pilot.seed_records(labels, profile):
            records.append({"geometry": mapping(geom), "properties": {
                "region_id": rid, "sigma_m": sigma, "area_m2": geom.area,
                "work_edge": int(edge), "full_support_frac": float(fully[rid]/count[rid]),
                "common_support_frac": float(common_count[rid]/count[rid]), "vector_repaired": repaired}})
        dst.writerecords(records)
    return len(records)


def run_tile(root, out, tile, pilot):
    source = root / "01_data/prepared/dem" / f"{tile}.tif"
    old = root / "03_runs/pilot/tile_5-6"
    reused = tile == "tile_5-6"
    grid = old / "sigma_500/seed_regions.tif" if reused else source
    with rasterio.open(grid) as src:
        profile, res = src.profile, src.res
        if not src.crs or not src.crs.is_projected or src.crs.linear_units.lower() not in {"metre", "meter"}:
            raise ValueError(f"{tile}: expected a projected metre grid")
        if src.transform.b or src.transform.d or src.count != 1:
            raise ValueError(f"{tile}: expected a north-up single-band grid")
        radius = radii(res, max(SIGMAS))
        base = {"tile": tile, "source_dem": str(source), "grid": str(grid), "res_m": list(res),
                "shape": list(src.shape), "largest_kernel_radius_cells_yx": list(radius)}
        if any(n < 2*r+1 for n, r in zip(src.shape, radius)):
            return {**base, "status": "skipped", "reason": "DEM narrower than the full 1000 m Gaussian kernel"}
        if not reused:
            dem = src.read(1, masked=True).astype("float32").filled(np.nan)
            dem = dem * np.float32(src.scales[0]) + np.float32(src.offsets[0])
            valid = np.isfinite(dem)
            common = full_support(valid, radius)
    if reused:
        with rasterio.open(old / "sigma_1000/full_background_support.tif") as src:
            common = src.read(1) == 1
    base["common_full_support_km2"] = float(common.sum()*np.prod(res)/1e6)
    if common.sum()*np.prod(res) < MIN_AREA_M2:
        return {**base, "status": "skipped", "reason": "Fully supported interior smaller than a minimum-area seed"}
    tile_out = out / tile
    tile_out.mkdir(exist_ok=True)
    common_path = tile_out / "common_full_support.tif"
    pilot.write_raster(common_path, common.astype("uint8"), profile, 255)
    base.update(status="complete", reused_archived_labels=reused, source_dem_sha256=pilot.digest(source),
                common_support_path=str(common_path), scales={})
    for sigma in SIGMAS:
        if reused:
            folder = old / f"sigma_{sigma}"
            labels_path = folder / "seed_regions.tif"
            vector_path = folder / "seed_regions.gpkg"
            with fiona.open(vector_path, layer="seed_regions") as frame:
                count = len(frame)
        else:
            labels = make_labels(dem, valid, res, sigma)
            labels_path = tile_out / f"labels_{sigma}.tif"
            vector_path = tile_out / f"seeds_{sigma}.gpkg"
            pilot.write_raster(labels_path, labels, profile, -1)
            support = common if sigma == max(SIGMAS) else full_support(valid, radii(res, sigma))
            count = write_vectors(vector_path, labels, profile, sigma, support, common, pilot)
        base["scales"][str(sigma)] = {"labels": str(labels_path), "vectors": str(vector_path),
                                      "label_sha256": pilot.digest(labels_path),
                                      "vector_sha256": pilot.digest(vector_path), "objects": count}
        LOG.info("%s %d m: %d footprints", tile, sigma, count)
    return base


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    root, out = args.root.resolve(), args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    report_path = out / "delineation_report.json"
    if report_path.exists() or any(out.iterdir()):
        raise ValueError("Use a new delineation output folder")
    pilot = import_module("03_run_geometry_pilot")
    report = {"status": "running", "scale_sigma_m": SIGMAS, "relief_threshold_m": RELIEF_M,
              "min_area_m2": MIN_AREA_M2, "min_gaussian_weight": MIN_WEIGHT, "truncate": 3,
              "seed_connectivity": 8, "tiles": []}
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    for tile in TILES:
        LOG.info("Delineating %s", tile)
        report["tiles"].append(run_tile(root, out, tile, pilot))
        pilot.json_write(report_path, report)
    report["status"] = "complete"
    pilot.json_write(report_path, report)


if __name__ == "__main__":
    main()
