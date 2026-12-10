#!/usr/bin/env python3
"""Refine ORIGINAL Script 04 candidate regions using DEM, slope and raw MRVBF.

Python >=3.10; dependencies: numpy, scipy, rasterio, scikit-image, fiona.
Standalone: no import of Scripts 01-04 and no modification of their outputs.

Example (one line; run from the project root):
    python 04b_refine_hill_boundaries.py --candidate-mask geometry/candidate_mask.tif --dem dem/training_area.tif --slope features/training_area/slope.tif --mrvbf features/training_area/mrvbf.tif --out-dir geometry_refined

Method: label original mask with 8-connectivity (one region per continuous
hill mass, including diagonal continuity), preserve EVERY seed pixel, and
grow ONLY from original boundaries. No summit markers or watershed splitting.
Growth occurs on a 4-neighbour, metre-aware minimum-cost graph, restricted to
each region's nearest-seed territory. Terrain costs and barriers stop growth
so the resulting distance varies around a region. MRVBF is stopping evidence,
not a mask to fill, close, buffer, or follow along valley bottoms.

Hard barriers OUTSIDE seeds:
  * MRVBF >= --mrvbf-stop AND smoothed input slope <= --valley-slope-deg;
  * BOTH smoothed input slope and DEM-derived slope <= --flat-slope-deg,
    to resist spreading through gaps in the MRVBF valley signal;
  * smoothed elevation above the nearest seed pixel by > --max-uphill-m;
  * missing terrain data/insufficient smoothing support;
  * separator strips at boundaries between different seed territories.

Each region's physical growth cap = --max-growth-fraction * sqrt(seed_area/pi),
optionally capped by --max-growth-m. This is a safety limit, NOT a fixed buffer
or inferred hill foot. The minimum-cost budget equals that region's cap in
weighted metres. Cost density = 1 + MRVBF penalty + gentle-slope penalty +
positive profile-concavity penalty. Derivatives use a normalized Gaussian DEM
with default sigma = 3 geometric-mean pixels. Profile concavity is a directional
second elevation derivative divided by (1+gradient^2)^1.5, in 1/metre; positive
means concave-up in this script (do not assume another program's sign convention).

The nearest-seed height ceiling is NOT a strictly downhill path constraint.
Territories are based on Euclidean proximity, NOT a calibrated drainage divide.
Default thresholds/weights are transparent trial heuristics, not fitted geology.
Growth that exhausts its cap/budget is flagged as unresolved rather than claimed
to be a detected hill foot. Retains existing rugged candidates for later analysis.
MRVBF gaps can still give incomplete boundaries, but CANNOT create new contact
between different original regions: a raster gap is enforced and verified with
8-connectivity, including diagonal contact. Originally connected regions stay
connected. Every output region contains its original seed and no orphan additions.

Inputs must be aligned single-band north-up projected GeoTIFFs. Tiny SAGA grid
rounding differences are allowed (<= --alignment-tolerance-pixels at all four
corners); material misalignment is rejected, not silently resampled. Raw slope
is degrees by default; --slope-units radians supports raw radians. Use raw
mrvbf.tif, NOT mrvbf_std.tif; raw MRVBF has its original dimensionless index.
All raster band scales/offsets are applied. DEM elevation is metres after
--z-factor. Original seeds with missing terrain data are retained and reported;
growth cannot cross missing data. Candidate-mask values must be exactly 0/1.

Outputs: refined_candidate_mask.tif (0/1, nodata 255), hill_regions.tif and
seed_regions.tif (0 background, -1 nodata), hill_regions.gpkg (one MultiPolygon
per 8-connected region), added_foothills.tif, boundary_flags.tif, growth_constraints.tif,
terrain_slope.tif, profile_concavity.tif, hill_region_summary.csv, run_report.json.
Internal checkpoint rasters: growth_owner.tif, growth_cost.tif; limits in
growth_limits.json. --resume verifies hashes before reusing a prepared or final
stage; changed inputs/settings/code/dependencies require a new output directory
or --overwrite. No partial growth stage is reused after an interrupted run.
Whole-raster preparation is estimated at 220 bytes/cell; per-region graph arrays
also need RAM. --max-memory-gb is a planning check, not a hard allocation limit.

References for components (the combined refinement is experimental):
https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2002WR001426
https://scikit-image.org/docs/stable/api/skimage.graph.html#skimage.graph.MCP_Geometric
https://docs.scipy.org/doc/scipy/reference/generated/scipy.ndimage.gaussian_filter.html
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import math
import os
from pathlib import Path
import sys
import time

VERSION = '1.0.0'
LOG = logging.getLogger('hill_refinement')
PREPARED = ['seed_regions.tif', 'growth_owner.tif', 'growth_cost.tif',
            'growth_constraints.tif', 'terrain_slope.tif', 'profile_concavity.tif',
            'growth_limits.json']
FINAL = ['hill_regions.tif', 'refined_candidate_mask.tif', 'added_foothills.tif',
         'boundary_flags.tif', 'hill_regions.gpkg', 'hill_region_summary.csv', 'run_report.json']
REASONS = {0: 'original seed', 1: 'growth allowed', 2: 'MRVBF valley barrier',
           3: 'flat terrain barrier', 4: 'height ceiling', 5: 'region separator',
           6: 'outside size-based growth cap', 7: 'missing data or smoothing support',
           255: 'candidate-mask nodata'}
FLAGS = {1: 'adjacent MRVBF barrier', 2: 'adjacent flat barrier', 4: 'adjacent height ceiling',
         8: 'adjacent separator', 16: 'adjacent missing terrain data',
         32: 'adjacent size-based cap', 64: 'adjacent allowed but unreached terrain (cost budget)',
         128: 'candidate-mask nodata or raster edge'}


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--candidate-mask', type=Path, required=True)
    p.add_argument('--dem', type=Path, required=True)
    p.add_argument('--slope', type=Path, required=True)
    p.add_argument('--mrvbf', type=Path, required=True)
    p.add_argument('--out-dir', type=Path, default=Path('geometry_refined'))
    p.add_argument('--terrain-sigma-m', type=float, help='Gaussian sigma; default 3 geometric-mean pixels')
    p.add_argument('--mrvbf-stop', type=float, default=2.0)
    p.add_argument('--valley-slope-deg', type=float, default=5.0)
    p.add_argument('--flat-slope-deg', type=float, default=2.0)
    p.add_argument('--max-uphill-m', type=float, default=1.0)
    p.add_argument('--max-growth-fraction', type=float, default=0.5,
                   help='Cap = fraction of equivalent seed radius (default .5)')
    p.add_argument('--max-growth-m', type=float, help='Optional additional absolute cap')
    p.add_argument('--mrvbf-weight', type=float, default=2.0)
    p.add_argument('--flat-weight', type=float, default=2.0)
    p.add_argument('--concavity-weight', type=float, default=1.0)
    p.add_argument('--concavity-scale', type=float, default=0.002, help='Positive concavity reference, 1/m')
    p.add_argument('--gap-cells', type=int, default=1,
                   help='Separator interface dilation radius in cells; >=1. Seeds never eroded.')
    p.add_argument('--min-support', type=float, default=0.9)
    p.add_argument('--slope-units', choices=['degrees', 'radians'], default='degrees')
    p.add_argument('--z-factor', type=float, default=1.0)
    p.add_argument('--alignment-tolerance-pixels', type=float, default=0.001)
    p.add_argument('--max-memory-gb', type=float, default=8.0)
    action = p.add_mutually_exclusive_group()
    action.add_argument('--resume', action='store_true')
    action.add_argument('--overwrite', action='store_true')
    p.add_argument('--verbose', action='store_true')
    return p


def load_dependencies():
    global np, scipy, ndi, rasterio, shapes, skimage, MCP_Geometric, fiona
    import numpy as np
    import scipy
    from scipy import ndimage as ndi
    import rasterio
    from rasterio.features import shapes
    import skimage
    from skimage.graph import MCP_Geometric
    import fiona


def check_number(value, name, zero=False):
    if not math.isfinite(value) or value < 0 or (not zero and value == 0):
        raise ValueError(f'{name} must be finite and {">= 0" if zero else "> 0"}')


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as src:
        for block in iter(lambda: src.read(8*1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    temporary = path.with_name(path.stem + '.partial.json')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False), encoding='utf-8')
    os.replace(temporary, path)


def write_tif(path, data, profile, nodata):
    temporary = path.with_name(path.stem + '.partial.tif')
    with rasterio.open(temporary, 'w', driver='GTiff', width=profile['width'],
                       height=profile['height'], crs=profile['crs'], transform=profile['transform'],
                       count=1, dtype=data.dtype.name, nodata=nodata, tiled=True,
                       blockxsize=256, blockysize=256, compress='deflate', BIGTIFF='IF_SAFER') as dst:
        dst.write(data, 1)
        dst.update_tags(software=f'04b_refine_hill_boundaries.py {VERSION}')
    os.replace(temporary, path)


def read_array(path):
    with rasterio.open(path) as src:
        return src.read(1)


def read_terrain(path):
    with rasterio.open(path) as src:
        raw = src.read(1, masked=True).astype('float32')
        values = raw.filled(np.nan)
        values = values*float(src.scales[0]) + float(src.offsets[0])
    return values, np.isfinite(values)


def validate_inputs(args):
    paths = {name: getattr(args, name) for name in ('candidate_mask', 'dem', 'slope', 'mrvbf')}
    metadata = {}
    for name, path in paths.items():
        if not path.is_file():
            raise ValueError(f'{name} file does not exist: {path}')
        if path.suffix.lower() not in ('.tif', '.tiff'):
            raise ValueError(f'{name} must be a self-contained GeoTIFF, not VRT/external data')
        if name in ('slope', 'mrvbf') and '_std' in path.stem.lower():
            raise ValueError(f'{name}: use the raw raster, not a standardized *_std.tif')
        with rasterio.open(path) as src:
            if src.count != 1 or min(src.shape) < 3:
                raise ValueError(f'{name} must be a single-band raster at least 3 by 3 pixels')
            if src.crs is None or not src.crs.is_projected:
                raise ValueError(f'{name} requires a projected CRS with known linear units')
            t = src.transform
            if t.b != 0 or t.d != 0 or t.a <= 0 or t.e >= 0:
                raise ValueError(f'{name} must be north-up and unrotated')
            if not math.isfinite(float(src.scales[0])) or src.scales[0] == 0 or not math.isfinite(float(src.offsets[0])):
                raise ValueError(f'{name} has invalid band scale/offset')
            metadata[name] = dict(path=str(path.resolve()), shape=list(src.shape), crs=src.crs.to_string(),
                                  transform=list(t), scale=float(src.scales[0]), offset=float(src.offsets[0]))
            if name == 'candidate_mask':
                if src.scales[0] != 1 or src.offsets[0] != 0:
                    raise ValueError('Candidate mask must have identity band scale/offset')
                profile = src.profile.copy()
                _, factor = src.crs.linear_units_factor
                check_number(factor, 'CRS metre conversion')
                dx, dy = t.a*factor, -t.e*factor
                corners = [(0, 0), (src.width, 0), (0, src.height), (src.width, src.height)]
            else:
                if src.shape != (profile['height'], profile['width']) or src.crs != profile['crs']:
                    raise ValueError(f'{name} shape/CRS differs from candidate mask; align it explicitly first')
                maximum_offset = 0.0
                ref = profile['transform']
                for col, row in corners:
                    x0, y0 = ref*(col, row)
                    x1, y1 = t*(col, row)
                    maximum_offset = max(maximum_offset, abs(x1-x0)/ref.a, abs(y1-y0)/abs(ref.e))
                if maximum_offset > args.alignment_tolerance_pixels:
                    raise ValueError(f'{name} grid mismatch {maximum_offset:.6g} pixels exceeds tolerance. Re-align externally; no implicit resampling is performed.')
                metadata[name]['max_grid_offset_pixels'] = maximum_offset
    return profile, dx, dy, metadata


def smooth_valid(values, valid, sigma):
    support = ndi.gaussian_filter(valid.astype('float32'), sigma, mode='constant', cval=0, truncate=3)
    numerator = ndi.gaussian_filter(np.where(valid, values, 0).astype('float32'), sigma,
                                    mode='constant', cval=0, truncate=3)
    return np.divide(numerator, support, out=np.zeros_like(numerator), where=support > 1e-8), support


def different_neighbours(labels):
    """Detect 8-neighbour interfaces, ignoring zero background."""
    high = ndi.maximum_filter(labels, size=3, mode='constant', cval=0)
    sentinel = np.iinfo('int32').max
    low = ndi.minimum_filter(np.where(labels > 0, labels, sentinel), size=3,
                             mode='constant', cval=sentinel)
    return (labels > 0) & (high != low)


def prepare(args, profile, dx, dy):
    with rasterio.open(args.candidate_mask) as src:
        mask = src.read(1, masked=True)
    mask_valid = ~np.ma.getmaskarray(mask)
    if np.any(mask_valid & ~np.isin(mask.data, [0, 1])):
        raise ValueError('Candidate mask must contain only 0 and 1 in valid cells; use original candidate_mask.tif, not hill_objects.tif')
    seeds, count = ndi.label(mask_valid & (mask.data == 1), structure=np.ones((3, 3), dtype='uint8'))
    seeds = seeds.astype('int32')
    dem, dem_valid = read_terrain(args.dem)
    dem *= args.z_factor
    dem_valid &= np.isfinite(dem)
    slope, slope_valid = read_terrain(args.slope)
    if args.slope_units == 'radians':
        slope = np.rad2deg(slope)
    if np.any(slope_valid & ((slope < -1e-5) | (slope > 90.0001))):
        raise ValueError('Raw slope must be in [0,90] degrees after conversion; check --slope-units')
    mrvbf, mrvbf_valid = read_terrain(args.mrvbf)
    if np.any(mrvbf_valid & (mrvbf < -1e-5)):
        raise ValueError('Raw MRVBF contains negative values; check nodata/scaling and whether it was standardized')
    if not dem_valid.any() or not slope_valid.any() or not mrvbf_valid.any():
        raise ValueError('One or more terrain inputs has no valid finite values')
    sigma_m = args.terrain_sigma_m if args.terrain_sigma_m is not None else 3*math.sqrt(dx*dy)
    sigma = (sigma_m/dy, sigma_m/dx)
    z, z_support = smooth_valid(dem, dem_valid, sigma)
    s, s_support = smooth_valid(slope, slope_valid, sigma)
    data_valid = mask_valid & dem_valid & slope_valid & mrvbf_valid
    supported = (z_support >= args.min_support) & (s_support >= args.min_support)
    # Derivatives require supported neighbours; gaps themselves remain hard barriers.
    analysis_valid = data_valid & ndi.binary_erosion(supported, border_value=0)
    gy, gx = np.gradient(z, dy, dx)
    gradient2 = gx*gx + gy*gy
    dem_slope = np.rad2deg(np.arctan(np.sqrt(gradient2))).astype('float32')
    gxy, gxx = np.gradient(gx, dy, dx)
    gyy, gyx = np.gradient(gy, dy, dx)
    concavity = np.divide(gx*gx*gxx + gx*gy*(gxy+gyx) + gy*gy*gyy,
                          gradient2*np.power(1+gradient2, 1.5),
                          out=np.zeros_like(z), where=gradient2 > 1e-8)
    del gx, gy, gxx, gxy, gyy, gyx, gradient2, dem, slope, z_support, s_support
    sizes = np.bincount(seeds.ravel(), minlength=count+1)
    limits = np.zeros(count+1, dtype='float32')
    limits[1:] = args.max_growth_fraction*np.sqrt(sizes[1:]*dx*dy/np.pi)
    if args.max_growth_m is not None:
        limits[1:] = np.minimum(limits[1:], args.max_growth_m)
    LOG.info('%d original connected regions; smoothing sigma %.2f m; per-region growth caps vary with seed area', count, sigma_m)
    if count:
        distance, indices = ndi.distance_transform_edt(seeds == 0, sampling=(dy, dx), return_indices=True)
        owner = seeds[tuple(indices)]
        above_seed = z - z[tuple(indices)]
        del indices
        valley = (mrvbf >= args.mrvbf_stop) & (s <= args.valley_slope_deg)
        flat = (s <= args.flat_slope_deg) & (dem_slope <= args.flat_slope_deg)
        uphill = above_seed > args.max_uphill_m
        within_cap = distance <= limits[owner]
        separator = different_neighbours(owner)
        if args.gap_cells > 1:
            separator = ndi.binary_dilation(separator, structure=np.ones((3, 3)), iterations=args.gap_cells-1)
        reasons = np.full(seeds.shape, 1, dtype='uint8')
        reasons[~within_cap] = 6
        reasons[uphill & within_cap] = 4
        reasons[flat & within_cap] = 3
        reasons[valley & within_cap] = 2
        reasons[separator & within_cap] = 5
        reasons[~analysis_valid] = 7
        reasons[~mask_valid] = 255
        reasons[seeds > 0] = 0
        allowed = reasons == 1
        owner = np.where(allowed | (seeds > 0), owner, 0).astype('int32')
        # Penalties act before hard barriers: moderate valley/foot evidence slows growth.
        cost = (1 + args.mrvbf_weight*np.clip(mrvbf/args.mrvbf_stop, 0, 2)
                + args.flat_weight*np.maximum(1-s/args.valley_slope_deg, 0)**2
                + args.concavity_weight*np.clip(np.maximum(concavity, 0)/args.concavity_scale, 0, 3)).astype('float32')
        cost = np.where(allowed, cost, np.nan).astype('float32')
        # Retain unsupported original seeds, but do not use them as growth sources.
        cost[(seeds > 0) & analysis_valid] = 0
        del distance, above_seed, within_cap, separator, flat, uphill, allowed
        seed_valley = int(np.sum((seeds > 0) & valley))
    else:
        owner = np.zeros(seeds.shape, dtype='int32')
        cost = np.full(seeds.shape, np.nan, dtype='float32')
        reasons = np.where(mask_valid, 6, 255).astype('uint8')
        seed_valley = 0
    info = dict(region_count=count, limits_m=limits.tolist(), terrain_sigma_m=sigma_m,
                seed_pixels=int((seeds > 0).sum()), seed_pixels_on_valley_barrier=seed_valley,
                seed_pixels_without_terrain_support=int(np.sum((seeds > 0) & ~analysis_valid)),
                unsupported_seed_pixels_by_region=np.bincount(seeds[(seeds > 0) & ~analysis_valid], minlength=count+1).tolist(),
                analysis_valid_pixels=int(analysis_valid.sum()),
                reason_counts={REASONS[int(v)]: int(n) for v, n in zip(*np.unique(reasons, return_counts=True))})
    if info['seed_pixels_without_terrain_support']:
        LOG.warning('%d seed cells lack full terrain support; retained, but growth cannot cross missing data', info['seed_pixels_without_terrain_support'])
    write_tif(args.out_dir/'seed_regions.tif', np.where(mask_valid, seeds, -1).astype('int32'), profile, -1)
    write_tif(args.out_dir/'growth_owner.tif', owner, profile, 0)
    write_tif(args.out_dir/'growth_cost.tif', cost, profile, np.nan)
    write_tif(args.out_dir/'growth_constraints.tif', reasons, profile, 255)
    write_tif(args.out_dir/'terrain_slope.tif', np.where(analysis_valid, dem_slope, np.nan).astype('float32'), profile, np.nan)
    write_tif(args.out_dir/'profile_concavity.tif', np.where(analysis_valid, concavity, np.nan).astype('float32'), profile, np.nan)
    write_json(args.out_dir/'growth_limits.json', info)


def verify_topology(labels, seeds):
    seed_positive = seeds > 0
    if not np.array_equal(labels[seed_positive], seeds[seed_positive]):
        raise RuntimeError('Seed preservation check failed')
    if different_neighbours(labels).any():
        raise RuntimeError('Different regions touch, including diagonally; separation invariant failed')
    union_labels, count = ndi.label(labels > 0, structure=np.ones((3, 3)))
    n_seeds = int(seeds.max())
    if count != n_seeds:
        raise RuntimeError('New connection or orphan component detected')
    mapping = np.zeros(count+1, dtype='int32')
    # Every labelled output component must contain exactly one seed identity.
    mapping[union_labels[seed_positive]] = seeds[seed_positive]
    if not np.array_equal(mapping[union_labels], labels):
        raise RuntimeError('Output regions do not have a one-to-one relationship to original seeds')


def grow(out, dx, dy):
    seeds = np.maximum(read_array(out/'seed_regions.tif'), 0)
    owner = read_array(out/'growth_owner.tif')
    cost = read_array(out/'growth_cost.tif')
    limits = json.loads((out/'growth_limits.json').read_text(encoding='utf-8'))
    labels = seeds.copy()
    count = int(seeds.max())
    boundary = (seeds > 0) & ~ndi.binary_erosion(seeds > 0, border_value=0)
    boxes = ndi.find_objects(owner)
    for region_id, box in enumerate(boxes, 1):
        if box is None:
            continue
        local_seeds = seeds[box] == region_id
        allowed = (owner[box] == region_id) & np.isfinite(cost[box]) & ~local_seeds
        if not allowed.any():
            continue
        starts = np.argwhere(boundary[box] & local_seeds & np.isfinite(cost[box]))
        if not len(starts):
            continue
        local_cost = np.where(allowed, cost[box], np.inf).astype('float64')
        local_cost[tuple(starts.T)] = 0
        graph = MCP_Geometric(local_cost, fully_connected=False, sampling=(dy, dx))
        cumulative, traceback = graph.find_costs(starts)
        reached = allowed & (cumulative <= limits['limits_m'][region_id])
        labels[box][reached] = region_id
        del graph, local_cost, cumulative, traceback
        if region_id % max(1, count//10) == 0:
            LOG.info('Growth: %d/%d regions', region_id, count)
    LOG.info('Verifying seeds, continuity, separation and absence of orphan regions')
    verify_topology(labels, seeds)
    return seeds, labels, owner, limits


def boundary_flags(labels, reasons):
    edge = (labels > 0) & ~ndi.binary_erosion(labels > 0, border_value=0)
    flags = np.zeros(labels.shape, dtype='uint16')
    for reason, bit in ((2, 1), (3, 2), (4, 4), (5, 8), (7, 16), (6, 32), (255, 128)):
        near = ndi.maximum_filter((reasons == reason).astype('uint8'), size=3, mode='constant', cval=0) > 0
        flags[edge & near] |= bit
    unreached = (reasons == 1) & (labels == 0)
    near = ndi.maximum_filter(unreached.astype('uint8'), size=3, mode='constant', cval=0) > 0
    flags[edge & near] |= 64
    flags[0, :] |= np.where(edge[0, :], 128, 0).astype('uint16')
    flags[-1, :] |= np.where(edge[-1, :], 128, 0).astype('uint16')
    flags[:, 0] |= np.where(edge[:, 0], 128, 0).astype('uint16')
    flags[:, -1] |= np.where(edge[:, -1], 128, 0).astype('uint16')
    return flags


def summarize_and_polygonize(out, seeds, labels, flags, limits, profile, pixel_area):
    count = int(seeds.max())
    original_sizes = np.bincount(seeds.ravel(), minlength=count+1)
    final_sizes = np.bincount(labels.ravel(), minlength=count+1)
    records = []
    ids = np.arange(1, count+1)
    bit_counts = {}
    for bit in FLAGS:
        bit_counts[bit] = np.asarray(ndi.sum((flags & bit) > 0, labels, ids), dtype='int64') if count else []
    for region_id in range(1, count+1):
        props = dict(region_id=region_id, seed_area_m2=float(original_sizes[region_id]*pixel_area),
                     area_m2=float(final_sizes[region_id]*pixel_area),
                     added_m2=float((final_sizes[region_id]-original_sizes[region_id])*pixel_area),
                     growth_cap_m=float(limits['limits_m'][region_id]),
                     expansion_ratio=float(final_sizes[region_id]/original_sizes[region_id]))
        for bit, name in ((1, 'valley_px'), (2, 'flat_px'), (4, 'uphill_px'), (8, 'sep_px'),
                          (16, 'missing_px'), (32, 'cap_px'), (64, 'budget_px'), (128, 'edge_px')):
            props[name] = int(bit_counts[bit][region_id-1])
        props['seed_missing_px'] = int(limits['unsupported_seed_pixels_by_region'][region_id])
        props['needs_review'] = int(any(props[name] for name in ('uphill_px', 'missing_px', 'seed_missing_px', 'cap_px', 'budget_px', 'edge_px')))
        records.append(props)
    # An 8-connected region may contain diagonally touching 4-connected parts.
    # Keep those as one MultiPolygon feature, rather than inventing separate IDs.
    parts = {}
    for geometry, raw_id in shapes(labels, mask=labels > 0, transform=profile['transform'], connectivity=4):
        parts.setdefault(int(raw_id), []).append(geometry['coordinates'])
    if set(parts) != set(range(1, count+1)):
        raise RuntimeError('Polygon identities do not match seed regions')
    fields = ['region_id', 'seed_area_m2', 'area_m2', 'added_m2', 'growth_cap_m', 'expansion_ratio',
              'valley_px', 'flat_px', 'uphill_px', 'sep_px', 'missing_px', 'seed_missing_px', 'cap_px', 'budget_px', 'edge_px', 'needs_review']
    schema = {'geometry': 'MultiPolygon', 'properties': {name: ('float' if name.endswith('_m2') or name in ('growth_cap_m', 'expansion_ratio') else 'int') for name in fields}}
    temporary = out/'hill_regions.partial.gpkg'
    if temporary.exists():
        temporary.unlink()
    with fiona.open(temporary, 'w', driver='GPKG', layer='hill_regions', schema=schema,
                    crs_wkt=profile['crs'].to_wkt()) as dst:
        for props in records:
            dst.write({'geometry': {'type': 'MultiPolygon', 'coordinates': parts[props['region_id']]}, 'properties': props})
    os.replace(temporary, out/'hill_regions.gpkg')
    temporary_csv = out/'hill_region_summary.partial.csv'
    with temporary_csv.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)
    os.replace(temporary_csv, out/'hill_region_summary.csv')
    return records


def run(args):
    for name in ('mrvbf_stop', 'valley_slope_deg', 'flat_slope_deg', 'max_growth_fraction',
                 'concavity_scale', 'min_support', 'z_factor', 'alignment_tolerance_pixels', 'max_memory_gb'):
        check_number(getattr(args, name), '--'+name.replace('_', '-'))
    for name in ('max_uphill_m', 'mrvbf_weight', 'flat_weight', 'concavity_weight'):
        check_number(getattr(args, name), '--'+name.replace('_', '-'), zero=True)
    for name in ('terrain_sigma_m', 'max_growth_m'):
        if getattr(args, name) is not None:
            check_number(getattr(args, name), '--'+name.replace('_', '-'))
    if args.gap_cells < 1:
        raise ValueError('--gap-cells must be >=1; separation cannot be disabled')
    if args.min_support > 1 or args.valley_slope_deg > 90 or args.flat_slope_deg > args.valley_slope_deg:
        raise ValueError('Require min-support <=1 and 0 < flat-slope-deg <= valley-slope-deg <=90')
    args.out_dir = args.out_dir.resolve()
    out = args.out_dir
    reserved = PREPARED + FINAL + ['checkpoint.json', 'refinement.log', '.refinement.lock']
    for name in ('candidate_mask', 'dem', 'slope', 'mrvbf'):
        if getattr(args, name).resolve() in {out/file for file in reserved}:
            raise ValueError('An input collides with an output path; use a different output directory')
    profile, dx, dy, metadata = validate_inputs(args)
    estimated = profile['width']*profile['height']*220/1024**3
    if estimated > args.max_memory_gb:
        raise ValueError(f'Estimated preparation RAM {estimated:.2f} GiB exceeds --max-memory-gb {args.max_memory_gb}; use a buffered crop or raise budget explicitly')
    out.mkdir(parents=True, exist_ok=True)
    lock = out/'.refinement.lock'
    try:
        descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError as exc:
        raise ValueError(f'Directory locked: {lock}. After a crash, confirm no process is running before removing it.') from exc
    os.write(descriptor, f'pid={os.getpid()}\n'.encode())
    os.close(descriptor)
    handler = None
    try:
        exists = [file for file in PREPARED+FINAL+['checkpoint.json'] if (out/file).exists()]
        if exists and not (args.resume or args.overwrite):
            raise ValueError('Outputs already exist; use --resume, --overwrite, or a new directory')
        handler = logging.FileHandler(out/'refinement.log', encoding='utf-8')
        handler.setFormatter(logging.Formatter('%(asctime)s %(levelname)s %(message)s'))
        LOG.addHandler(handler)
        LOG.info('Resolution %.4f x %.4f m; estimated preparation RAM %.2f GiB', dx, dy, estimated)
        LOG.info('MRVBF stop %.2f with slope <=%.2f degrees; independent flat stop %.2f degrees', args.mrvbf_stop, args.valley_slope_deg, args.flat_slope_deg)
        LOG.info('Hashing source rasters and sidecars for reproducible checkpoints')
        hashes = {}
        for name in ('candidate_mask', 'dem', 'slope', 'mrvbf'):
            path = getattr(args, name).resolve()
            hashes[str(path)] = digest(path)
            for suffix in ('.msk', '.aux.xml', '.ovr'):
                sidecar = Path(str(path)+suffix)
                if sidecar.exists():
                    hashes[str(sidecar)] = digest(sidecar)
        config = {name: str(value.resolve()) if isinstance(value, Path) else value for name, value in vars(args).items()
                  if name not in ('out_dir', 'resume', 'overwrite', 'verbose', 'max_memory_gb')}
        versions = {module.__name__: module.__version__ for module in (np, scipy, rasterio, skimage, fiona)}
        identity = dict(version=VERSION, code_sha256=digest(Path(__file__)), config=config,
                        input_hashes=hashes, input_metadata=metadata, libraries=versions)
        fingerprint = hashlib.sha256(json.dumps(identity, sort_keys=True, allow_nan=False).encode()).hexdigest()
        checkpoint = out/'checkpoint.json'
        state = dict(fingerprint=fingerprint, stages={})
        if args.resume and checkpoint.exists():
            state = json.loads(checkpoint.read_text(encoding='utf-8'))
            if state.get('fingerprint') != fingerprint:
                raise ValueError('Resume refused: source content, settings, code or library versions changed; choose a new directory or --overwrite')
        elif args.resume and exists:
            raise ValueError('Cannot safely resume existing outputs without checkpoint.json')
        write_json(checkpoint, state)

        def verified(stage, files):
            saved = state['stages'].get(stage, {})
            return all((out/file).is_file() and saved.get(file) == digest(out/file) for file in files)

        def save(stage, files):
            state['stages'][stage] = {file: digest(out/file) for file in files}
            write_json(checkpoint, state)

        if not verified('prepared', PREPARED):
            state['stages'] = {}
            write_json(checkpoint, state)
            LOG.info('Preparing terrain costs, barriers and protected seed territories')
            prepare(args, profile, dx, dy)
            save('prepared', PREPARED)
        else:
            LOG.info('Reusing verified preparation checkpoint')
        if verified('final', FINAL):
            LOG.info('All final outputs verified; nothing to recompute')
            return
        state['stages'].pop('final', None)
        write_json(checkpoint, state)
        seeds, labels, owner, limits = grow(out, dx, dy)
        reasons = read_array(out/'growth_constraints.tif')
        flags = boundary_flags(labels, reasons)
        output_valid = ~np.isin(reasons, [7, 255]) | (seeds > 0)
        records = summarize_and_polygonize(out, seeds, labels, flags, limits, profile, dx*dy)
        write_tif(out/'hill_regions.tif', np.where(output_valid, labels, -1).astype('int32'), profile, -1)
        write_tif(out/'refined_candidate_mask.tif', np.where(output_valid, labels > 0, 255).astype('uint8'), profile, 255)
        write_tif(out/'added_foothills.tif', np.where(output_valid, (labels > 0) & (seeds == 0), 255).astype('uint8'), profile, 255)
        write_tif(out/'boundary_flags.tif', np.where(output_valid, flags, 65535).astype('uint16'), profile, 65535)
        report = dict(identity=identity, resolution_m=[dx, dy], crs=profile['crs'].to_string(),
                      transform=list(profile['transform']), estimated_preparation_memory_gib=estimated,
                      preparation=limits, original_regions=int(seeds.max()), refined_regions=len(records),
                      original_seed_pixels=int((seeds > 0).sum()), refined_pixels=int((labels > 0).sum()),
                      added_pixels=int(((labels > 0) & (seeds == 0)).sum()),
                      regions_needing_review=sum(row['needs_review'] for row in records),
                      topology_checks=dict(all_seed_pixels_preserved=True, no_new_regions=True,
                                           no_region_merges=True, no_contact_including_diagonals=True),
                      growth_constraint_codes=REASONS, boundary_flag_bits=FLAGS,
                      outputs=PREPARED+FINAL,
                      interpretation='Experimental boundary refinement of continuous hill regions; no residual-hill/prospectivity class',
                      assumptions=['Original 8-connected regions, including rugged candidates, are retained',
                                   'Nearest-seed territories and size-based growth budgets are safeguards, not geological boundaries',
                                   'MRVBF and slope thresholds and weights require visual/field calibration',
                                   'A cost-budget/size-cap stop is unresolved, not a confirmed hill foot',
                                   'Missing input data blocks new growth; original seeds remain intact'])
        write_json(out/'run_report.json', report)
        save('final', FINAL)
        LOG.info('Finished: %d regions; %d added cells; %d regions flagged for review', len(records), report['added_pixels'], report['regions_needing_review'])
    except Exception as exc:
        LOG.error('Refinement failed: %s', exc)
        raise
    finally:
        if handler:
            LOG.removeHandler(handler)
            handler.close()
        lock.unlink(missing_ok=True)


def main(argv=None):
    args = parser().parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    try:
        load_dependencies()
    except ImportError as exc:
        LOG.error('Missing dependency: %s. Install numpy scipy rasterio scikit-image fiona in the active geospatial environment.', exc)
        return 2
    start = time.monotonic()
    try:
        run(args)
    except Exception as exc:
        LOG.error('%s: %s', type(exc).__name__, exc, exc_info=args.verbose)
        return 1
    LOG.info('Elapsed %.1f seconds', time.monotonic()-start)
    return 0


if __name__ == '__main__':
    sys.exit(main())
