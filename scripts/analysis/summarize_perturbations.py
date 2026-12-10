"""Summarize simulated elevation noise and grid harmonization checks."""
import argparse
from pathlib import Path
from shutil import copyfile

import pandas as pd


RELIEF = 'relief_to_ring_m'
SLOPE = 'upper_slope_deg'
CONTRAST = 'middle_minus_upper_deg'


def noise_report(work, release):
    noise = pd.read_csv(work / 'noise.csv')
    rows = []
    for (tile, amplitude), block in noise.groupby(['tile', 'sigma_z_m']):
        row = dict(tile=tile, sigma_z_m=amplitude, baseline_n=block.baseline_id.nunique(),
                   draws_n=block.replicate.nunique(), observations=len(block),
                   recovery_pct=100 * block.iou.ge(.5).mean(), median_best_iou=block.iou.median())
        for kind in ('fixed', 'matched'):
            complete = block[[f'{kind}_{m}' for m in (RELIEF, SLOPE, CONTRAST)]].notna().all(axis=1)
            row[f'{kind}_measured'] = int(complete.sum())
            for metric in (RELIEF, SLOPE, CONTRAST):
                difference = (block.loc[complete, f'{kind}_{metric}'] - block.loc[complete, f'base_{metric}']).abs()
                row[f'{kind}_{metric}_median_abs'] = difference.median()
                row[f'{kind}_{metric}_p95_abs'] = difference.quantile(.95)
            before = block.loc[complete, f'base_{CONTRAST}'].gt(0)
            after = block.loc[complete, f'{kind}_{CONTRAST}'].gt(0)
            row[f'{kind}_sign_switch_pct'] = 100 * (before != after).mean()
        rows.append(row)
    summary = pd.DataFrame(rows)
    summary.to_csv(release / 'noise_summary.csv', index=False)
    return summary


def grid_report(work, release, inv):
    counts = pd.read_csv(work / 'grid_counts.csv')
    archived = pd.read_csv(inv / 'scale_summary.csv')
    combined = counts.query("grid == '8m'").merge(archived[['tile', 'sigma_m', 'raw_footprints', 'raw_mapped_km2']],
                                                  on=['tile', 'sigma_m'], validate='one_to_one')
    native56 = counts.query("grid == 'native'").set_index('sigma_m')
    merged = combined.tile.eq('tile_5-6')
    combined.loc[merged, 'raw_footprints'] = combined.loc[merged, 'sigma_m'].map(native56.footprints)
    combined.loc[merged, 'raw_mapped_km2'] = combined.loc[merged, 'sigma_m'].map(native56.mapped_km2)
    combined['footprint_pct_change'] = 100 * (combined.footprints / combined.raw_footprints - 1)
    combined['mapped_area_pct_change'] = 100 * (combined.mapped_km2 / combined.raw_mapped_km2 - 1)
    combined.to_csv(release / 'grid_count_comparison.csv', index=False)
    metrics = pd.read_csv(work / 'grid_metrics.csv')
    fields = [f'{g}_{m}' for g in ('orig', 'common') for m in (RELIEF, SLOPE, CONTRAST)]
    rows = []
    for tile, block in metrics.groupby('tile'):
        complete = block.dropna(subset=fields)
        tile_counts = combined.loc[combined.tile.eq(tile)]
        row = dict(tile=tile, n=len(block), paired=len(complete),
                   max_count_change_pct=tile_counts.footprint_pct_change.abs().max(),
                   max_area_change_pct=tile_counts.mapped_area_pct_change.abs().max())
        for metric in (RELIEF, SLOPE, CONTRAST):
            before = complete[f'orig_{metric}']
            after = complete[f'common_{metric}']
            row[f'orig_median_{metric}'] = before.median()
            row[f'common_median_{metric}'] = after.median()
            row[f'p95_abs_{metric}'] = (before - after).abs().quantile(.95)
        rows.append(row)
    summary = pd.DataFrame(rows)
    summary.to_csv(release / 'grid_measurement_summary.csv', index=False)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "inventory", "out"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    noise_report(args.work, args.out)
    grid_report(args.work, args.out, args.inventory)
    grid_counts = args.work / "grid_counts.csv"
    if grid_counts.resolve() != (args.out / grid_counts.name).resolve():
        copyfile(grid_counts, args.out / grid_counts.name)


if __name__ == "__main__":
    main()
