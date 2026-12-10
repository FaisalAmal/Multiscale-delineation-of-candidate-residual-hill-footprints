# Reproduction guide

Run the commands below from the repository root. The study used Python 3.11.10, SAGA GIS 9.13.0, and the versions in [requirements.txt](../requirements.txt). Install the Python dependencies with `python -m pip install -r requirements.txt` in a Python 3.11 environment. The baseline used aligned Zevenbergen–Thorne slope rasters in degrees. The noise and grid checks recompute slope from complete cardinal-neighbour pairs. [Study parameters](../data/provenance/study_parameters.json)

## Published data

- [Footprint geometry and measurements](../data/derived/) join one-to-one on `object_id`. `scales_in_group` counts scales reached through direct and transitive graph links. `mean_link_iou` averages direct incident links and is blank for footprints with no link. `independent_representative` marks the evidence-independent selection, which carries forward the archived range exclusion flags.
- `descriptors_by_*.csv` and `representatives_by_tile.csv` report medians, quartiles, and 10th and 90th percentiles. `n` counts footprints and `measured` counts those with complete terrain support. Ring relief can be measured for a footprint with inadequate slope-zone coverage.
- `collar_and_area_coverage.csv` uses valid DEM terrain for mapped area fractions and distinct collars within valid terrain for collar fractions. The `union` rows deduplicate mapped cells and collar coordinates across scales. `collar_intersection_by_size.csv` stratifies counts by area, domain, and scale. `evidence_threshold_sensitivity.csv` reports associated footprints, groups with an associated member, and archived case representatives that retain direct association under each rule.
- `cross_scale_stability.csv` describes the overlap graph. `representative_effect_sizes.csv` gives the unadjusted one-per-group comparisons. `sensitivity.csv`, `noise_summary.csv`, and `grid_*.csv` report the numerical behaviour checks.
- The December comparison adds `group_inventory_by_domain.csv`, `positive_slope_contrasts.csv`, `descriptors_within_area_bands.csv`, `representatives_within_area_bands.csv`, `area_stratified_effect_sizes.csv`, and `area_stratum_support.csv`. Area bands start at 1 ha and double up to an open ≥128 ha band. The stratified Cliff’s delta weights each shared domain/scale/area stratum by the number of associated representatives and uses 999 bootstrap draws. [Comparison provenance](../data/provenance/comparison_provenance.json)

On Linux, run `sha256sum -c data/SHA256SUMS.txt`. In PowerShell, run the equivalent check below.

```powershell
Get-Content data/SHA256SUMS.txt | ForEach-Object {
    $expected, $path = $_ -split '  ', 2
    $actual = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
    if ($actual -ne $expected) { throw "Checksum mismatch for $path" }
}
```

## Reproduce from the study project

The baseline scripts are [09_delineate_multitile.py](../scripts/methods/09_delineate_multitile.py) and [10_characterize_multitile.py](../scripts/methods/10_characterize_multitile.py). A baseline rebuild requires the prepared DEMs, aligned slope rasters, archived 8 m seed layers for merged Tile 5–6, the archived 500 m range review, and restricted evidence snapshots. The inventory uses the completed range review. Its measurements do not depend on refitting the exploratory context screen.

The example uses the completed baseline inventory from November 12, 2026. Set `$study` to the study project root. If the study has been moved, update the input locations in its delineation report before rerunning. The output paths below keep all generated files under `reanalysis/`. The work directory contains restricted per-footprint results.

```powershell
$study = '<study project root>'
$run = Join-Path $study '04_analysis/geomorphology/multitile_20261112'
$work = 'reanalysis/work'
$derived = 'reanalysis/derived'
$tables = 'reanalysis/tables'
$figures = 'reanalysis/figures'
New-Item -ItemType Directory -Force $work,$derived,$tables,$figures | Out-Null

python scripts/analysis/inventory.py --root $study --run $run --out $work --release $derived
python scripts/analysis/sensitivity.py --report "$run/delineations/delineation_report.json" --out "$tables/sensitivity.csv"
python scripts/analysis/perturbation.py noise --root $study --run $run --out $work
python scripts/analysis/perturbation.py grid --root $study --run $run --out $work
python scripts/analysis/summarize_perturbations.py --work $work --inventory "$run/inventory" --out $tables
python scripts/analysis/summarize.py --root $study --run $run --work $work --release $tables --figures $figures
python scripts/methods/13_plot_multitile_study_area.py --run $run --out "$figures/study_area.png"
```

To rerun the December comparison using the original input, set `$measurements` to the archived private table as below. To use a newly generated inventory, set it to `$work/all_footprint_metrics_private.csv.gz`. The public CSV has shape and terrain measurements suitable for independent checks. The comparison script requires the restricted association fields in the private CSV.

```powershell
$measurements = Join-Path $study '05_outputs/manuscript/arXiv/analysis_private/all_footprint_metrics_private.csv.gz'
python scripts/analysis/evidence_comparison.py --measurements $measurements --out reanalysis/comparison
```

The Tile 5–6 range-flag check reruns both representative selectors using the same measurements and graph. Both selections return the same footprint IDs with or without the confirmed and provisional flags, so the Table 5 comparison uses identical samples.

```powershell
python scripts/analysis/range_review_sensitivity.py --measurements $measurements --scale-links "$run/inventory/tile_5-6/scale_links.csv"
```

## Render the current manuscript

The Markdown manuscript and figures are under [manuscript/](../manuscript/). For the PDF, run `tectonic main.tex` from the extracted arXiv source archive, which contains the TeX file and figures.
