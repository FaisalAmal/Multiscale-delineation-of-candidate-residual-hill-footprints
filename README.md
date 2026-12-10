# Residual hill footprint study

Data and code for *Multiscale delineation of candidate residual-hill footprints from elevation data in western Kalimantan, Indonesia*, December 2026 revision. The study mapped 35,111 scale-specific candidate footprints in 13,033 groups across five DEMNAS domains. Of these groups, 8,317 have an eligible representative.

| Location | Contents |
| --- | --- |
| [manuscript/](manuscript/) | [Current manuscript](manuscript/Residual_Hills_arXiv.md) and its four figures |
| [data/derived/](data/derived/) | Footprint geometry and per-footprint terrain measurements |
| [data/tables/](data/tables/) | Published aggregate tables, including the December size-stratified comparisons |
| [data/provenance/](data/provenance/) | Study parameters and comparison input hash, seed, and analysis settings |
| [scripts/](scripts/) | Delineation, characterization, and analysis |
| [docs/reproduction.md](docs/reproduction.md) | Data guide, verification, and reproduction commands |

## Get the data

After cloning, run `git lfs pull` from the repository root to download `data/derived/footprints.gpkg`. The GeoPackage is about 122 MiB and is tracked with Git LFS. [GitHub’s Git LFS documentation](https://docs.github.com/en/repositories/working-with-files/managing-large-files/configuring-git-large-file-storage)

Open the five GeoPackage layers in QGIS and join `footprint_measurements.csv.gz` on `object_id`. The geometries use WGS 84 for viewing. The published physical measurements were calculated on the projected study grids. Use [data/SHA256SUMS.txt](data/SHA256SUMS.txt) to check file integrity.

The public data include DEM-derived geometry, terrain measurements, and aggregate evidence comparisons. Exact reproduction of the spatial overlays requires the study’s restricted collar coordinates, resource and mine outlines, and footprint-level evidence joins. See the [reproduction guide](docs/reproduction.md) for the input requirements.

## License

This repository is released under the [MIT License](LICENSE).
