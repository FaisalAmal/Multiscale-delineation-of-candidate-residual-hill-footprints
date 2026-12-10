#!/usr/bin/env python3
"""Draw a manuscript map of the supplied DEM domains and selected footprints."""

import argparse
import json
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator
import numpy as np
import rasterio
from rasterio.enums import Resampling
from shapely.geometry import box


INK = "#253342"
TEAL = "#067D84"
ORANGE = "#B45028"
GRAY = "#777F88"


def name(tile):
    return tile.replace("tile_", "Tile ").replace("5-6", "5–6")


def draw_tile(ax, raster, cases, ranges, label):
    with rasterio.open(raster) as src:
        ratio = max(src.height, src.width) / 640
        rows, cols = max(3, round(src.height / ratio)), max(3, round(src.width / ratio))
        elevation = src.read(1, out_shape=(rows, cols), resampling=Resampling.average,
                             masked=True).astype("float32").filled(np.nan)
        west, south, east, north = src.bounds
        crs = src.crs
    dy, dx = np.gradient(elevation, (north - south) / rows, (east - west) / cols)
    shade = (.5 * (dx + dy) + np.sqrt(.5)) / np.sqrt(1 + dx**2 + dy**2)
    ax.imshow(shade, extent=(west, east, south, north), cmap="gray", vmin=-.15, vmax=1,
              alpha=.52, interpolation="bilinear")
    cases.to_crs(crs).plot(ax=ax, color=TEAL, linewidth=0, aspect=None)
    if len(ranges):
        ranges.to_crs(crs).boundary.plot(ax=ax, color=ORANGE, linewidth=.7, aspect=None)
    width, height = east - west, north - south
    km = 1 if min(width, height) < 10_000 else 10
    x, y = west + .06 * width, south + .06 * height
    ax.plot([x, x + km * 1000], [y, y], color=INK, linewidth=2, solid_capstyle="butt")
    ax.text(x, y + .025 * height, f"{km} km", fontsize=8, color=INK,
            bbox={"facecolor": "white", "alpha": .76, "edgecolor": "none", "pad": 1})
    ax.set(xlim=(west, east), ylim=(south, north), aspect="equal", xticks=[], yticks=[])
    ax.set_title(f"{label}  {len(cases)} representatives", loc="left", fontweight="bold", fontsize=10)
    for spine in ax.spines.values():
        spine.set_color("#b5c0c9")


def plot(run, out):
    report = json.loads((run / "delineations/delineation_report.json").read_text(encoding="utf-8"))
    package = run / "inventory/multitile_footprints.gpkg"
    cases = gpd.read_file(package, layer="representative_candidates")
    ranges = gpd.read_file(package, layer="reviewed_ranges")
    fig = plt.figure(figsize=(13.5, 7.15), layout="constrained")
    gs = fig.add_gridspec(2, 4, width_ratios=[1.35, 1, 1, 1])
    loc = fig.add_subplot(gs[:, 0])
    loc.set_title("(a) DEM domains in western Kalimantan", loc="left", fontweight="bold", fontsize=10)
    axes = [fig.add_subplot(gs[j // 3, 1 + j % 3]) for j in range(6)]
    extents = []
    index = 0
    labels = {"tile_2":(8,-9), "tile_4":(8,7), "tile_7":(-8,-9)}
    for info in report["tiles"]:
        tile = info["tile"]
        with rasterio.open(info["source_dem"]) as src:
            extent = gpd.GeoSeries([box(*src.bounds)], crs=src.crs).to_crs(4326).iloc[0]
        extents.append(extent.bounds)
        boundary = gpd.GeoSeries([extent], crs=4326).boundary
        included = info["status"] == "complete"
        boundary.plot(ax=loc, color=TEAL if included else GRAY, linewidth=1.4,
                      linestyle="-" if included else "--", aspect=None)
        centre = extent.centroid
        dx, dy = labels.get(tile,(0,0))
        loc.annotate(name(tile), (centre.x, centre.y), xytext=(dx,dy), textcoords="offset points",
                     ha="right" if dx<0 else "left" if dx>0 else "center", va="center", fontsize=8,
                     color=INK)
        if included:
            subset = cases.loc[cases.tile.eq(tile)]
            draw_tile(axes[index], info["source_dem"], subset, ranges.loc[ranges.tile.eq(tile)],
                      f"({chr(98+index)}) {name(tile)} ·")
            index += 1
    extents = np.asarray(extents)
    loc.set(xlim=(extents[:,0].min()-.14, extents[:,2].max()+.17),
            ylim=(extents[:,1].min()-.13, extents[:,3].max()+.13),
            xlabel="Longitude (°)", ylabel="Latitude (°)", aspect="equal")
    loc.axhline(0, color="#B2BDC5", linewidth=.8, linestyle=":")
    loc.xaxis.set_major_locator(MultipleLocator(.5))
    loc.yaxis.set_major_locator(MultipleLocator(.5))
    loc.grid(color="#DCE3E8", linewidth=.6)
    loc.set_axisbelow(True)
    loc.annotate("N", xy=(.94,.96), xytext=(.94,.88), xycoords="axes fraction", ha="center",
                 arrowprops={"arrowstyle":"-|>","color":INK}, color=INK)
    legend = axes[-1]
    legend.axis("off")
    legend.legend(handles=[Line2D([0],[0], color=TEAL, label="Analysed DEM domain"),
                           Line2D([0],[0], color=GRAY, ls="--", label="Limited DEM support"),
                           Patch(facecolor=TEAL, label="Representative footprint"),
                           Patch(facecolor="none", edgecolor=ORANGE, label="Manually reviewed range")],
                  loc="center left", frameon=False, fontsize=9)
    fig.savefig(out, dpi=330, facecolor="white", bbox_inches="tight", pad_inches=.12)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot(args.run, args.out)
