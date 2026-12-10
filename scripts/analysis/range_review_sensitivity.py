"""Check how Tile 5–6 range flags affect the two representative selections."""
import argparse
from importlib import import_module
from pathlib import Path
import sys

import pandas as pd

from inventory import eligible_selection


def selected_ids(frame, links, select_cases):
    independent = eligible_selection(frame.copy(), links).independent_representative
    cases = frame.assign(node_id=range(len(frame)))
    node_by_object = cases.set_index("object_id").node_id
    case_links = links.assign(a=links.object_a.map(node_by_object), b=links.object_b.map(node_by_object))
    select_cases(cases, case_links)
    return set(frame.loc[independent, "object_id"]), set(cases.loc[cases.representative, "object_id"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    parser.add_argument("--scale-links", type=Path, required=True, help="Tile 5–6 scale_links.csv")
    args = parser.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "methods"))
    select_cases = import_module("10_characterize_multitile").select_representatives

    frame = pd.read_csv(args.measurements, low_memory=False)
    tile = frame.loc[frame.tile.eq("tile_5-6")].copy()
    links = pd.read_csv(args.scale_links)
    if tile.empty or links.empty or not links.group_id.isin(tile.group_id).all():
        raise ValueError("Supply the Tile 5–6 measurements and matching scale links")

    archived = (set(tile.loc[tile.independent_representative, "object_id"]),
                set(tile.loc[tile.representative, "object_id"]))
    with_flags = selected_ids(tile, links, select_cases)
    if with_flags != archived:
        raise ValueError("The replay did not reproduce the archived representative IDs")
    without_flags = selected_ids(tile.assign(manual_object_class="", provisional_range_flag=False),
                                 links, select_cases)

    confirmed = tile.manual_object_class.eq("mountain_range")
    provisional = tile.provisional_range_flag
    flagged_groups = tile.loc[confirmed | provisional, "group_id"].unique()
    flagged_members = tile.loc[tile.group_id.isin(flagged_groups)]
    print(f"{confirmed.sum()} confirmed and {(provisional & ~confirmed).sum()} provisional range footprints")
    print(f"{len(flagged_groups)} flagged groups with {flagged_members.evidence_associated.sum()} evidence intersections")
    for name, baseline, variant in zip(("Evidence-independent", "Evidence-selected"), with_flags, without_flags):
        print(f"{name}: {len(baseline)} with flags, {len(variant)} without; "
              f"{len(variant - baseline)} IDs added, {len(baseline - variant)} removed")


if __name__ == "__main__":
    main()
