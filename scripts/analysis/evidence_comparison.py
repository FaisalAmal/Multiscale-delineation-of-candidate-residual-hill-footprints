"""Quantify evidence-subset differences with tile, scale and area stratification."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


METRICS = (
    "relief_to_ring_m", "upper_slope_deg", "upper_gentle_pct",
    "middle_minus_upper_deg", "area_ha", "compactness", "solidity", "elongation",
)
AREA_EDGES_HA = [1, 2, 4, 8, 16, 32, 64, 128, np.inf]
AREA_LABELS = ["1–<2", "2–<4", "4–<8", "8–<16", "16–<32", "32–<64", "64–<128", "128+"]


def cliffs_delta(first, second):
    """Compute P(first > second) minus P(first < second), including tied values."""
    ordered = np.sort(second)
    smaller = np.searchsorted(ordered, first, side="left")
    no_greater = np.searchsorted(ordered, first, side="right")
    return float(np.sum(smaller + no_greater - len(second)) / (len(first) * len(second)))


def summarize(frame, grouping):
    records = []
    for key, subset in frame.groupby(grouping, observed=True):
        row = dict(zip(grouping, key if isinstance(key, tuple) else (key,)))
        row.update(n=len(subset), complete_terrain=int(subset.terrain_measured.sum()))
        for metric in METRICS:
            values = subset[metric].dropna()
            row.update({f"{metric}_{name}": values.quantile(q)
                        for name, q in (("q1", .25), ("median", .5), ("q3", .75))})
        records.append(row)
    return pd.DataFrame(records)


def positive_contrasts(frame):
    cohorts = {
        "all_associated_alternatives": frame.evidence_associated,
        "all_no_intersection_alternatives": ~frame.evidence_associated,
        "evidence_selected_cases": frame.representative,
        "independent_associated_representatives": frame.independent_representative & frame.evidence_associated,
        "independent_unassociated_group_representatives": frame.independent_representative & ~frame.group_has_association,
    }
    rows = []
    for cohort, mask in cohorts.items():
        selected = frame.loc[mask]
        for tile, subset in [("all", selected), *selected.groupby("tile")]:
            values = subset.middle_minus_upper_deg.dropna()
            positive = int(values.gt(0).sum())
            rows.append(dict(cohort=cohort, tile=tile, footprints=len(subset), measured=len(values),
                             positive=positive, positive_pct=100 * positive / len(values)))
    return pd.DataFrame(rows)


def adjusted_effects(frame, bootstrap_draws, random_seed):
    rng = np.random.default_rng(random_seed)
    representatives = frame.loc[frame.independent_representative].copy()
    retained = representatives.loc[representatives.evidence_associated | ~representatives.group_has_association].copy()
    assert retained.group_id.is_unique
    rows, support = [], []
    for tile, subset in retained.groupby("tile"):
        strata = list(subset.groupby(["sigma_m", "area_band_ha"], observed=True))
        common = [(key, group) for key, group in strata if group.evidence_associated.nunique() == 2]
        eligible = pd.concat([group for _, group in common])
        for (sigma, band), group in strata:
            counts = group.evidence_associated.value_counts()
            support.append(dict(tile=tile, sigma_m=sigma, area_band_ha=band,
                                associated=int(counts.get(True, 0)), no_intersection=int(counts.get(False, 0)),
                                common_support=len(counts) == 2))
        for metric in METRICS:
            pairs = []
            for _, group in common:
                associated = group.loc[group.evidence_associated, metric].dropna().to_numpy()
                other = group.loc[~group.evidence_associated, metric].dropna().to_numpy()
                if len(associated) and len(other):
                    pairs.append((associated, other))
            weights = np.array([len(a) for a, _ in pairs], dtype=float)
            weights /= weights.sum()
            estimate = sum(w * cliffs_delta(a, b) for w, (a, b) in zip(weights, pairs))
            draws = np.zeros(bootstrap_draws)
            for weight, (associated, other) in zip(weights, pairs):
                for index in range(bootstrap_draws):
                    draws[index] += weight * cliffs_delta(
                        rng.choice(associated, len(associated), replace=True),
                        rng.choice(other, len(other), replace=True))
            low, high = np.quantile(draws, [.025, .975])
            rows.append(dict(tile=tile, metric=metric,
                             associated_all=int(subset.evidence_associated.sum()),
                             no_intersection_all=int((~subset.evidence_associated).sum()),
                             associated_common=int(eligible.evidence_associated.sum()),
                             no_intersection_common=int((~eligible.evidence_associated).sum()),
                             common_strata=len(pairs), weighted_cliffs_delta=estimate,
                             ci_low=low, ci_high=high, bootstrap_draws=bootstrap_draws,
                             random_seed=random_seed))
    return pd.DataFrame(rows), pd.DataFrame(support)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurements", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--bootstrap-draws", type=int, default=999)
    args = parser.parse_args()
    if args.bootstrap_draws < 100:
        raise ValueError("Use at least 100 bootstrap draws for descriptive interval reporting")
    args.out.mkdir(exist_ok=True, parents=True)
    frame = pd.read_csv(args.measurements, low_memory=False)
    if len(frame) != 35111 or not frame.object_id.is_unique:
        raise ValueError("Expected the completed inventory of 35,111 unique scale-specific footprints")
    frame["area_ha"] = frame.area_m2 / 10000
    frame["area_band_ha"] = pd.cut(frame.area_ha, AREA_EDGES_HA, right=False, labels=AREA_LABELS)
    if frame.area_band_ha.isna().any():
        raise ValueError("Every footprint must have an area at least 1 ha")
    frame["association"] = np.where(frame.evidence_associated, "Associated", "No recorded intersection")
    groups = frame.groupby("tile").agg(
        footprints=("object_id", "size"), groups=("group_id", "nunique"),
        eligible_representatives=("independent_representative", "sum"),
        associated_footprints=("evidence_associated", "sum"), case_representatives=("representative", "sum"))
    groups["associated_groups"] = frame.loc[frame.evidence_associated].groupby("tile").group_id.nunique()
    groups.reset_index().to_csv(args.out / "group_inventory_by_domain.csv", index=False)
    positive_contrasts(frame).to_csv(args.out / "positive_slope_contrasts.csv", index=False)
    summarize(frame, ["tile", "sigma_m", "area_band_ha", "association"]).to_csv(
        args.out / "descriptors_within_area_bands.csv", index=False)
    independent = frame.loc[frame.independent_representative &
                            (frame.evidence_associated | ~frame.group_has_association)]
    summarize(independent, ["tile", "sigma_m", "area_band_ha", "association"]).to_csv(
        args.out / "representatives_within_area_bands.csv", index=False)
    effects, support = adjusted_effects(frame, args.bootstrap_draws, 20261203)
    effects.to_csv(args.out / "area_stratified_effect_sizes.csv", index=False)
    support.to_csv(args.out / "area_stratum_support.csv", index=False)
    if not np.all(effects.ci_low.le(effects.ci_high)):
        raise RuntimeError("Invalid bootstrap interval order")
    if not np.all(effects.weighted_cliffs_delta.between(-1, 1)):
        raise RuntimeError("Effect size outside its permitted range")
    with args.measurements.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    metadata = dict(input_sha256=digest, footprints=len(frame), area_edges_ha=AREA_EDGES_HA[:-1],
                    final_area_band_open_ended=True, resampling_unit="one representative per group",
                    strata=["tile", "sigma_m", "area_band_ha"],
                    weights="associated counts on common support", bootstrap_draws=args.bootstrap_draws,
                    random_seed=20261203)
    (args.out / "comparison_provenance.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(groups.to_string(), flush=True)
    print(effects.loc[effects.metric.isin(METRICS[:4])].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
