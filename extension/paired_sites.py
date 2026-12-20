import argparse
from pathlib import Path

import numpy as np
import pandas as pd


KEYS = ["Geometry", "id"]
ORIGINAL = (1, 2, 3, 4)
RESELECTED = (9, 10, 16, 17)
ACTIONS = {"My": "FAT_MY_000", "Mz": "FAT_MZ"}
RANKINGS = {"D4": "top_D4", "D18": "top_Dexpanded", "D4_per_second": "top_rate"}
THRESHOLD = 0.05


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def check_sites(root, folder):
    sites = read(folder / "sites.csv").set_index(["Geometry", "ID"])
    positions = read(root / "projection/results/paired_positions.csv")
    baseline = read(root / "study/inputs/core/prior_screen_queries.csv")
    baseline = baseline.loc[(baseline.GammaM == 1) & (baseline.Role == "primary")]
    baseline = baseline.set_index(["Geometry", "Group", "Case"])
    revised = read(root / "study/results/geometry/all_group_peak_transfer.csv")
    revised = revised.loc[revised.Role == "primary"].set_index(
        ["Geometry", "Group", "Case"])
    assert sites.index.is_unique and baseline.index.is_unique and revised.index.is_unique
    assert len(sites) == 216 and len(positions) == 48 and positions.PairID.is_unique
    family = positions.set_index("PairID").groupby("Geometry").Topology
    assert (family.nunique() == 1).all() and len(family) == 12
    for geometry, group in positions.groupby("Geometry"):
        entries = sites.loc[geometry].sort_index()
        assert entries.index.tolist() == list(range(1, 19))
        assert len(group) == 4
        for i, j, loc in zip(ORIGINAL, RESELECTED, group.sort_values("PairID").itertuples(), strict=True):
            old, new = entries.loc[i], entries.loc[j]
            action = ACTIONS[loc.Channel]
            source = baseline.loc[("BASE_" + geometry, loc.Group, action)]
            peak = revised.loc[(geometry, loc.Group, action)]
            assert old.rule == "original" + str(loc.PairID)
            assert old.element == loc.Element == source.Element
            assert old.endID == loc.End == source.End
            assert loc.Node == source.Node
            np.testing.assert_allclose(
                [old.My, old.Mz], [loc.y1, loc.z1], atol=1e-9, rtol=1e-7)
            np.testing.assert_allclose([old.theta, source.theta_rad], loc.theta_rad, atol=1e-12, rtol=0)
            assert new.rule == loc.Group + "_" + loc.Channel
            # A tied maximum can occur at more than one element end.
            np.testing.assert_allclose(
                abs(new[loc.Channel]), peak.k_peak_Pa_per_Nm, rtol=1.01e-9, atol=0)
        for ids in (ORIGINAL, RESELECTED):
            chosen = entries.loc[list(ids)]
            assert not chosen.duplicated(["element", "endID"]).any()
    return family.first()


def select(root, folder, selection):
    family = check_sites(root, folder)
    damage = read(folder / "site_damage.csv")
    flags = read(selection / "selection_pairs.csv")
    pairs = damage.merge(flags, on=KEYS, validate="one_to_one").sort_values(KEYS)
    assert len(damage) == len(flags) == len(pairs) == 4104
    assert (pairs.Geometry.map(family) == pairs.Topology).all()
    assert pairs.groupby("Geometry").id.nunique().eq(342).all()
    assert (pairs.top_D4 == pairs.top_Truth).all()
    lengths = read(root / "study/inputs/archive/archive_manifest.csv").set_index("run_id").duration
    assert lengths.index.is_unique and len(lengths) == 342
    assert (pairs.id.map(lengths) == pairs.duration).all() and (pairs.duration > 0).all()
    values = pairs[[f"D{i:02d}" for i in range(1, 19)]]
    assert np.isfinite(values.to_numpy()).all() and (values.to_numpy() >= 0).all()
    original = values[[f"D{i:02d}" for i in ORIGINAL]].max(axis=1)
    reselected = values[[f"D{i:02d}" for i in RESELECTED]].max(axis=1)
    expanded = values.max(axis=1)
    assert (expanded > 0).all()
    np.testing.assert_allclose(original, pairs.D4, rtol=1e-12, atol=0)
    np.testing.assert_allclose(expanded, pairs.Dexpanded, rtol=1e-12, atol=0)
    np.testing.assert_allclose(original, pairs.Truth, rtol=1e-7, atol=0)
    scores = {"D4": original, "D18": expanded, "D4_per_second": original / pairs.duration}
    for name, column in RANKINGS.items():
        high = scores[name].groupby(pairs.Geometry).rank(method="first", ascending=False) <= 86
        assert (high == pairs[column]).all()
        assert high.groupby(pairs.Geometry).sum().eq(86).all()
    pairs["OriginalGap"] = 1 - original / expanded
    pairs["ReselectedGap"] = 1 - reselected / expanded
    pairs["UnionGap"] = 1 - np.maximum(original, reselected) / expanded
    np.testing.assert_allclose(pairs.OriginalGap, pairs.shortfall, rtol=0, atol=1e-13)
    return pairs


def summarize(frame, ranking, family):
    old = frame.OriginalGap > THRESHOLD
    new = frame.ReselectedGap > THRESHOLD
    both = old & new
    assert ((frame.UnionGap > THRESHOLD) == both).all()
    row = dict(Ranking=ranking, Topology=family, Pairs=len(frame), RecordIDs=frame.id.nunique(),
               OriginalAbove5=int(old.sum()), ReselectedAbove5=int(new.sum()),
               OriginalOnly=int((old & ~new).sum()), ReselectedOnly=int((~old & new).sum()),
               Both=int(both.sum()), Neither=int((~old & ~new).sum()),
               OriginalRecordIDs=frame.loc[old, "id"].nunique(),
               ReselectedRecordIDs=frame.loc[new, "id"].nunique(),
               BothRecordIDs=frame.loc[both, "id"].nunique())
    for label in ("Original", "Reselected", "Union"):
        gap = frame[label + "Gap"]
        row[label + "MedianPct"] = 100 * gap.median()
        row[label + "MaxPct"] = 100 * gap.max()
    return row


def main():
    parser = argparse.ArgumentParser(description="Compare two four-site choices on the same revised designs.")
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--sites", type=Path, required=True)
    parser.add_argument("--selection", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run Python with assertions enabled.")
    pairs = select(args.data_root, args.sites, args.selection)
    totals, designs = [], []
    for rank, mask in [*RANKINGS.items(), ("All", None)]:
        selected = pairs if mask is None else pairs.loc[pairs[mask]]
        totals.append(summarize(selected, rank, "All"))
        for family, group in selected.groupby("Topology"):
            totals.append(summarize(group, rank, family))
        if rank == "D4":
            for geometry, group in selected.groupby("Geometry"):
                designs.append({"Geometry": geometry, **summarize(group, rank, group.Topology.iloc[0])})
    args.output.mkdir(parents=True, exist_ok=True)
    for filename, rows in (("paired_sites.csv", totals), ("paired_sites_by_design.csv", designs)):
        pd.DataFrame(rows).to_csv(args.output / filename, index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
