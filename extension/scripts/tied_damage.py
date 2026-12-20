"""Assess the sensitivity of fatigue peaks to tied static maxima."""
import argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from site_damage import CHANNELS, damage, history, read
import numpy as np
import pandas as pd


def evaluate(args):
    data, row, coeff = args
    stress = coeff @ history(data, row).T / 1e6
    return [damage(s) for s in stress]


def summary(peaks):
    rows = []
    fields = peaks.loc[:, "Archived":"PeakAll"].columns
    for order in ["Archived", "FirstBase", "Peak18", "Rate", "PeakAll", "All"]:
        subset = peaks
        if order != "All":
            ranks = peaks.groupby("Geometry")[order].rank(ascending=False, method="first")
            subset = peaks.loc[ranks <= 86]
            assert subset.groupby("Geometry").size().eq(86).all()
        for group in ["All", "N", "X3"]:
            x = subset if group == "All" else subset[subset.Geometry.str.startswith(group + "_")]
            for ref in ["Peak22", "PeakAll"]:
                miss = 1 - x[fields].div(x[ref], axis=0) > 0.05
                a, b = miss.FirstBase, miss.FirstRevised
                rows.append([order, group, ref, len(x), x.id.nunique(),
                             *miss.sum().values, (a & ~b).sum(), (~a & b).sum(),
                             100 * (1 - x.Augmented / x[ref]).max()])
    names = ["Order", "Topology", "Reference", "Pairs", "Records"]
    names.extend([name + "Above5" for name in fields])
    names.extend(["BaseOnly", "RevisedOnly", "MaxAugmentedPct"])
    return pd.DataFrame(rows, columns=names)


def same(u, v):
    return u.element == v.element and u.endID == v.endID


def run(data, folder, inputs, workers):
    tied = read(folder / "tied_sites.csv")
    sites = read(inputs / "sites.csv")
    ref = read(inputs / "site_damage.csv")
    durations = read(inputs / "selection_pairs.csv")
    raw = read(data / "raw/original_file_manifest.csv")
    records = list(raw[["run_id", "volume", "archive_member", "sha256"]].itertuples(
        index=False, name=None))
    assert [r[0] for r in records] == list(range(1, 343))
    coeff = tied[CHANNELS].to_numpy()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        values = np.array(list(pool.map(evaluate, [(data, row, coeff) for row in records])))
    assert values.shape == (342, len(tied)) and np.isfinite(values).all()
    pieces, counts = [], []
    for name, group in tied.groupby("Geometry"):
        a = sites[sites.Geometry == name].set_index("ID")
        d = ref[ref.Geometry == name].sort_values("id").reset_index(drop=True)
        dt = durations[durations.Geometry == name].sort_values("id")
        assert np.array_equal(d.id, np.arange(1, 343))
        assert np.array_equal(dt.id, d.id) and (dt.duration > 0).all()
        p = d[["id", "Geometry"]].copy()
        p["Archived"] = d.loc[:, "D01":"D04"].max(axis=1)
        starts = []
        for j, label in enumerate(["Base", "Revised"], 1):
            u = group[group.selectionStage == j].sort_values(["ID", "element", "endID"])
            first = u.drop_duplicates("ID")
            assert np.array_equal(first.ID, np.arange(1, 5))
            starts.append(first.set_index("ID"))
            p["First" + label] = values[:, first.index].max(axis=1)
            p["Ties" + label] = values[:, u.index].max(axis=1)
            for k, key in enumerate([1, 2, 3, 4] if j == 1 else [9, 10, 16, 17], 1):
                c = u[u.ID == k]
                target = a.loc[key]
                z = c[(c.element == target.element) & (c.endID == target.endID)]
                assert len(z) == 1
                np.testing.assert_allclose(values[:, z.index[0]], d[f"D{key:02}"],
                                           rtol=1e-7, atol=0)
        for k in range(1, 5):
            x, y = (v.loc[k] for v in starts)
            delta = abs(np.degrees(np.angle(np.exp(1j * (x.theta - y.theta)))))
            part = group[group.ID == k]
            counts.append([name, x.rule, (part.selectionStage == 1).sum(),
                           (part.selectionStage == 2).sum(), int(same(x, a.loc[k])),
                           int(same(x, y)), delta if same(x, y) else np.nan])
        p["ArchivedUnion"] = np.maximum(p.Archived, p.FirstRevised)
        p["FirstUnion"] = np.maximum(p.FirstBase, p.FirstRevised)
        p["TiesUnion"] = np.maximum(p.TiesBase, p.TiesRevised)
        p["Peak18"] = d.loc[:, "D01":"D18"].max(axis=1)
        p["Peak22"] = np.maximum(p.Peak18, p.FirstBase)
        p["Augmented"] = np.maximum(p.Peak18, p.TiesRevised)
        p["PeakAll"] = np.maximum(p.Peak22, p.TiesUnion)
        p["Rate"] = p.Archived / dt.duration.to_numpy()
        assert (p.Peak18 > 0).all()
        pieces.append(p)
    positions = pd.DataFrame(counts, columns=[
        "Geometry", "Rule", "BaseCount", "RevisedCount", "SameArchivedEnd",
        "SameRevisedEnd", "AngleDifferenceDeg"])
    peaks = pd.concat(pieces, ignore_index=True)
    assert len(positions) == 48 and len(peaks) == 4104
    positions.to_csv(folder / "tie_positions.csv", index=False)
    peaks.to_csv(folder / "tie_peaks.csv", index=False)
    summary(peaks).to_csv(folder / "tie_summary.csv", index=False)
    grids = read(inputs / "grid_summary.csv")
    grid = grids.loc[grids.angles == 32, ["id", "Dgrid"]].merge(
        peaks[peaks.Geometry == "X3_G04"][["id", "Peak18", "Augmented", "PeakAll"]],
        on="id", validate="one_to_one")
    assert set(grid.id) == {194, 150, 156}
    for key in ["Peak18", "Augmented", "PeakAll"]:
        grid[key + "GapPct"] = 100 * (1 - grid[key] / grid.Dgrid)
    grid.to_csv(folder / "tie_grid.csv", index=False)
    print(grid.to_string(index=False))


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=root.parent)
    parser.add_argument("--inputs", type=Path, default=root / "results")
    parser.add_argument("--folder", type=Path, default=root / "rebuilt")
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 17))
    options = parser.parse_args()
    run(options.data, options.folder, options.inputs, options.workers)
