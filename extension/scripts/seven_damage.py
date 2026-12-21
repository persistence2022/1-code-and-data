import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import site_damage as sd
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SUBSETS = ["Archived", "FirstBase", "FirstRevised", "TiesBase", "TiesRevised",
           "Peak18", "Augmented", "PeakAll", "First7", "Last7", "AddFx", "PoolFx", "Pool7", "Revised7"]


def count(args):
    root, row, coefficients = args
    loads = sd.history(root, row)
    blocks = np.array_split(coefficients, 16)
    return np.array([sd.damage(s) for b in blocks for s in (b @ loads.T / 1e6)])


def peaks(sites, values, inputs):
    ranks = sd.read(inputs / "selection_pairs.csv")
    four = sd.read(inputs / "tie_peaks.csv")
    source = four.merge(ranks[["Geometry", "id", "top_D4", "top_Dexpanded", "top_rate", "dlc"]],
                        on=["Geometry", "id"], validate="one_to_one")
    assert len(source) == 4104
    samples = []
    for name, group in sites.groupby("Geometry"):
        x = source[source.Geometry == name].sort_values("id").copy()
        assert np.array_equal(x.id, np.arange(1, 343))

        def maximum(subset):
            return values[:, subset.index].max(axis=1)

        base = group[group.selectionStage == 1]
        revised = group[group.selectionStage == 2]
        for key, z in [("TiesBase", base), ("TiesRevised", revised)]:
            assert z.rule.nunique() == 14
            local = z[z.rule.str.endswith(("_My", "_Mz"))]
            np.testing.assert_allclose(maximum(local), x[key], rtol=1e-7, atol=0)
        order = revised.sort_values(["ID", "element", "endID"])
        first = order.drop_duplicates("rule")
        last = order.drop_duplicates("rule", keep="last")
        assert len(first) == len(last) == 14
        np.testing.assert_allclose(np.maximum(maximum(first), x.Archived), x.Peak18,
                                   rtol=1e-7, atol=0)
        x["First7"] = maximum(first)
        x["Last7"] = maximum(last)
        x["Revised7"] = maximum(revised)
        fx = maximum(revised[revised.rule.str.endswith("_Fx")])
        x["AddFx"] = np.maximum(x.Augmented, fx)
        x["PoolFx"] = np.maximum(x.PeakAll, fx)
        x["Pool7"] = np.maximum(x.PeakAll, x.Revised7)
        x["Extended"] = np.maximum(x.Pool7, maximum(base))
        keys = ["ID", "selectionStage", "element", "endID"]
        for key, selected in [("First7", first), ("Last7", last),
                              ("Revised7", revised), ("Extended", group)]:
            ordered = selected.sort_values(keys)
            scores = values[:, ordered.index]
            np.testing.assert_allclose(scores.max(axis=1), x[key], rtol=1e-8, atol=0)
            winners = ordered.iloc[scores.argmax(axis=1)]
            for column in ["rule", "selectionStage", "element", "endID", "theta"]:
                x[key + "_" + column] = winners[column].to_numpy()
        if name == "X3_G04":
            tied = revised[revised.rule == "lattice_brace_Fx"]
            assert set(tied.element) == {964, 968, 1012, 1016} and tied.endID.eq(2).all()
            x["D18andFxBrace"] = np.maximum(x.Peak18, maximum(tied))
        samples.append(x)
    out = pd.concat(samples, ignore_index=True)
    assert len(out) == 4104 and out.Extended.gt(0).all()
    for name, col in [("Archived", "top_D4"), ("Peak18", "top_Dexpanded"),
                      ("Rate", "top_rate"), ("Extended", "top_Extended")]:
        mask = out.groupby("Geometry")[name].rank(ascending=False, method="first") <= 86
        if col in out:
            assert np.array_equal(mask, out[col])
        else:
            out[col] = mask
    return out


def summary(frame):
    rows = []
    for name, col in [("D4", "top_D4"), ("D18", "top_Dexpanded"), ("Rate", "top_rate"),
                      ("Extended", "top_Extended"), ("All", None)]:
        sub = frame if col is None else frame[frame[col]]
        for ref in ["PeakAll", "Pool7", "Extended"]:
            fields = SUBSETS[:9] if ref == "PeakAll" else SUBSETS
            for key in fields:
                gap = 1 - sub[key] / sub[ref]
                assert gap.min() >= -1e-8
                missing = sub[gap > .05]
                rows.append((name, ref, key, len(sub), sub.id.nunique(), (gap > .02).sum(),
                             len(missing), (gap > .10).sum(), missing.id.nunique(),
                             100 * gap.median(), 100 * gap.max()))
    return pd.DataFrame(rows, columns=("selection reference candidate pairs distinct "
                                       "above2 above5 above10 distinctAbove5 "
                                       "medianGapPct maxGapPct").split())


def grid(pool, data, inputs, records, frame, values, folder, workers):
    design = frame[(frame.Geometry == "X3_G04") & frame.top_D4].sort_values("id")
    extra = design[~design.id.isin(sd.GRID_RECORDS)]
    assert len(extra) == 83
    ids = sorted(sd.GRID_RECORDS + extra.id.iloc[[0, 20, 40, 60, 80, 82]].tolist())
    assert ids == [73, 107, 128, 148, 150, 156, 194, 259, 275]
    np.savetxt(folder / "seven_cycle_inputs.csv", values[np.array(ids) - 1],
               delimiter=",", fmt="%.17g")
    ends = sd.read(inputs / "x3_end_coefficients.csv")
    assert len(ends) == 1728 and ends.Geometry.eq("X3_G04").all()
    a, b, c = [ends[[k + "_" + h for h in sd.CHANNELS]].to_numpy() for k in "abc"]
    theta = (np.arange(32) * 2 * np.pi / 32)[None, :, None]
    vectors = (a[:, None, :] + b[:, None, :] * np.cos(theta) +
               c[:, None, :] * np.sin(theta)).reshape(-1, 6)
    blocks = np.array_split(vectors, max(8, 2 * workers))
    earlier = sd.read(inputs / "grid_summary.csv")
    reference = earlier[earlier.angles == 32].set_index("id")
    results = []
    for ident in ids:
        row = records[ident - 1]
        args = [(data, row, block) for block in blocks]
        matrix = np.concatenate(list(pool.map(sd.grid_block, args))).reshape(-1, 32)
        assert matrix.shape == (1728, 32) and np.isfinite(matrix).all()
        ptr, angle = np.unravel_index(matrix.argmax(), matrix.shape)
        x = design.loc[design.id == ident].iloc[0]
        end = ends.iloc[ptr]
        peak = matrix.max()
        if ident in sd.GRID_RECORDS:
            assert abs(peak / reference.loc[ident, "Dgrid"] - 1) < 1e-8
        y = dict(id=ident, dlc=x.dlc, sample="initial" if ident in sd.GRID_RECORDS else "additional",
                 element=end.Element, endID=end.End, angleDeg=angle * 360 / 32, Dgrid=peak)
        for key in ("Peak18", "Augmented", "PeakAll", "First7", "Last7",
                    "Revised7", "Extended", "D18andFxBrace"):
            y[key + "GapPct"] = 100 * (1 - x[key] / peak)
        results.append(y)
    return pd.DataFrame(results)


def run(data, inputs, folder, workers):
    sites = sd.read(folder / "seven_sites.csv")
    assert len(sites) == 1288 and sites.Geometry.nunique() == 12
    coefficients = sites[sd.CHANNELS].to_numpy()
    raw = sd.read(data / "raw/original_file_manifest.csv")
    columns = ["run_id", "volume", "archive_member", "sha256"]
    records = list(raw[columns].itertuples(index=False, name=None))
    assert [r[0] for r in records] == list(range(1, 343))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        args = [(data, row, coefficients) for row in records]
        values = np.stack(list(pool.map(count, args)))
        assert values.shape == (342, 1288) and np.isfinite(values).all()
        frame = peaks(sites, values, inputs)
        frame.to_csv(folder / "seven_peaks.csv", index=False)
        summary(frame).to_csv(folder / "seven_summary.csv", index=False)
        cases = grid(pool, data, inputs, records, frame, values, folder, workers)
        cases.to_csv(folder / "seven_grid.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", type=Path, default=ROOT.parent)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--folder", type=Path, default=ROOT / "rebuilt")
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 17))
    opt = parser.parse_args()
    run(opt.data, opt.inputs or opt.data / "extension/results", opt.folder, opt.workers)
