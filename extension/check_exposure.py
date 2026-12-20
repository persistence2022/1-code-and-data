import argparse
import math
import sys
from contextlib import ExitStack
from pathlib import Path
from zipfile import ZipFile

import numpy as np


def count(root, support):
    manifest = support.read_csv(root / "raw/load_analysis_manifest.csv")
    records = support.read_csv(root / "study/inputs/archive/archive_manifest.csv")
    groups = np.array([int(row["stratum_id"]) for row in records])
    assert len(records) == len(manifest) == 342
    assert np.array_equal(np.unique(groups), np.arange(1, 63))
    source = support.read_csv(root / "study/inputs/core/markov_normalized_long.csv")
    rows = [r for r in source if float(r["Cycles"]) > 0]
    index = {(r["Channel"], int(r["MeanBin"]), int(r["RangeBin"])): i
             for i, r in enumerate(rows)}
    assert len(index) == len(rows) == 4007
    grids = {}
    for ch in support.CHANNELS:
        subset = [r for r in source if r["Channel"] == ch]
        grids[ch] = support.grid(subset, "Mean"), support.grid(subset, "Range")
    counts = np.zeros((len(rows), len(records)))
    with ExitStack() as stack:
        archives = {}
        for k, (r, entry) in enumerate(zip(records, manifest)):
            assert int(r["run_id"]) == k + 1
            assert all(r[key] == entry[key] for key in ("path", "file", "sha256", "data_rows"))
            archive, member = entry["path"].rsplit("/", 1)
            if archive not in archives:
                archives[archive] = stack.enter_context(ZipFile(root / "raw" / archive))
            with archives[archive].open(member) as stream:
                samples = support.read_channels(stream, int(entry["data_rows"]))
            for ch in support.CHANNELS:
                (m0, dm, _, _), (r0, dr, _, _) = grids[ch]
                for span, mean, n in support.cycles(samples["80.5", ch], "closed"):
                    if span > 0:
                        i = math.floor((mean - m0) / dm) + 1
                        j = math.floor((span - r0) / dr) + 1
                        counts[index[ch, i, j], k] += n
    assert np.all(counts.sum(axis=1) > 0)
    return records, groups, rows, counts


def main():
    cli = argparse.ArgumentParser(description="Fit common stratum multipliers to both moment matrices.")
    cli.add_argument("--data-root", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    root = args.data_root.resolve()
    sys.path.insert(0, str(root / "extension"))
    import check_moment_support as support

    records, groups, rows, counts = count(root, support)
    X = np.column_stack([counts[:, groups == k].sum(axis=1) for k in range(1, 63)])
    y = np.array([float(r["Cycles"]) for r in rows])
    w, _, rank, _ = np.linalg.lstsq(X / y[:, None], np.ones(len(y)), rcond=None)
    fit = X @ w
    err = fit / y - 1
    assert X.shape == (4007, 62) and np.isfinite(w).all()
    weights = []
    for k, value in enumerate(w, 1):
        members = [records[i] for i in np.flatnonzero(groups == k)]
        labels = {(r["dlc"], r["wind"], r["yaw"]) for r in members}
        assert len(labels) == 1
        dlc, wind, yaw = labels.pop()
        weights.append(dict(stratum_id=k, dlc=dlc, wind=wind, yaw=yaw,
                            records=len(members), multiplier=value))
    cells = []
    for i, r in enumerate(rows):
        item = {key: r[key] for key in ("Channel", "MeanBin", "RangeBin", "ExcelCell", "Mean_Nm", "Range_Nm")}
        item.update(supplied=y[i], fitted=fit[i], relative_error=err[i])
        item.update({f"count_{k:02d}": v for k, v in enumerate(X[i], 1)})
        cells.append(item)

    core = root / "study/results/core"
    queries = support.read_csv(core / "queries.csv")
    reference = {r["QueryID"]: float(r["ReferenceDamage"])
                 for r in support.read_csv(core / "evaluations.csv") if r["Method"] == "Raw"}
    assert len(queries) == len(reference) == 144
    damage = []
    summary = []
    for ch in support.CHANNELS:
        mask = np.array([r["Channel"] == ch for r in rows])
        ranges = np.array([float(r["Range_Nm"]) for r in rows])[mask]
        q = [r for r in queries if r["Channel"] == ch]
        a = np.array([float(r["EffectiveA"]) for r in q])
        z = np.outer(a, ranges) / (45.0 * 0.2 ** (1 / 3))
        dose = np.minimum(z ** 3, z ** 5) / 1e7
        supplied, fitted = dose @ y[mask], dose @ fit[mask]
        np.testing.assert_allclose(supplied, [reference[r["QueryID"]] for r in q], rtol=1e-12, atol=0)
        change = fitted / supplied - 1
        for r, d0, d1, e in zip(q, supplied, fitted, change):
            damage.append(dict(QueryID=r["QueryID"], Channel=ch, EffectiveA=r["EffectiveA"],
                               supplied_damage=d0, fitted_damage=d1, relative_change=e))
        power = (ranges / 1000) ** 4 / 1e7
        e0, e1 = (power @ y[mask]) ** 0.25, (power @ fit[mask]) ** 0.25
        summary.append(dict(Channel=ch, occupied=int(mask.sum()), queries=len(q),
                            joint_rank=rank, positive_multipliers=int((w > 0).sum()),
                            median_abs_error=np.median(abs(err[mask])), max_abs_error=max(abs(err[mask])),
                            above_005=int((abs(err[mask]) > 0.005).sum()),
                            supplied_DEL4_kNm=e0, fitted_DEL4_kNm=e1, DEL4_relative_change=e1/e0-1,
                            max_abs_damage_change=max(abs(change))))
    assert len(damage) == 144
    args.output.mkdir(exist_ok=True, parents=True)
    for name, table in (("weights", weights), ("cells", cells), ("damage", damage), ("summary", summary)):
        support.write_csv(args.output / f"exposure_{name}.csv", table)
    print("Shape, rank, positive multipliers:", X.shape, rank, int((w > 0).sum()))
    print("Pooled median absolute relative residual:", np.median(abs(err)))
    for i in np.flatnonzero(abs(err) > 0.005):
        print(rows[i]["Channel"], rows[i]["ExcelCell"], y[i], fit[i], err[i])
    for r in summary:
        print(r["Channel"], r["DEL4_relative_change"], r["max_abs_damage_change"])


if __name__ == "__main__":
    main()
