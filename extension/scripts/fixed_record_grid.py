from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import site_damage as sd
import numpy as np
import pandas as pd


MODELS = {"N_G04": 1040, "X3_G03": 1840, "N_G03": 1104}
IDS = tuple(29 + 57 * i for i in range(6))
PEAKS = ("First7", "Peak18", "Augmented", "PeakAll", "Revised7", "Extended")


def grid_matrix(ends, points):
    a, b, c = [ends[[term + "_" + h for h in sd.CHANNELS]].to_numpy()
               for term in "abc"]
    for site in points.itertuples():
        i, = np.flatnonzero((ends.Element == site.element) & (ends.End == site.endID))
        v = a[i] + b[i] * np.cos(site.theta) + c[i] * np.sin(site.theta)
        target = np.array([getattr(site, k) for k in sd.CHANNELS])
        assert np.max(np.abs(v - target)) < 1e-8 * np.max(np.abs(target))
    theta = np.arange(32)[None, :, None] * (2 * np.pi / 32)
    return (a[:, None, :] + b[:, None, :] * np.cos(theta) +
            c[:, None, :] * np.sin(theta)).reshape(-1, 6)


def run(data, folder, sites_dir, workers):
    if not 1 <= workers <= 32:
        raise ValueError("Choose between 1 and 32 worker processes.")
    coeff = sd.read(folder / "grid_models.csv")
    table = sd.read(sites_dir / "seven_peaks.csv")
    full = sd.read(sites_dir / "site_damage.csv")
    full["First7Direct"] = full[[f"D{k:02}" for k in range(5, 19)]].max(axis=1)
    table = table.merge(full[["Geometry", "id", "First7Direct"]], on=["Geometry", "id"],
                        how="left", validate="one_to_one")
    assert not table.First7Direct.isna().any()
    if "First7" in table:
        np.testing.assert_allclose(table.First7Direct, table.First7, rtol=1e-7, atol=0)
    table["First7"] = table.First7Direct
    points = sd.read(sites_dir / "seven_sites.csv")
    raw = sd.read(data / "raw/original_file_manifest.csv")
    fields = ["run_id", "volume", "archive_member", "sha256"]
    rows = list(raw[fields].itertuples(index=False, name=None))
    assert [r[0] for r in rows] == list(range(1, 343))
    assert set(coeff.Geometry) == set(MODELS)
    summaries, profiles = [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for name, n in MODELS.items():
            design_set = "diagnostic" if name == "N_G03" else "fixed"
            ends = coeff[coeff.Geometry == name].reset_index(drop=True)
            assert len(ends) == n and not ends.duplicated(["Element", "End"]).any()
            candidates = points[points.Geometry == name]
            assert not candidates.empty
            matrix = grid_matrix(ends, candidates)
            chunks = np.array_split(matrix, max(8, workers * 2))
            for ident in IDS:
                record = rows[ident - 1]
                jobs = [(data, record, block) for block in chunks]
                grid = np.concatenate(list(pool.map(sd.grid_block, jobs))).reshape(n, 32)
                assert np.isfinite(grid).all() and grid.min() >= 0
                i, k = np.unravel_index(grid.argmax(), grid.shape)
                peak = grid[i, k]
                assert peak > 0
                entry = table[(table.Geometry == name) & (table.id == ident)]
                assert len(entry) == 1
                row = dict(Geometry=name, id=ident, designSet=design_set, ends=n, points=grid.size,
                           Group=ends.Group[i], Element=ends.Element[i], End=ends.End[i],
                           z_m=ends.z_m[i], angle_deg=k * 360 / 32, Dgrid=peak)
                profile = dict(Geometry=name, id=ident, Element=ends.Element[i],
                               End=ends.End[i])
                profile.update({f"D{j:02}": v for j, v in enumerate(grid[i])})
                profiles.append(profile)
                for key in PEAKS:
                    v = entry.iloc[0][key]
                    row[key] = v
                    row[key + "GapPct"] = 100 * (1 - v / peak)
                summaries.append(row)
                print(name, ident, row["Element"], row["End"], row["angle_deg"],
                      [round(float(row[key + "GapPct"]), 4) for key in PEAKS], flush=True)
    pd.DataFrame(summaries).to_csv(folder / "fixed_record_grid.csv", index=False)
    pd.DataFrame(profiles).to_csv(folder / "fixed_record_profiles.csv", index=False)


if __name__ == "__main__":
    ext = Path(__file__).resolve().parents[1]
    cli = ArgumentParser()
    cli.add_argument("--data", type=Path, default=ext.parent)
    cli.add_argument("--folder", type=Path, default=ext / "rebuilt")
    cli.add_argument("--sites-dir", type=Path, default=ext / "results")
    cli.add_argument("--workers", type=int, default=4)
    opt = cli.parse_args()
    run(opt.data, opt.folder, opt.sites_dir, opt.workers)
