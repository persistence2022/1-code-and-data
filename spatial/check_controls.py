import argparse
from pathlib import Path
import sys

from calculate import HERE, load_cases, harmonics, read
from spatial_analysis import loads_and_weights
import numpy as np


def verify(data, folder, coefficients):
    sys.path.insert(0, str(data / 'extension' / 'scripts'))
    import site_damage
    _, phases, rows = load_cases(data, coefficients)
    ends = phases[1]
    a, b, c = harmonics(ends)
    weights = loads_and_weights(data / 'extension' / 'results', len(rows))

    def vector(row):
        match = ((ends.Geometry == row.geometry) & (ends.element == row.grid_element)
                 & (ends.endID == row.grid_end))
        i, = np.flatnonzero(match)
        t = np.deg2rad(row.grid_angle_deg)
        return a[i] + b[i] * np.cos(t) + c[i] * np.sin(t)

    record = read(folder / 'records_grid_64.csv').query('gap_pool > 0.05')
    fixed = read(folder / 'fixed_grid_64.csv').query('gap_pool > 0.05')
    assert len(record) and len(fixed)
    vectors = np.stack([vector(row) for row in fixed.itertuples()])
    values = []
    for raw in rows:
        x = site_damage.history(data, raw)
        matches = record[record.id == raw[0]]
        for row in matches.itertuples():
            value = site_damage.damage(vector(row) @ x.T / 1e6)
            np.testing.assert_allclose(value, row.union, rtol=1e-9, atol=0)
        values.append([site_damage.damage(s) for s in vectors @ x.T / 1e6])
    for row, d in zip(fixed.itertuples(), np.array(values).T):
        total = weights[row.weight] @ d
        np.testing.assert_allclose(total, row.union, rtol=1e-9, atol=0)


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--data', type=Path, default=HERE.parent)
    cli.add_argument('--folder', type=Path, default=HERE / 'results')
    cli.add_argument('--coefficients', type=Path, default=HERE / 'results' / 'end_coefficients.csv')
    opt = cli.parse_args()
    verify(opt.data, opt.folder, opt.coefficients)
