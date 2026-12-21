import argparse
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
KEY = ['Geometry', 'element', 'endID']
ACTIONS = ['Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz']
ANGLES = np.arange(64) * (2 * np.pi / 64)


def read(path):
    return pd.read_csv(path, float_precision='round_trip')


def load_cases(data, coefficients):
    tables = data / 'extension' / 'results'
    retained = read(tables / 'seven_sites.csv')
    archive = read(tables / 'sites.csv').query('ID <= 4')
    sites = pd.concat([retained, archive.assign(selectionStage=0)], ignore_index=True)
    ends = sites.groupby(KEY, as_index=False, sort=True).selectionStage.max()
    assert len(ends) == 374 and (ends.selectionStage == 2).sum() == 354
    models = read(coefficients).rename(columns={'Element': 'element', 'End': 'endID'})
    phases = []
    for phase in (1, 2):
        model = ends.merge(models[models.phase == phase], on=KEY, validate='one_to_one')
        pd.testing.assert_frame_equal(model[KEY], ends[KEY])
        phases.append(model)
    pd.testing.assert_frame_equal(phases[0][KEY + ['Group', 'Node']],
                                  phases[1][KEY + ['Group', 'Node']])
    records = read(data / 'raw' / 'original_file_manifest.csv')
    fields = ['run_id', 'volume', 'archive_member', 'sha256']
    rows = list(records[fields].itertuples(index=False, name=None))
    assert [r[0] for r in rows] == list(range(1, 343))
    return sites, phases, rows


def harmonics(frame):
    return [frame[[f'{k}_{c}' for c in ACTIONS]].to_numpy() for k in 'abc']


def influence(sites, phases):
    vectors = []
    for phase in phases:
        frame = sites[KEY + ['theta']].merge(phase, on=KEY, validate='many_to_one')
        pd.testing.assert_frame_equal(frame[KEY], sites[KEY])
        a, b, c = harmonics(frame)
        t = frame.theta.to_numpy()[:, None]
        vectors.append(a + b * np.cos(t) + c * np.sin(t))
    static = sites[ACTIONS].to_numpy()
    np.testing.assert_allclose(vectors[1], static, rtol=1e-8, atol=1e-8)
    a, b, c = harmonics(phases[1])
    t = ANGLES[None, :, None]
    grid = a[:, None, :] + b[:, None, :] * np.cos(t) + c[:, None, :] * np.sin(t)
    return vectors, np.vstack([static, grid.reshape(-1, 6)])


def boxes(sites, vectors):
    lo, hi = np.minimum(*vectors), np.maximum(*vectors)
    mid = (hi + lo) / 2
    radius = (hi - lo) / 2 + 64 * np.finfo(float).eps * np.maximum(abs(lo), abs(hi))
    for _, q in sites.groupby('Geometry', sort=True):
        for category in (q.selectionStage == 0, q.selectionStage == 2, q.index >= 0):
            take = q.index[category]
            yield mid[take].T, radius[take].T


def initialize(data, intervals, matrix):
    global site_damage, root, bounds, coefficients
    sys.path.insert(0, str(data / 'extension' / 'scripts'))
    import site_damage
    root, bounds, coefficients = data, intervals, matrix


def sample_counts(loads):
    increments = np.diff(loads, axis=0)
    absolute = abs(increments)
    masks = []
    for mid, radius in bounds:
        projected = increments @ mid
        width = absolute @ radius
        sign = (projected > width).astype('int8') - (projected < -width).astype('int8')
        masks.append(np.r_[True, np.any(sign[:-1] * sign[1:] != 1, axis=1), True])
    shared = [np.logical_or.reduce(masks[k::3]) for k in range(3)]
    return [len(loads)] + [mask.sum() for mask in masks + shared]


def process(row):
    loads = site_damage.history(root, row)
    counts = sample_counts(loads)
    if coefficients is None:
        return counts, None
    damage = []
    for start in range(0, len(coefficients), 64):
        stress = coefficients[start:start + 64] @ loads.T / 1e6
        damage.extend(site_damage.damage(series) for series in stress)
    return counts, damage


def four_point(data, matrix, rows, workers, compiler, scratch):
    initialize(data, None, None)
    exe = scratch / 'SpatialRainflow.exe'
    destination = scratch / 'damage.bin'
    source = HERE / 'SpatialRainflow.cs'
    subprocess.run([compiler, '/nologo', '/optimize+', '/out:' + str(exe), str(source)],
                   check=True)
    engine = [str(exe)] if os.name == 'nt' else ['mono', str(exe)]
    normalized = matrix / (1e6 * site_damage.KNEE)
    with subprocess.Popen(engine + [str(destination), str(workers)], stdin=subprocess.PIPE) as p:
        p.stdin.write(struct.pack('<ii', len(matrix), len(rows)))
        p.stdin.write(normalized.astype('<f8', copy=False).tobytes())
        for row in rows:
            loads = site_damage.history(data, row)
            p.stdin.write(struct.pack('<i', len(loads)))
            p.stdin.write(loads.astype('<f8', copy=False).tobytes())
        p.stdin.close()
        if p.wait() != 0:
            raise RuntimeError('Four-point counting failed')
    return np.fromfile(destination, dtype='<f8').reshape(len(rows), len(matrix))


def run(data, coefficients, output, workers, compiler):
    sites, phases, rows = load_cases(data, coefficients)
    vectors, matrix = influence(sites, phases)
    bounds = list(boxes(sites, vectors))
    output.mkdir(exist_ok=True, parents=True)
    args = data, bounds, (None if compiler else matrix)
    with ProcessPoolExecutor(workers, initializer=initialize, initargs=args) as pool:
        counts, histories = zip(*pool.map(process, rows))
    if compiler:
        with TemporaryDirectory(dir=output) as tmp:
            damage = four_point(data, matrix, rows, workers, compiler, Path(tmp))
    else:
        damage = np.asarray(histories)
    assert damage.shape == (len(rows), len(matrix))
    assert np.isfinite(damage).all() and damage.min() >= 0
    return sites, phases[1], np.asarray(counts), damage


def cli():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data', type=Path, default=HERE.parent)
    parser.add_argument('--coefficients', type=Path, default=HERE / 'results' / 'end_coefficients.csv')
    parser.add_argument('--output', type=Path, default=HERE / 'rebuilt')
    parser.add_argument('--workers', type=int, default=4, choices=range(1, 33))
    parser.add_argument('--csc', help='Path to C# compiler for the four-point counter')
    return parser.parse_args()
