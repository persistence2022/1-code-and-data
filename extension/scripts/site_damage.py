"""Post hoc site-selection and angular-resolution tests for revised designs."""
import os
for key in ['OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS']:
    os.environ[key] = '1'
import argparse
import hashlib
import io
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CHANNELS = ['Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz']
GRID_RECORDS = [194, 150, 156]
KNEE = 45 * .2**(1/3)


def read(path):
    return pd.read_csv(path, float_precision='round_trip')


def history(data, row):
    ident, volume, member, digest = row
    with ZipFile(data/'raw/histories'/volume) as z:
        raw = z.read(member)
    assert hashlib.sha256(raw).hexdigest() == digest, ident
    lines = raw.split(b'\n', 4)
    names = lines[2].decode('ascii').strip().replace("'", "").split('\t')
    units = lines[3].decode('ascii').strip().split('\t')
    cols = [52, 53, 54, 49, 50, 51]
    assert [names[c] for c in cols] == [
        f'Tower {nm}, Tower station height= 87.5m' for nm in CHANNELS]
    assert [units[c] for c in cols] == ['N']*3 + ['Nm']*3
    x = np.loadtxt(io.BytesIO(lines[4]), usecols=cols)
    assert x.shape[1] == 6 and np.isfinite(x).all()
    return x


def damage(s):
    """Three-point rainflow on a finite open record. Do not close the residue."""
    a = s[np.r_[True, s[1:] != s[:-1]]]
    if len(a) < 2:
        return 0.
    slopes = np.diff(a)
    turns = a[np.r_[True, (slopes[:-1]*slopes[1:] < 0), True]].tolist()
    stack, full, half = [], [], []
    for val in turns:
        stack.append(val)
        while len(stack) >= 3:
            old = abs(stack[-2] - stack[-3])
            if abs(stack[-1] - stack[-2]) < old:
                break
            if len(stack) == 3:
                half.append(old)
                stack.pop(0)
            else:
                full.append(old)
                del stack[-3:-1]
    half.extend(abs(u-v) for u, v in zip(stack, stack[1:]))
    x = np.array(full+half)/KNEE
    terms = x**3 * np.minimum(x**2, 1)
    return (terms.sum()+terms[:len(full)].sum()) / 2e7


def evaluate(arg):
    data, row, B = arg
    x = history(data, row)
    stress = B @ x.T / 1e6
    return np.array([damage(s) for s in stress]).reshape(-1, 18)


def site_test(pool, data, folder, raw):
    sites = read(folder/'sites.csv').sort_values(['Geometry', 'ID'])
    B = sites[CHANNELS].values
    groups = sites.Geometry.unique()
    assert len(groups) == 12 and len(B) == 216
    assert np.array_equal(sites.ID, np.tile(np.arange(1,19), 12))
    ref = read(data/'projection/results/rank_points.csv').pivot(
        index='id', columns='PairID', values='Truth')
    original = sites[sites.ID <= 4].rule.str.replace('original', '', regex=False).astype(int)
    assert np.array_equal(original.to_numpy(), ref.columns)
    cases, details = [], []
    sequence = [(data, row, B) for row in raw]
    for row, arr in zip(raw, pool.map(evaluate, sequence)):
        ident = row[0]
        diff = np.max(abs(arr[:, :4].ravel()/ref.loc[ident].values-1))
        assert diff < 1.e-7, (ident, diff)
        for g, v in zip(groups, arr):
            cases.append((ident, g, max(v[:4]), max(v), 1-max(v[:4])/max(v),
                          1+int(v.argmax()), diff))
            details.append((ident, g, *v))
        if ident % 50 == 0:
            print('Records', ident, flush=True)
    out = pd.DataFrame(cases, columns=[
        'id', 'Geometry', 'D4', 'Dexpanded', 'shortfall', 'winnerID', 'maxGapAll48'])
    for name in ['D4', 'Dexpanded']:
        out['top_'+name] = out.groupby('Geometry')[name].rank(
            method='first', ascending=False) <= 86
    out.to_csv(folder/'expanded.csv', index=False)
    pd.DataFrame(details, columns=['id', 'Geometry'] + [
        f'D{i:02}' for i in range(1,19)]).to_csv(folder/'site_damage.csv', index=False)
    summary = []
    for subset, frame in [('all', out), ('top4', out[out.top_D4]),
                          ('topExpanded', out[out.top_Dexpanded])]:
        for g, t in [('all', frame), *frame.groupby('Geometry')]:
            over = t.shortfall > .05
            worst = t.loc[t.shortfall.idxmax()]
            summary.append((subset, g, len(t), t.id.nunique(), t.shortfall.median(),
                            t.shortfall.max(), over.sum(), t[over].id.nunique(),
                            worst.Geometry, worst.id, (t.top_D4 & t.top_Dexpanded).sum()))
    s = pd.DataFrame(summary, columns=('subset Geometry N histories median max '
                     'over05 historiesOver05 worstDesign worstID inBothTopSets').split())
    s.to_csv(folder/'site_summary.csv', index=False)
    print(s[s.Geometry == 'all'].to_string(index=False), flush=True)
    return out


def grid_block(arg):
    data, row, coeff = arg
    x = history(data, row)
    # Successive batches limit memory. Each row is one fixed material point.
    values = []
    for begin in range(0, len(coeff), 64):
        projected = coeff[begin:begin+64] @ x.T / 1e6
        values.extend(damage(s) for s in projected)
    return np.asarray(values)


def grid_test(pool, data, folder, raw, cases, workers):
    ends = read(folder/'x3_end_coefficients.csv')
    assert len(ends) == 1728 and (ends.Geometry == 'X3_G04').all()
    sites = read(folder/'sites.csv')
    # Reconstruct every X3_G04 candidate independently from end coefficients.
    def matrix(term):
        return ends[[term+'_'+c for c in CHANNELS]].to_numpy()
    a, b, c = [matrix(k) for k in 'abc']
    for r in sites[sites.Geometry == 'X3_G04'].itertuples():
        ptr, = np.flatnonzero((ends.Element == r.element) & (ends.End == r.endID))
        val = a[ptr]+b[ptr]*np.cos(r.theta)+c[ptr]*np.sin(r.theta)
        check = np.array([getattr(r, k) for k in CHANNELS])
        assert max(abs(val-check)) < 1e-10*max(abs(check))
    angles = np.arange(32)*2*np.pi/32
    B = a[:,None,:]+b[:,None,:]*np.cos(angles)[None,:,None]+c[:,None,:]*np.sin(angles)[None,:,None]
    blocks = np.array_split(B.reshape(-1,6), max(8, workers*2))
    summary = []
    for ident in GRID_RECORDS:
        record, = [row for row in raw if row[0] == ident]
        grids = pool.map(grid_block, [(data, record, block) for block in blocks])
        all_d = np.concatenate(list(grids)).reshape(-1,32)
        assert np.all(np.isfinite(all_d)) and np.all(all_d >= 0)
        rows = cases[(cases.Geometry == 'X3_G04') & (cases.id == ident)].iloc[0]
        detail = ends[['Group','Element','End','Node','z_m']].copy()
        for j in range(32):
            detail[f'D{j:02}'] = all_d[:,j]
        detail.to_csv(folder/f'grid_damage_{ident}.csv', index=False)
        prev = 0
        for count in [8, 16, 32]:
            stride = 32//count
            y = all_d[:,::stride]
            i, j = np.unravel_index(y.argmax(), y.shape)
            win, peak = ends.iloc[i], y[i,j]
            assert peak >= prev
            summary.append((ident, count, y.size, rows.D4, rows.Dexpanded, peak,
                            1-rows.D4/peak, 1-rows.Dexpanded/peak,
                            1-prev/peak if prev else np.nan, win.Group, win.Element,
                            win.End, win.Node, win.z_m, j, 360*j/count))
            prev = peak
        print('Completed all ends of X3_G04, record', ident, flush=True)
    table = pd.DataFrame(summary, columns=(
        'id angles points D4 Dexpanded Dgrid gap4 gapExpanded refinement Group '
        'Element End Node z_m index angle_deg').split())
    table.to_csv(folder/'grid_summary.csv', index=False)
    print(table.to_string(index=False))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--data', type=Path, default=ROOT.parent)
    cli.add_argument('--folder', type=Path, default=ROOT/'rebuilt')
    cli.add_argument('--workers', type=int, default=4, choices=range(1,17))
    opt = cli.parse_args()
    data, folder = opt.data.resolve(), opt.folder.resolve()
    manifest = read(data/'raw/original_file_manifest.csv')
    raw = list(manifest[['run_id', 'volume', 'archive_member', 'sha256']].itertuples(
        index=False, name=None))
    assert [r[0] for r in raw] == list(range(1,343))
    assert damage(np.array([0.,1.,1.,0.])*KNEE) == 1.e-7
    assert damage(np.array([0.,1.])*KNEE) == .5e-7
    with ProcessPoolExecutor(max_workers=opt.workers) as pool:
        out = site_test(pool, data, folder, raw)
        grid_test(pool, data, folder, raw, out, opt.workers)


if __name__ == '__main__':
    main()

