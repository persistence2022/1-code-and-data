import numpy as np
import pandas as pd

from calculate import ANGLES, cli, read, run


def retention(data, sites, counts, out):
    names = sorted(sites.Geometry.unique())
    totals = counts[:, 0]
    selected = counts[:, 1:].reshape(len(totals), -1, 3)
    reference = read(data / 'projection' / 'results' / 'sample_groups.csv')
    check = reference.pivot(index='id', columns='Geometry', values='Kept')
    np.testing.assert_array_equal(selected[:, :-1, 0], check[names].to_numpy())
    per_record = []
    for j, design in enumerate(names + ['Shared']):
        per_record.append(pd.DataFrame(dict(
            design=design, id=np.arange(1, len(totals) + 1), samples=totals,
            four=selected[:, j, 0], revised_ties=selected[:, j, 1],
            pooled_ties=selected[:, j, 2])))
    by_record = pd.concat(per_record, ignore_index=True)
    by_record.to_csv(out / 'archive_counts.csv', index=False)
    q = by_record.drop(columns='id').groupby('design').sum()
    q.loc['Pooled'] = q.loc[names].sum()
    for key in ('four', 'revised_ties', 'pooled_ties'):
        q[key + '_ratio'] = q[key] / q.samples
    q.to_csv(out / 'site_archive.csv')


def loads_and_weights(tables, size):
    pairs = read(tables / 'selection_pairs.csv')
    columns = ['id', 'duration', 'stratum_id']
    records = pairs[columns].drop_duplicates().sort_values('id')
    np.testing.assert_array_equal(records.id, np.arange(1, size + 1))
    exposure = read(tables / 'exposure_weights.csv').set_index('stratum_id')
    w = exposure.loc[records.stratum_id, 'multiplier'].to_numpy()
    weights = dict(Equal=np.ones(size), Rate=1 / records.duration.to_numpy(), Transfer=w)
    assert all(np.isfinite(x).all() and x.min() >= 0 for x in weights.values())
    return weights


def profile(case, pts, grid, pool):
    j = grid.argmax() // len(ANGLES)
    end = pts.iloc[j]
    assert grid.max() >= pool
    return pd.DataFrame(dict(Geometry=end.Geometry, case=case, element=end.element,
                             endID=end.endID, x_m=end.x_m, y_m=end.y_m, z_m=end.z_m,
                             angle_deg=np.arange(len(ANGLES)) * 360 / len(ANGLES),
                             damage=grid[j], pool=pool, maximum=grid.max()))


def peaks(static, grid, revised, end_mask):
    pool = static.max(axis=-1)
    rv = static[..., revised].max(axis=-1)
    union = np.maximum(pool, grid.max(axis=(-2, -1)))
    rev_grid = np.maximum(rv, grid[..., end_mask, :].max(axis=(-2, -1)))
    return dict(pool=pool, union=union, gap_pool=1 - pool / union,
                gap_revised=1 - rv / union, gap_rev_grid=1 - rev_grid / union,
                gap_revised_static=1 - rv / pool)


def record_results(g, static, grid, rv, end_mask, pts, reference):
    n, _, angles = grid.shape
    fields = peaks(static, grid, rv, end_mask)
    q = reference[reference.Geometry == g].sort_values('id')
    np.testing.assert_array_equal(q.id, np.arange(1, n + 1))
    np.testing.assert_allclose(fields['pool'], q.Extended, rtol=1e-8, atol=0)
    np.testing.assert_allclose(static[:, rv].max(axis=1), q.Revised7, rtol=1e-8, atol=0)
    index = grid.reshape(n, -1).argmax(axis=1)
    pos = pts.iloc[index // angles]
    return pd.DataFrame(dict(
        geometry=g, id=q.id.to_numpy(), **fields, grid_element=pos.element.to_numpy(),
        grid_end=pos.endID.to_numpy(), grid_angle_deg=(index % angles) * 360 / angles,
        top_pool=q.top_Extended.to_numpy(), top_D4=q.top_D4.to_numpy(), dlc=q.dlc.to_numpy()))


def accumulated(g, sites, pts, static, grid, rv, end_mask, weights, profiles):
    n, m, angles = grid.shape
    order = sites[rv].sort_values(['ID', 'element', 'endID'])
    first = order.drop_duplicates('rule', keep='first').index
    last = order.drop_duplicates('rule', keep='last').index
    for label, w in weights.items():
        fixed = w @ static
        angular = (w @ grid.reshape(n, -1)).reshape(m, angles)
        fields = peaks(fixed, angular, rv, end_mask)
        k = angular.argmax()
        end = pts.iloc[k // angles]
        pool = fields['pool']
        if g == 'X3_G02' and angles == 64:
            profiles.append(profile(label, pts, angular, pool))
        yield dict(geometry=g, weight=label, n_ends=m, **fields,
                   grid_element=end.element, grid_end=end.endID,
                   grid_angle_deg=(k % angles) * 360 / angles,
                   grid_winner=angular.max() >= pool, grid_x_m=end.x_m,
                   grid_y_m=end.y_m, grid_z_m=end.z_m,
                   gap_first_static=1 - fixed[first].max() / pool,
                   gap_last_static=1 - fixed[last].max() / pool,
                   upper_excess=(w @ static.max(axis=1)) / pool - 1)


def summarize(data, sites, ends, counts, damage, output):
    retention(data, sites, counts, output)
    tables = data / 'extension' / 'results'
    reference = read(tables / 'seven_peaks.csv')
    n = len(damage)
    weights = loads_and_weights(tables, n)
    angular = damage[:, len(sites):].reshape(n, len(ends), 64)
    profiles = []
    for number in (32, 64):
        records, fixed = [], []
        for name, group in sites.groupby('Geometry'):
            pts = ends[ends.Geometry == name]
            static = damage[:, group.index]
            grid = angular[:, pts.index, ::64 // number]
            rv = (group.selectionStage == 2).to_numpy()
            end_mask = (pts.selectionStage == 2).to_numpy()
            records.append(record_results(name, static, grid, rv, end_mask, pts, reference))
            fixed.extend(accumulated(name, group.reset_index(drop=True), pts, static, grid,
                                     rv, end_mask, weights, profiles))
            if name == 'X3_G02' and number == 64:
                profiles.insert(0, profile('Record195', pts, grid[194], static[194].max()))
        r = pd.concat(records, ignore_index=True)
        f = pd.DataFrame(fixed)
        r.to_csv(output / f'records_grid_{number}.csv', index=False)
        f.to_csv(output / f'fixed_grid_{number}.csv', index=False)
    pd.concat(profiles, ignore_index=True).to_csv(output / 'profiles.csv', index=False)


if __name__ == '__main__':
    args = cli()
    results = run(args.data, args.coefficients, args.output, args.workers, args.csc)
    summarize(args.data, *results, args.output)
