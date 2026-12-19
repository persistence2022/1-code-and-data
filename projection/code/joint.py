"""Check both reductions in series for a new six-action stress projection.

The two end models fix the sample mask in advance. After fitting the midpoint
model, apply the actual coefficient vector to only the retained load rows.
Check the final count and damage against direct use of the full histories.
"""
from monotone import certify, sixsample, run_manifest, read, write, OUT, np, pd
from response import rainfall, KNEE, thin, curve
import sys

def project(x, b):
    # A fixed summation order makes the reference and the selected rows comparable.
    return np.einsum('ij,j->i', x, b, optimize=False) * 1.e-6

def full_damage(r, n, gamma):
    stress = gamma[:, None] * r[None, :] / KNEE
    return np.minimum(stress**3, stress**5) @ n / 1.e7

def joint(pilot=False):
    tab = read(OUT/'six_positions.csv').sort_values(['stage','PairID'])
    ranges = ['Fx','Fy','Fz','Mx','My','Mz']
    assert np.array_equal(tab.PairID, np.tile(np.arange(1,49), 2))
    first, last = tab[ranges].values.reshape(2,48,6)
    lower, upper = np.minimum(first,last), np.maximum(first,last)
    mid = read(OUT/'mid_positions.csv').sort_values('PairID')
    assert np.array_equal(mid.PairID, np.arange(1,49))
    actual = mid[ranges].values
    # The midpoint design is not used when constructing the boxes or selecting rows.
    # Intersect the six scalar intervals for a common positive multiple.
    for x,l,h in zip(actual,lower,upper):
        mask = x != 0
        assert ((l[~mask] <= 0) & (h[~mask] >= 0)).all()
        start = max(0.,np.minimum(l[mask]/x[mask],h[mask]/x[mask]).max())
        stop = np.maximum(l[mask]/x[mask],h[mask]/x[mask]).min()
        assert stop > 0 and stop >= start
        check = x * (start + (stop-start)*.5)
        assert ((l <= check) & (check <= h)).all()
    records = run_manifest()
    if pilot:
        records = records.iloc[[0,214,329]]
    values = []
    for rec in records.itertuples():
        x = sixsample(rec)
        keep = certify(np.diff(x,axis=0),lower,upper)
        for start in range(0,48,4):
            union = keep[:,start:start+4].any(axis=1)
            saved = x[union]
            for i in range(start,start+4):
                y = project(saved,actual[i])
                r,n = rainfall(y)
                z = r/KNEE
                nodes,weights,inside,_ = thin(z,n,1.,1.3)
                # Full projection and direct counting provide the independent data path.
                yref = project(x,actual[i])
                assert np.array_equal(yref[union],y)
                rr,nn = rainfall(yref)
                assert np.array_equal(r,rr) and np.array_equal(n,nn)
                events = np.unique(np.r_[1.,1.3,1/z[inside]])
                assert np.all((events>=1.) & (events<=1.3))
                assert len(nodes)<=inside.sum()+4
                truth = full_damage(rr,nn,events)
                estimate = curve(nodes,weights,events)
                error = np.max(abs(estimate/truth-1))
                count_error = abs(weights.sum()/nn.sum()-1)
                assert error<1.e-10 and count_error<1.e-10
                values.append((rec.run_id,i+1,len(x),len(saved),len(rr),inside.sum(),
                               len(nodes),len(events),truth[0],truth[-1],error,count_error))
        if rec.run_id % 50 == 0:
            print('Joint test, record',rec.run_id)
    cols = 'id PairID Rows Stored FullRanges Interior Retained Checks Damage1 Damage130 MaxRelativeError CountError'
    df = pd.DataFrame(values,columns=cols.split())
    print(df[['Rows','Stored','FullRanges','Interior','Retained','Checks']].sum().to_dict())
    print(df[['MaxRelativeError','CountError']].max().to_dict())
    if not pilot:
        assert len(df)==16416
        write('joint_response.csv',df)
if __name__=='__main__':
    joint('--pilot' in sys.argv)
