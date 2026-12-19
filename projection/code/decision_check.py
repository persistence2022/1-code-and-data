"""Assess the effects at the original four-location maximum."""
from common import *
def main():
    x=read(OUT/'hybrid_effect.csv')
    p=read(OUT/'hybrid_peak.csv').set_index(['Geometry','id'])
    assert len(x)==16416 and len(p)==4104
    x['RelativeToGroup']=x.D00/x.groupby(['Geometry','id']).D00.transform('max')
    assert (x.RelativeToGroup>0).all()
    w=x[x.RelativeToGroup==1].copy()
    assert len(w)==4104
    w['BaselinePeakHigh']=w.groupby('Geometry').D00.rank(ascending=False,method='first')<=86
    w=w.set_index(['Geometry','id']).sort_index()
    assert w.index.equals(p.index)and np.array_equal(w.D00,p.D00)and np.array_equal(w.BaselinePeakHigh,p.High)
    # Peak of the modified design can refer to a different member.
    w['RemoteAfterPeak']=np.where(w.Group=='lattice_brace',p.D01,p.D10)/w.D00-1
    assert (w.RemoteAfterPeak>=w.Remote-1e-11).all()
    w['Shifted']=w.RemoteAfterPeak-w.Remote>1.e-11
    subset=w[w.BaselinePeakHigh]
    high=x[x.High&(x.Remote.abs()>.05)]
    out=dict(local_high_above_5=len(high),median_fraction_original_peak=float(high.RelativeToGroup.median()))
    for name,q in [('original_peak',w),('original_peak_high',subset)]:
        nz=q[q.Remote.abs()>.05]
        out[name]=dict(n=len(q),above_five=len(nz),positive5=sum(q.Remote>.05),geometries=int(nz.reset_index().Geometry.nunique()),maximum=float(q.Remote.abs().max()),medianabs=float(q.Remote.abs().median()),p90abs=float(q.Remote.abs().quantile(.90)),shifted=int(q.Shifted.sum()),above_five_after_peak=int((q.RemoteAfterPeak.abs()>.05).sum()))
    h=subset.groupby(level='Geometry').Remote.agg(['size','min','median','max']).reset_index()
    assert len(h)==12 and len(subset)==1032 and len(high)==1313
    write('baseline_peak.csv',w.reset_index());write('baseline_by_geometry.csv',h);summary('baseline_diagnostic.json',out)
    print(out)
if __name__=='__main__':main()
