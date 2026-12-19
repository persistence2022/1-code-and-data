"""Usage: python selection.py DATA_ROOT RESULTS_WITH_EXPANDED_CSV NEW_OUTPUT_DIRECTORY"""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
w=Path(sys.argv[3]); w.mkdir(parents=True,exist_ok=False)
d=Path(sys.argv[1])
def read(file):
    return pd.read_csv(d/(file+'.csv'),float_precision='round_trip')
def rr(n):
    return read('projection/results/'+n)
meta=read('study/inputs/archive/archive_manifest')[['run_id','dlc','stratum_id','duration']]
p=rr('paired_positions')[['PairID','Geometry','Topology']]
pairs=rr('rank_points').merge(p,on='PairID').merge(meta,left_on='id',right_on='run_id')
ix=['Geometry','id']
g=pairs.groupby(ix)
v=g[['Truth','Covariance']].max()
v['wrong']=g.Covariance.idxmax()!=g.Truth.idxmax()
v['err']=v.Covariance/v.Truth-1
v=v.join(g[['dlc','stratum_id','duration','Topology']].first()).reset_index().sort_values(ix)
v['rate']=v.Truth/v.duration
for col in ['Truth','rate','Covariance']:
    v['top_'+col]=v.groupby('Geometry')[col].rank(method='first',ascending=False)<=86
for col in ['All','Truth','rate','Covariance']:
    sub=v if col=='All' else v[v['top_'+col]]
    print(col,'n,records,strata,overlap,wrong,>5%,under5%,p90abs,maxabs',len(sub),sub.id.nunique(),sub.stratum_id.nunique(),sub.top_Truth.sum(),sub.wrong.sum(),(abs(sub.err)>.05).sum(),(sub.err<-.05).sum(),abs(sub.err).quantile(.9),abs(sub.err).max())
print(v[v.top_Truth].groupby('dlc').err.agg(['size',lambda a:sum(abs(a)>.05)]))
expanded=pd.read_csv(Path(sys.argv[2])/'expanded.csv',float_precision='round_trip')
v=v.merge(expanded,on=ix,validate='one_to_one')
assert len(v)==4104 and (v.top_Truth==v.top_D4).all() and abs(v.D4/v.Truth-1).max()<1e-7
v.to_csv(w/'selection_pairs.csv',index=False)
for key,sub in [('all',v),('original_top',v[v.top_Truth]),('expanded_top',v[v.top_Dexpanded])]:
    print(key,'pairs, records, median shortfall, max, >5%, distinct IDs above 5%',len(sub),sub.id.nunique(),sub.shortfall.median(),sub.shortfall.max(),sum(sub.shortfall>.05),sub[sub.shortfall>.05].id.nunique())
    print(sub.groupby('Topology').shortfall.agg(['size','median',lambda a:sum(a>.05)]))
    if key=='original_top':
        print(sub.loc[sub.shortfall.idxmax()].to_dict())
        print('Worst 4-point underestimation exceeding 5% while covariance matches within 5%',((sub.shortfall>.05)&(abs(sub.err)<=.05)).sum())
        stats=sub.groupby('Geometry').shortfall.agg(['size','median','max',lambda a:sum(a>.05)])
        stats.columns=['N','median','max','n_above_5pct']
        stats.to_csv(w/'top_by_design.csv')
        print(stats)
t=rr('joint_response').merge(p,on='PairID')
peak=t.loc[t.groupby(ix).Damage1.idxmax()].sort_values(ix)
high=peak[peak.groupby('Geometry').Damage1.rank(method='first',ascending=False)<=86]
for sub in [t,t[t.Interior>0],high]:
    print('midpoint count, zero K, initial, retained, p90, pooled fraction',len(sub),sum(sub.Interior==0),sub.FullRanges.median(),sub.Retained.median(),sub.Retained.quantile(.9),sub.Retained.sum()/sub.FullRanges.sum())
print('checks/max discrepancy',t.Checks.sum(),t.MaxRelativeError.max())
ret=rr('retention_bytes')
print(ret.groupby('Locations')[['FullBytes','MaskBytes','IndexBytes']].sum())

q=read('study/results/core/queries')
x=read('study/inputs/core/markov_normalized_long')
sk=45*.2**(1/3)
rows=[]
for ch,target,lower in [('My',21030.2,22417.5),('Mz',5763.4,5798.1)]:
    spec=x[x.Channel==ch].groupby('Range_Nm').Cycles.sum()
    r=spec[spec>0].index.values
    n=spec[spec>0].values
    cases=q.loc[q.Channel==ch].copy()
    eq=(n@((r/1000.)**4)/1e7)**.25
    scale=target/eq
    a=cases.EffectiveA.values
    def calc(s):
        u=np.outer(a,r*s)/sk
        return np.minimum(u**3,u**5)@n/1e7
    before,after=calc(1.),calc(scale)
    reduction=1.-after/before
    print(ch,eq,eq-lower,scale,reduction.min(),np.median(reduction),reduction.max(),sum(before>=1),sum(after>=1))
    cases['DEL4_kNm']=eq
    cases['table_81_9_kNm']=lower
    cases['target_kNm']=target
    cases['range_multiplier']=scale
    cases['source_damage']=before
    cases['scaled_damage']=after
    cases['reduction']=reduction
    rows.append(cases)
pd.concat(rows).to_csv(w/'scale_sensitivity.csv',index=False)
