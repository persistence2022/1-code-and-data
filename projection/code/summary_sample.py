from common import *
def main():
 fetch=lambda n:read(OUT/(n+'.csv'))
 cases=fetch('sample_points');groups=fetch('sample_groups');rec=fetch('sample_records')
 lim=fetch('cone_limits');guard=fetch('cone_checks');mc=fetch('mid_checks')
 assert len(cases)==16416 and len(groups)==4104 and len(rec)==len(guard)==342
 assert len(lim)==48 and lim.Direct.sum()==47 and lim.Cone.all()
 assert len(groups[groups.Fallback])==342
 assert (cases.K<=cases.Kw).all() and (groups.Kept<=groups.WideKept).all()
 stats=dict(Pairs=12,MidCases=int(mc.cases.sum()),DirectLimit=int(lim.Direct.sum()),ConeLimit=int(lim.Cone.sum()),Records=len(rec),Rows=int(rec.N.sum()),point_count=len(cases),groups=len(groups),force=mc.force_N.max(),moment=mc.moment_Nm.max(),energy=mc.relative_energy.max(),mix=mc.combo_gap.max())
 frac=lambda a:float(a.sum()/groups.N.sum())
 stats['retained']={'raw_extrema':frac(groups.RawKept),'endpoint_projections':frac(groups.EndKept),'per_point':float(cases.K.sum()/cases.N.sum()),'per_model':frac(groups.Kept),'per_model_wide':frac(groups.WideKept),'per_model_fallback':float(np.where(groups.Fallback,groups.N,groups.Kept).sum()/groups.N.sum()),'joint':float(rec.Shared48.sum()/rec.N.sum()),'joint_wide':float(rec.Expanded48.sum()/rec.N.sum())}
 stats['rows']={'raw_extrema':int(rec.RawKept.sum()),'joint':int(rec.Shared48.sum()),'per_model':int(groups.Kept.sum()),'all_model_rows':int(groups.N.sum())}
 def stats1(x):
  return dict(n=len(x),negative=int((x< -1e-10).sum()),positive=int((x>1e-10).sum()),gt1=int((x.abs()>.01).sum()),gt5=int((x.abs()>.05).sum()),median=np.median(abs(x)),q90=np.quantile(abs(x),.90),peak=x.abs().max())
 for fld in ['RawTurnsError','EndTurnsError','GuardError','WideGuardError']:
  stats[fld]=stats1(groups[fld]);stats[fld+'_high']=stats1(groups.loc[groups.High,fld])
 stats['equal_samples_one_point']=stats1(cases.UniformError)
 t=fetch('verify_monotone')
 assert len(t)==342 and sum(t.cone_eligible)==16416 and t.eligible.sum()==47*342
 assert np.array_equal(t.union48,rec.Shared48)and max(t.cone_error)<1e-9
 stats['verified']=dict(maxDifference=t.iloc[:,2:7].max().max(),maxCone=t.cone_error.max(),maxExtra=guard.PeakGap.max(),count=int(t.cone_eligible.sum()))
 stats['checks']='PASS'
 summary('sample_summary.json',stats)
 print(json.dumps({k:stats[k]for k in ['retained','RawTurnsError','EndTurnsError','verified']},indent=1,default=lambda v:v.item()))
if __name__=='__main__':main()
