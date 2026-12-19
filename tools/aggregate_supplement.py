from pathlib import Path
import argparse,csv,hashlib,json,shutil
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]; A=R/'supplement/data'; D=R/'supplement/figure_data'; V=R/'supplement/checks'; V.mkdir(parents=True,exist_ok=True)
parser=argparse.ArgumentParser();parser.add_argument('--source',type=Path,required=True);args=parser.parse_args()
F=args.source.resolve();prior={}
A.mkdir(parents=True,exist_ok=True);D.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
files=['results/core/'+x for x in ['spectra.csv','nodes.csv','queries.csv','domains.csv','evaluations.csv','uncertainty.csv','uncertainty_summary.csv','combined_domain_summary.csv','source_qc.csv','sn_config.json']]
files+=['inputs/core/development_queries.csv','figure_data/data/F09_positive_ordering.csv','figure_data/data/F09_common_query_comparison.csv']
files+=['checks/science/'+x for x in ['competing_explanations_summary.csv','competing_explanations_curves.csv','competing_explanations_manifest.json']]
files+=['results/archive/full/'+x for x in ['record_qc.csv','spectrum_nodes.csv','domain_summary.csv','query_results.csv','overall_domain_summary.csv','stratum_domain_summary.csv','dlc_domain_summary.csv','archive_results_summary.json']]
files+=['code/prepare_spectra.m','code/+fatigue/positive.m','code/+fatigue/uniform.m','code/archive/archive_config.json','code/archive/run_archive_analysis.m','code/archive/+archivecore/rainflow_astm.m','code/archive/+archivecore/turning_points.m','checks/archive_rainflow/rainflow_validation.json','checks/archive_knee_event_validation.json']
manifest=[]
for rel in files:
 target=(A/rel) if rel.endswith('.csv') else R/'supplement/inputs'/rel
 target.parent.mkdir(parents=True,exist_ok=True)
 if True:
  assert F is not None and (F/rel).is_file(), 'Missing packaged input: '+str(target)
  shutil.copy2(F/rel,target)
 key=target.relative_to(R).as_posix()
 if F is not None and (F/rel).is_file():
  assert sha(target)==sha(F/rel),rel
  formal=(F/rel).relative_to(R).as_posix() if (F/rel).is_relative_to(R) else 'study/'+rel
 else:
  assert key in prior and sha(target)==prior[key]['sha256'], 'Packaged input hash mismatch: '+key
  formal=prior[key]['formal_source']
 manifest.append({'formal_source':formal,'package_file':key,'sha256':sha(target),'bytes':target.stat().st_size})
def rd(p):return pd.read_csv(A/p,float_precision='round_trip')
checks=[]
def ck(name,condition,detail):
 checks.append({'check':name,'pass':bool(condition),'detail':detail})
 if not condition:raise AssertionError(name)
spec=rd('results/core/spectra.csv');nodes=rd('results/core/nodes.csv');query=rd('results/core/queries.csv');dev=rd('inputs/core/development_queries.csv');dom=rd('results/core/domains.csv');ev=rd('results/core/evaluations.csv');un=rd('results/core/uncertainty.csv');comb=rd('results/core/combined_domain_summary.csv');orders=rd('figure_data/data/F09_positive_ordering.csv');common=rd('figure_data/data/F09_common_query_comparison.csv')
cfg=json.loads((R/'supplement/inputs/results/core/sn_config.json').read_text(encoding='utf-8-sig'))
def damage(r,n,a):
 x=np.atleast_1d(a)[:,None]*np.asarray(r)[None,:]/cfg['KneeStress'];return np.where(x<1,x**cfg['LowSlope'],x**cfg['HighSlope'])@np.asarray(n)/cfg['KneeCycles']
order_rechecks=[]
for row in orders.itertuples():
 ns=nodes[(nodes.Channel==row.Channel)&(nodes.Method=='Positive')&(nodes.Factor==row.Order)];ss=spec[spec.Channel==row.Channel];q=query[query.Channel==row.Channel];t=dev[(dev.Channel==row.Channel)&(dev.PrimaryTraining==1)&(dev.GammaM==1)].Transfer_MPa_per_Nm.abs().to_numpy()
 errors=np.abs(damage(ns.Range,ns.Count,q.EffectiveA.to_numpy())/damage(ss.Range,ss.Count,q.EffectiveA.to_numpy())-1)
 fit=np.max(np.abs(damage(ns.Range,ns.Count,t)/damage(ss.Range,ss.Count,t)-1))
 delta=max(abs(errors.max()-row.NewMaxRelError),abs(np.median(errors)-row.NewMedianRelError),abs(fit-row.TrainingMaxRelError))
 ck(f'ordering_{row.Channel}_{row.Order}',len(ns)==row.Nodes and delta<1e-11,{'max_summary_difference':float(delta),'node_count':len(ns)})
 order_rechecks.append({'Channel':row.Channel,'Order':row.Order,'NodeCount':len(ns),'FreshFitError':fit,'FreshMaximumNewError':errors.max(),'FreshMedianNewError':np.median(errors),'MaximumSummaryDifference':delta})
pd.DataFrame(order_rechecks).to_csv(V/'supplement_order_rechecks.csv',index=False)
part=[]
for x in dom.itertuples():
 s=spec[spec.Channel==x.SourceChannel];lo=s.Range<=cfg['KneeStress']/x.AUpper;hi=s.Range>=cfg['KneeStress']/x.ALower;mid=~lo&~hi
 ck('domain_partition_'+x.RepID,int(mid.sum())==x.InternalNodes,{'low':int(lo.sum()),'interior':int(mid.sum()),'high':int(hi.sum())})
 part.append(dict(Channel=x.SourceChannel,Factor=x.Factor,LowNodes=int(lo.sum()),InteriorNodes=int(mid.sum()),HighNodes=int(hi.sum()),SourceNodes=len(s),PositiveNodes=x.CoreNodes))
pd.DataFrame(part).to_csv(D/'SI_F02_partitions.csv',index=False)
g=[]
for (ch,beta,delta),u in un.groupby(['Channel','Factor','Radius']):
 bounds=dom[(dom.SourceChannel==ch)&(dom.Factor==beta)].iloc[0];q=query.set_index('QueryID').loc[u.QueryID];accepted=(q.EffectiveA.to_numpy()*(1-delta)>=bounds.ALower)&(q.EffectiveA.to_numpy()*(1+delta)<=bounds.AUpper)
 ck(f'guard_{ch}_{beta}_{delta}',np.array_equal(accepted,u.AcceptedGuard.astype(bool).to_numpy()),{'accepted':int(accepted.sum()),'queries':len(u)})
 g.append(dict(Channel=ch,Factor=beta,Radius=delta,Accepted=int(accepted.sum()),Queries=len(u),Coverage=100*accepted.mean(),MedianWidthPercent=100*u.RelativeWidth.median(),MaxEndpointError=u.loc[u.AcceptedGuard==1,'EndpointRelError'].max() if accepted.any() else 0))
guard=pd.DataFrame(g);guard.to_csv(D/'SI_F02_guard.csv',index=False)
cs=rd('checks/science/competing_explanations_summary.csv');cv=rd('checks/science/competing_explanations_curves.csv')
for x in cs.itertuples():
 z=cv[(cv.Channel==x.Channel)&(cv.Control==x.Control)];mx=z.SignedRelativeError.abs().max();h=z[(z.EffectiveA>=x.TrainingLower)&(z.EffectiveA<=x.TrainingUpper)].SignedRelativeError.abs().max()
 ck('counterfactual_'+x.Channel+'_'+x.Control,abs(mx-x.MaxDomainRelError)<1e-14 and abs(h-x.MaxTrainingHullRelError)<1e-14,{'development_max':mx,'training_hull_max':h,'grid_rows':len(z)})
qc=rd('results/archive/full/record_qc.csv');ar=rd('results/archive/full/domain_summary.csv');aq=rd('results/archive/full/query_results.csv');an=rd('results/archive/full/spectrum_nodes.csv');overall=rd('results/archive/full/overall_domain_summary.csv');strat=rd('results/archive/full/stratum_domain_summary.csv')
ck('archive_coverage',len(qc)==342 and qc.run_id.nunique()==342 and len(ar)==8550 and len(aq)==265050 and qc.stratum_id.nunique()==62,{'records':len(qc),'domains':len(ar),'queries':len(aq),'strata':qc.stratum_id.nunique()})
ck('archive_complete_parameter_grid',ar.groupby('run_id').size().eq(25).all() and aq.groupby(['run_id','domain_id']).size().eq(31).all() and len(strat)==62*25,{'record_domain_queries':31,'stratum_domain_rows':len(strat)})
counts=an.groupby('run_id').agg(support_count=('z','size'),cycle_count_sum=('cycle_weight','sum'))
ck('archive_count_and_half_cycles',np.array_equal(counts.support_count.to_numpy(),qc.sort_values('run_id').support_count.to_numpy()) and np.allclose(qc.cycle_count_sum,qc.closed_cycle_rows+0.5*qc.half_cycle_rows,rtol=0,atol=0) and np.allclose(counts.cycle_count_sum.to_numpy(),qc.sort_values('run_id').cycle_count_sum.to_numpy(),rtol=0,atol=0),'Positive-range pooling preserves full and residual-half cycle weights exactly in serialized tables.')
zmax=0
for rid,z in an.groupby('run_id'):
 scale=qc.loc[qc.run_id==rid,'geometric_range_Nm'].iloc[0];zmax=max(zmax,float(np.max(np.abs(z.range_Nm/scale/z.z-1))))
ck('archive_normalization',zmax<1e-12,{'max_relative_z_difference':zmax})
agg=aq.groupby(['run_id','domain_id']).agg(positive=('positive_relative_error',lambda x:x.abs().max()),direct=('direct_moment_relative_error',lambda x:x.abs().max()),scalar3=('scalar3_relative_error',lambda x:x.abs().max()),scalar5=('scalar5_relative_error',lambda x:x.abs().max())).reset_index();m=ar.merge(agg,on=['run_id','domain_id'],validate='one_to_one')
errdiff=0
for a,b in [('positive','max_positive_relative_error'),('direct','max_direct_moment_relative_error'),('scalar3','max_scalar3_relative_error'),('scalar5','max_scalar5_relative_error')]:errdiff=max(errdiff,float((m[a]-m[b]).abs().max()))
ck('archive_query_to_domain_summaries',errdiff<1e-12,{'max_absolute_difference':errdiff})
qsort=aq.sort_values(['run_id','domain_id','a']);end=qsort.groupby(['run_id','domain_id']).nth([0,-1]);ep=end.groupby(['run_id','domain_id']).agg(s3=('scalar3_relative_error',lambda x:x.abs().max()),s5=('scalar5_relative_error',lambda x:x.abs().max())).reset_index().merge(agg,on=['run_id','domain_id'])
ck('scalar_endpoint_extrema',max((ep.s3-ep.scalar3).abs().max(),(ep.s5-ep.scalar5).abs().max())<1e-12,'All 8550 record-domain scalar maxima agree with endpoint maxima on the formal 31-point grids.')
new=ar.groupby(['a0','rho']).agg(records=('run_id','size'),median_positive_payload_ratio=('positive_payload_ratio','median'),p90_positive_payload_ratio=('positive_payload_ratio',lambda x:np.quantile(x,.9)),median_scalar3=('max_scalar3_relative_error','median'),p90_scalar3=('max_scalar3_relative_error',lambda x:np.quantile(x,.9)),median_scalar5=('max_scalar5_relative_error','median'),median_interior_count_fraction=('interior_cycle_count_fraction','median')).reset_index()
merged=new.merge(overall,on=['a0','rho'],suffixes=('_fresh','_formal'))
summarydiff=max((merged.median_positive_payload_ratio_fresh-merged.median_positive_payload_ratio_formal).abs().max(),(merged.p90_positive_payload_ratio_fresh-merged.p90_positive_payload_ratio_formal).abs().max(),(merged.median_scalar3-merged.median_max_scalar3_relative_error).abs().max())
ck('archive_parameter_summary',summarydiff<1e-12,{'max_absolute_difference':float(summarydiff)})
new.to_csv(D/'SI_F03_parameter_grid.csv',index=False)
qc['half_weight_fraction']=0.5*qc.half_cycle_rows/qc.cycle_count_sum
qc.to_csv(D/'SI_F03_record_distribution.csv',index=False)
ar[ar.rho==8][['run_id','dlc','a0','rho','positive_payload_ratio','max_scalar3_relative_error']].to_csv(D/'SI_F03_wide_domain_distribution.csv',index=False)
dlc=qc.groupby('dlc',sort=True).agg(Records=('run_id','size'),Strata=('stratum_id','nunique'),MinNodes=('support_count','min'),MedianNodes=('support_count','median'),MaxNodes=('support_count','max'),MedianHalfRows=('half_cycle_rows','median'),MedianHalfWeightPercent=('half_weight_fraction',lambda x:100*x.median())).reset_index()
dlc.to_csv(V/'supplement_archive_dlc_summary.csv',index=False)
orders.to_csv(D/'SI_T05_positive_orderings.csv',index=False)
t6=comb.copy();t6['CoveragePercent']=100*t6.Accepted/t6.Queries;t6['PayloadPercent']=100*t6.Bytes/t6.PooledBytes;t6.to_csv(D/'SI_T06_domain_widths.csv',index=False)
cs.to_csv(D/'SI_T07_information_controls.csv',index=False);dlc.to_csv(D/'SI_T08_archive_population.csv',index=False);new.to_csv(D/'SI_T09_archive_parameter_grid.csv',index=False)
rain=json.loads((R/'supplement/inputs/checks/archive_rainflow/rainflow_validation.json').read_text(encoding='utf-8-sig'));ck('rainflow_recorded_suite',len(rain['case_results'])==80 and sum(x['official_compared'] for x in rain['case_results'])==77 and all(x['passed'] for x in rain['case_results']),{'cases':80,'official_comparisons':77,'scope':'Rainflow test results from the current numerical execution.'})
report={'status':'PASS','scope':'Recomputation and aggregation of the scientific output tables.','check_count':len(checks),'checks':checks,'formal_reference_population':{'engineering_queries':144,'positive_orders_per_channel':5,'domain_factors':[.5,1,1.5,2,3,4],'counterfactuals':6,'archive_records':342,'dlcs':7,'strata':62,'record_domains':8550,'archive_queries':265050},'numbers':{'positive_training_max':float(orders.TrainingMaxRelError.max()),'positive_query_max':float(orders.NewMaxRelError.max()),'all_positive_weights_nonnegative':bool(ar.negative_payload_weights.eq(0).all()),'archive_max_positive_error':float(ar.max_positive_relative_error.max()),'archive_max_direct_error':float(ar.max_direct_moment_relative_error.max()),'archive_max_pure3_error':float(ar.max_pure3_relative_error.max()),'archive_max_pure5_error':float(ar.max_pure5_relative_error.max()),'archive_max_count_error':float(ar.count_relative_error.max()),'half_weight_fraction_min_median_max':[float(qc.half_weight_fraction.min()),float(qc.half_weight_fraction.median()),float(qc.half_weight_fraction.max())],'width_grid_accepted':guard.groupby(['Factor','Radius']).Accepted.sum().reset_index().to_dict('records')},'inputs':manifest}
dump(V/'supplement_comparison_validation.json',report);dump(V/'supplement_source_manifest.json',{'status':'PASS','files':manifest});print(json.dumps({'status':report['status'],'checks':len(checks),'numbers':report['numbers'],'dlc':dlc.to_dict('records')},indent=2))
