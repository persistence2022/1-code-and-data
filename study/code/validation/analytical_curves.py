from pathlib import Path
import json
import math
import numpy as np
from independent_analysis_check import damage, reduce_domain, integrated_fraction_difference, save_csv

root=Path(__file__).resolve().parents[2]
out=root/'results/theory_controls';out.mkdir(parents=True,exist_ok=True)
r=np.array([.5,1.5,2.]);w=np.array([10.,10.,10.]);wh=w+.5*np.array([8-3.375,.03125-8,3.375-.03125])
a=np.unique(np.r_[np.geomspace(.35,2.8,241),[1.,.5,2/3,2.]])
ratio0=damage(r,wh,1.)[0]/damage(r,w,1.)[0]
anchor=damage(r,wh,a[0])[0]/damage(r,w,a[0])[0]
records=[]
for av in a:
 d,f=damage(r,w,av);dh,fh=damage(r,wh,av)
 ratios=[]
 for power in (3.,5.):
  now=damage(r,wh,av,m_low=power,m_high=power)[0]/damage(r,w,av,m_low=power,m_high=power)[0]
  one=damage(r,wh,1,m_low=power,m_high=power)[0]/damage(r,w,1,m_low=power,m_high=power)[0]
  ratios.append(100*(now/one-1))
 integ=0. if av==a[0] else integrated_fraction_difference(r,w,r,wh,a[0],av)
 records.append(dict(A=av,SourceDamage=d,CompressedDamage=dh,SourceLowFraction=f,CompressedLowFraction=fh,
   BilinearDriftPct=100*((dh/d)/ratio0-1),Power3DriftPct=ratios[0],Power5DriftPct=ratios[1],
   LogRatioChange=math.log((dh/d)/anchor),IndependentIntegral=integ))
save_csv(out/'counterexample_curve.csv',records)
save_csv(out/'counterexample_nodes.csv',[dict(Range=rr,SourceCount=ww,CompressedCount=hh) for rr,ww,hh in zip(r,w,wh)])
rd=np.array([.125,.25,.5,1.,2.,4.,8.]);wd=np.arange(1.,8.);rh,wwh,k=reduce_domain(rd,wd,.5,2.)
dd=[]
for av in np.unique(np.r_[np.geomspace(.125,8,361),[.5,1,2.]]):
 exact=damage(rd,wd,av)[0];pred=damage(rh,wwh,av)[0]
 dd.append(dict(A=av,SourceDamage=exact,DomainDamage=pred,ErrorPct=100*(pred/exact-1),Inside=.5<=av<=2.))
save_csv(out/'domain_boundary_curve.csv',dd)
jj=[]
for av in np.r_[np.linspace(.6,1,121,endpoint=False),np.linspace(1,1.35,122)]:
 left=5*av**5 if av<=1 else math.nan;right=3*av**3 if av>=1 else math.nan
 jj.append(dict(A=av,LeftDerivative=left,RightDerivative=right))
save_csv(out/'knee_jump_curve.csv',jj)
meta=dict(Source='Constructed finite nonnegative spectra',
 CountSource=float(w.sum()),CountCompressed=float(wh.sum()),TrainingDamageSource=damage(r,w,1)[0],TrainingDamageCompressed=damage(r,wh,1)[0],
 TrainingSourceLowFraction=damage(r,w,1)[1],TrainingCompressedLowFraction=damage(r,wh,1)[1],
 MaxQuadratureResidual=max(abs(q['IndependentIntegral']-q['LogRatioChange']) for q in records),
 DomainSourceNodes=len(rd),DomainRetainedNodes=len(rh),InternalNodes=k,
 DomainClosedInterval=[.5,2.],MaxInsideDomainErrorPct=max(abs(q['ErrorPct']) for q in dd if q['Inside']))
(out/'theory_controls_summary.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
print(json.dumps(meta,indent=2))
