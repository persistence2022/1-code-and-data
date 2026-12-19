from pathlib import Path
import csv,json
from collections import defaultdict
import numpy as np
root=Path(__file__).resolve().parents[1]
def read(p):
    with (root/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    with (root/p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
E=read('results/core/evaluations.csv');D=read('results/core/domains.csv');Q=read('results/core/queries.csv')
groups=defaultdict(list)
for e in E:groups[(e['Channel'],e['Method'],e['Factor'],e['Policy'])].append(e)
stats=[]
for (ch,m,f,p),rows in groups.items():
    accepted=[e for e in rows if e['Accepted']=='1'];outside=[e for e in rows if e['InDomain']=='0']
    stats.append(dict(Channel=ch,Method=m,Factor=f,Policy=p,Queries=len(rows),Accepted=len(accepted),Coverage=len(accepted)/len(rows),MaxAcceptedRelError=max([float(e['RelError']) for e in accepted],default=float('nan')),MaxAllRelError=max(float(e['RelError']) for e in rows),OutsideQueries=len(outside),Fallbacks=sum(e['FallbackUsed']=='1' for e in rows),CoreNodes=rows[0]['CoreNodes'],CoreBytes=rows[0]['CoreBytes'],ResidentBytes=rows[0]['ResidentBytes']))
write('results/core/method_summary.csv',stats)
pooled=sum(int(r['CoreBytes']) for r in stats if r['Method']=='Pooled')
widths=json.loads((root/'config/config.json').read_text())
combined=[]
for f in map(str,widths['DomainFactors']):
    z=[r for r in stats if r['Method']=='Domain' and r['Policy']=='direct' and r['Factor']==f]
    combined.append(dict(Factor=f,Accepted=sum(r['Accepted'] for r in z),Queries=len(Q),Nodes=sum(int(r['CoreNodes']) for r in z),Bytes=sum(int(r['CoreBytes']) for r in z),PooledBytes=pooled,MaxAcceptedRelError=max(r['MaxAcceptedRelError'] for r in z)))
write('results/core/combined_domain_summary.csv',combined)
u=read('results/core/uncertainty.csv');ug=defaultdict(list)
for r in u:ug[(r['Channel'],r['Factor'],r['Radius'])].append(r)
us=[]
for (ch,f,rad),r in ug.items():
    accepted=[e for e in r if e['AcceptedGuard']=='1']
    us.append(dict(Channel=ch,Factor=f,Radius=rad,Queries=len(r),AcceptedIntervals=len(accepted),MaxAcceptedEndpointError=max([float(e['EndpointRelError']) for e in accepted],default=float('nan')),MedianRelativeWidth=float(np.median([float(e['RelativeWidth']) for e in r]))))
write('results/core/uncertainty_summary.csv',us)
statuses=[]
domain_fits=defaultdict(list)
for r in E:
    if r['Method'] in ('Domain','Positive','Uniform'):
        domain_fits[(r['Method'],float(r['Factor']),r['Policy'])].append(r)
for (method,factor,policy),records in sorted(domain_fits.items()):
    assert len({r['QueryID'] for r in records})==len(records)==len(Q)
    statuses.append(dict(Method=method,Factor=factor,Policy=policy,
      Returned=sum(int(r['ReturnedFiniteValue']) for r in records),
      DeclaredInDomain=sum(int(r['DeclaredExactDomain']) for r in records),
      ObservedToleranceAndPolicyPass=sum(int(r['Accepted']) and int(r['WithinErrorTolerance']) for r in records),
      MaximumError=max(float(r['RelError']) for r in records)))
write('results/core/status_semantics.csv',statuses)
info={'new_models':len(set(r['ModelID'] for r in Q)),'queries':len(Q),'evaluation_records':len(E),'primary':[r for r in combined if float(r['Factor'])==widths['PrimaryDomainFactor']][0],'prior_screen_used_for_selection':True,'independent_scope':'Section responses in a shared structural model family'}
(root/'results/core/results_summary.json').write_text(json.dumps(info,indent=2),encoding='utf-8')
print(json.dumps(info,indent=2))
