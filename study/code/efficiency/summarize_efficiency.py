from pathlib import Path
import csv, json, statistics as st, math, sys
from collections import Counter
ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results'/'efficiency'
OUT = BASE/'repeat' if '--repeat' in sys.argv else BASE
def read(name):
    with ((BASE if name=='payload.csv' else OUT)/name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))
def percentile(values, p):
    v=sorted(values); a=(len(v)-1)*p; lo=int(a); hi=math.ceil(a)
    return v[lo]+(a-lo)*(v[hi]-v[lo])
def write(name, rows):
    with (OUT/name).open('w', encoding='utf-8-sig', newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
query=read('query_timings.csv');build=read('construction_timings.csv');payload=read('payload.csv')
assert (len(query),len(build),len(payload))==(4998,294,14)
def validate(rows,cols):
    keys=Counter(tuple(r[c]for c in cols) for r in rows)
    assert set(keys.values())=={1}
    assert all(math.isfinite(float(r['Seconds'])) and float(r['Seconds'])>0 for r in rows)
    assert {int(r['Repetition'])for r in rows}==set(range(1,22))
validate(query,('Channel','Method','Repetition','Workload','QueryCount','OutsideFraction'))
validate(build,('Channel','Method','Repetition'))
groups={}
for r in query:
    key=(r['Channel'],r['Workload'],r['Method'],r['QueryCount'],r['OutsideFraction'])
    groups.setdefault(key,[]).append(float(r['Seconds']))
summary=[]
for key,v in groups.items():
    ch,workload,method,nq,frac=key
    summary.append(dict(Channel=ch,Workload=workload,Method=method,QueryCount=int(nq),OutsideFraction=float(frac),
                        MedianSeconds=st.median(v),P10Seconds=percentile(v,.1),P90Seconds=percentile(v,.9),PairedRepetitions=len(v)))
write('query_timing_summary.csv',summary)
bg={}
for r in build:
    bg.setdefault((r['Channel'],r['Method']),[]).append(float(r['Seconds']))
write('construction_timing_summary.csv',[dict(Channel=ch,Method=m,MedianSeconds=st.median(v),P10Seconds=percentile(v,.1),P90Seconds=percentile(v,.9)) for (ch,m),v in bg.items()])
real={};b={};resident={};core={}
for r in query:
    if r['Workload']=='known_geometry':
        key=(r['Method'],int(r['Repetition']));real[key]=real.get(key,0)+float(r['Seconds'])
for r in build:
    key=(r['Method'],int(r['Repetition']));b[key]=b.get(key,0)+float(r['Seconds'])
for r in payload:
    resident[r['Method']]=resident.get(r['Method'],0)+int(r['ResidentBytes'])
    core[r['Method']]=core.get(r['Method'],0)+int(r['CoreBytes'])
methods=sorted({m for m,rep in real});result=[]
for m in methods:
    v=[real[m,i] for i in range(1,22)];bs=[b[m,i] for i in range(1,22)];total=[v[i]+bs[i] for i in range(21)]
    speedup=[real['PooledDense',i]/real[m,i] for i in range(1,22)]
    result.append(dict(Method=m,QueryCount=144,QueryMedianSeconds=st.median(v),QueryP10Seconds=percentile(v,.1),QueryP90Seconds=percentile(v,.9),
                       BuildMedianSeconds=st.median(bs),BuildPlusOneBatchMedianSeconds=st.median(total),
                       BuildPlusOneBatchP10Seconds=percentile(total,.1),BuildPlusOneBatchP90Seconds=percentile(total,.9),
                       PairedSpeedupOverPooledMedian=st.median(speedup),PairedSpeedupOverPooledP10=percentile(speedup,.1),PairedSpeedupOverPooledP90=percentile(speedup,.9),
                       CoreBytes=core[m],ResidentBytes=resident[m]))
write('known_144_query_summary.csv',result)
contrasts=[]
for baseline,optimized in [('DomainDensePooled','DomainIndexPooled'),('DomainDensePrefix','DomainIndexPrefix'),('FullPrefix','DomainIndexPrefix')]:
    ratios=[real[baseline,i]/real[optimized,i] for i in range(1,22)]
    contrasts.append(dict(Baseline=baseline,Optimized=optimized,MedianPairedRatio=st.median(ratios),P10=percentile(ratios,.1),P90=percentile(ratios,.9)))
write('paired_primary_contrasts.csv',contrasts)
construction={(r['Channel'],r['Method'],int(r['Repetition'])):float(r['Seconds']) for r in build}
batch=[]
for channel in ('My','Mz'):
    for size in (1,16,128,1024):
        times={(r['Method'],int(r['Repetition'])):float(r['Seconds']) for r in query
               if r['Channel']==channel and r['Workload']=='synthetic'
               and int(r['QueryCount'])==size and float(r['OutsideFraction'])==0}
        assert len(times)==len(methods)*21
        def ratio(i,j):
            def total(method):
                return construction[channel,method,i]+times[method,j]
            return total('PooledDense')/total('FullPrefix')
        v=[ratio(i,i) for i in range(1,22)]
        alignments=[ratio(i,j) for i in range(1,22) for j in range(1,22)]
        batch.append(dict(Channel=channel,QueryCount=size,OutsideFraction=0,
                          PairedRepetitions=len(v),MedianRatio=st.median(v),
                          P10=percentile(v,.1),P90=percentile(v,.9),
                          MinAlignedRatio=min(alignments),MaxAlignedRatio=max(alignments)))
write('first_batch_ratios.csv',batch)

report={'session':2 if OUT!=BASE else 1,'query_timing_records':len(query),'construction_timing_records':len(build),'method_count':len(methods),
        'all_timing_max_relative_error':max(float(r['MaxRelError']) for r in query),
        'interpretation':'P10 and P90 are the 10th and 90th percentiles across 21 paired timing repetitions.',
        'known_query_summary':result,'paired_primary_contrasts':contrasts}
(OUT/'efficiency_results_summary.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
