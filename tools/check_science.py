from pathlib import Path
from fractions import Fraction
import csv, hashlib, json, shutil
import numpy as np
import argparse
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
SOURCE=args.source.resolve();OUT=args.output.resolve();OUT.mkdir(parents=True,exist_ok=True);BASE=OUT.parent
USED={}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(rel):
    p=SOURCE/rel; USED[rel]=sha(p)
    if p.suffix=='.json': return json.loads(p.read_text(encoding='utf-8-sig'))
    return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def exact_basis(rows):
    basis=[]
    for row in rows:
        v=[Fraction(x) for x in row]
        for pivot,b in basis:
            if v[pivot]:
                c=v[pivot];v=[x-c*y for x,y in zip(v,b)]
        pivot=next((i for i,x in enumerate(v) if x),None)
        if pivot is not None:
            c=v[pivot];v=[x/c for x in v]
            basis.append((pivot,v));basis.sort(key=lambda t:t[0])
    return basis
def contained(row,basis):
    v=[Fraction(x) for x in row]
    for pivot,b in basis:
        if v[pivot]:
            c=v[pivot];v=[x-c*y for x,y in zip(v,b)]
    return not any(v)
def active_rows(r,n,a,k):
    q=a[:,None]*r[None,:]/k
    g=np.where(q<1,q**5,q**3)/1e7;d=g@n
    m3=n*(r/r.max())**3;m5=n*(r/r.max())**5
    return np.array([n/n.sum(),*(g*n/d[:,None]),m3/m3.sum(),m5/m5.sum(),*((g*(q<1))*n/d[:,None])])
spectra=read('checks/science/inputs/spectra.csv')
queries=read('checks/science/inputs/development_queries.csv')
k=45*.2**(1/3)
results=[]
for ch in ['My','Mz']:
    s=[x for x in spectra if x['Channel']==ch]
    rf=[Fraction(x['Range']) for x in s]
    r=np.array([float(x) for x in rf]);n=np.array([float(x['Count']) for x in s])
    assert np.all(r>0) and np.all(n>0) and np.all(np.diff(r)>0)
    assert all(x.denominator==1 for x in rf)
    astr=[x['Transfer_MPa_per_Nm'] for x in queries if x['Channel']==ch and float(x['PrimaryTraining'])==1 and float(x['GammaM'])==1]
    a=np.array([abs(float(x)) for x in astr])
    af=[abs(Fraction(x)) for x in astr]
    afbinary=[Fraction(float(x)) for x in a]
    kcube=Fraction(45**3,5)
    exact_masks=np.array([[(x*v)**3<kcube for v in rf] for x in af])
    binary_masks=np.array([[(x*v)**3<kcube for v in rf] for x in afbinary])
    assert np.array_equal(exact_masks,binary_masks)
    assert np.array_equal(exact_masks,a[:,None]*r<k)
    assert all((x*v)**3!=kcube for x in af+afbinary for v in rf)
    cube_margin=min(abs((x*v)**3/kcube-1) for x in af+afbinary for v in rf)
    th=np.sort(k/a)
    L=r<=th[0];H=r>=th[-1];I=~(L|H)
    margin=float(np.min(np.abs(a[:,None]*r/k-1)))
    assert margin>1e-4
    powers={p:[x**p for x in rf] for p in [3,5]}
    C=[[1]*len(r),powers[3],powers[5]]
    for mask in exact_masks:
        for p in [3,5]: C.append([v if ok else 0 for ok,v in zip(mask,powers[p])])
    B=[];labels=[]
    for i in np.flatnonzero(I):
        B.append([int(j==i) for j in range(len(r))]);labels.append('interior_'+str(i))
    for label,mask,p in [('low_tail',L,5),('high_tail',H,3)]:
        if np.any(mask): B.append([v if ok else 0 for v,ok in zip(powers[p],mask)]);labels.append(label)
    basis=exact_basis(C)
    identified=[contained(row,basis) for row in B]
    rank=len(basis);aug=len(exact_basis(C+B))
    Cn=active_rows(r,n,a,k);_,sv,vt=np.linalg.svd(Cn,full_matrices=True)
    nr=int(np.sum(sv>1e-12*sv[0]));null=vt[nr:].T
    Bn=np.array([[float(x)*n[i] for i,x in enumerate(row)] for row in B])
    Bn=Bn/np.linalg.norm(Bn,axis=1)[:,None]
    projections=np.linalg.norm(Bn@null,axis=1)
    Cunit=Cn[np.linalg.norm(Cn,axis=1)>0]
    Cunit=Cunit/np.linalg.norm(Cunit,axis=1)[:,None]
    svaug=np.linalg.svd(np.vstack([Cunit,Bn]),compute_uv=False)
    naug=int(np.sum(svaug>1e-12*svaug[0]))
    groups=np.bincount(np.searchsorted(th,r,side='right'),minlength=len(th)+1).tolist()
    assert rank==nr and aug==naug
    if ch=='My':assert (rank,aug,int(I.sum()),all(identified))==(10,10,5,True)
    else:assert (rank,aug,int(I.sum()),sum(not x for x in identified))==(5,22,19,19)
    results.append(dict(channel=ch,source_ranges=len(r),training_coefficients=a.tolist(),training_knee_separation=margin,
        source_range_order=[int(x) for x in rf],
        training_partition_rows=[dict(exported_decimal_coefficient=raw,binary64_exact_fraction=str(binary),below_knee_mask=mask.tolist()) for raw,binary,mask in zip(astr,afbinary,exact_masks)],
        partition_certificate='Exact rational comparison of (a_j*r_i)^3 with s_k^3=18225, for both CSV decimal and binary64 coefficients; same masks as numerical implementation; no exact equalities.',
        minimum_absolute_relative_cubed_knee_separation=float(cube_margin),
        distinct_range_counts_between_sorted_training_thresholds=groups,exact_rational_rank=rank,exact_rational_augmented_rank=aug,
        extra_independent_interval_information_constraints=aug-rank,nullity=len(r)-rank,
        interior_ranges=int(I.sum()),low_tail_ranges=int(L.sum()),high_tail_ranges=int(H.sum()),
        information_rows=[dict(label=label,exactly_identified=bool(ok),numeric_null_projection=float(value)) for label,ok,value in zip(labels,identified,projections)],
        largest_numeric_information_null_projection=float(max(projections)),numeric_rank=nr,numeric_augmented_rank=naug))
curves=read('results/theory_controls/counterexample_curve.csv')
controls=read('results/theory_controls/theory_controls_summary.json')
fixture=read('checks/matlab_analytical_fixture_report.json')
rounding=dict(pure3_max_normalized_drift_percent=max(abs(float(x['Power3DriftPct'])) for x in curves),
    pure5_max_normalized_drift_percent=max(abs(float(x['Power5DriftPct'])) for x in curves),
    boundary_max_discrepancy_percent=controls['MaxInsideDomainErrorPct'],matlab_fixtures=fixture)
timings=read('results/efficiency/query_timings.csv')
summary=read('results/efficiency/known_144_query_summary.csv')
construction=read('results/efficiency/construction_timings.csv')
contrastrows=read('results/efficiency/paired_primary_contrasts.csv')
known=[x for x in timings if x['Workload']=='known_geometry']
assert known
paired={}
for x in known:
    key=(x['Method'],int(x['Repetition']))
    paired[key]=paired.get(key,0.)+float(x['Seconds'])
buildpaired={}
for x in construction:
    key=(x['Method'],int(x['Repetition']))
    buildpaired[key]=buildpaired.get(key,0.)+float(x['Seconds'])
timingchecks=[]
for row in summary:
    method=row['Method'];reps=sorted(r for m,r in paired if m==method)
    assert len(reps)==21
    seconds=np.array([paired[method,r] for r in reps]);ratios=np.array([paired['PooledDense',r]/paired[method,r] for r in reps])
    builds=np.array([buildpaired[method,r] for r in reps])
    got={'QueryMedianSeconds':float(np.median(seconds)),'QueryP10Seconds':float(np.quantile(seconds,.1)),'QueryP90Seconds':float(np.quantile(seconds,.9)),
         'BuildMedianSeconds':float(np.median(builds)),'BuildPlusOneBatchMedianSeconds':float(np.median(builds+seconds)),
         'PairedSpeedupOverPooledMedian':float(np.median(ratios)),'PairedSpeedupOverPooledP10':float(np.quantile(ratios,.1)),'PairedSpeedupOverPooledP90':float(np.quantile(ratios,.9))}
    for key,value in got.items(): assert np.isclose(value,float(row[key]),rtol=1e-12,atol=1e-16),(method,key,value,row[key])
    timingchecks.append(dict(method=method,repetitions=len(reps),**got))
contrastchecks=[]
for row in contrastrows:
    ratios=np.array([paired[row['Baseline'],r]/paired[row['Optimized'],r] for r in range(1,22)])
    got={'MedianPairedRatio':float(np.median(ratios)),'P10':float(np.quantile(ratios,.1)),'P90':float(np.quantile(ratios,.9))}
    for key,value in got.items():assert np.isclose(value,float(row[key]),rtol=1e-12,atol=1e-16)
    contrastchecks.append(dict(baseline=row['Baseline'],comparison=row['Optimized'],**got))
payload=read('results/efficiency/payload.csv')
storage=[]
for ch in ['My','Mz']:
    by={x['Method']:x for x in payload if x['Channel']==ch}
    Ns=int(by['PooledDense']['SourceNodes']);K=int(by['PooledDense']['InternalNodes']);Nret=int(by['PooledDense']['PositiveNodes'])
    expected={'PooledDense':(16*Ns,16*Ns),'FullPrefix':(24*Ns+24,24*Ns+24),
       'DomainDensePooled':(16*Nret+16,16*Nret+16+16*Ns),
       'DomainMomentDensePooled':(16*K+40,16*K+40+16*Ns),
       'DomainIndexPooled':(24*K+40,24*K+40+16*Ns),
       'DomainDensePrefix':(16*Nret+16,16*Nret+16+24*Ns+24),
       'DomainIndexPrefix':(24*K+40,24*K+40+24*Ns+24)}
    for method,(core,resident) in expected.items():
        assert (int(by[method]['CoreBytes']),int(by[method]['ResidentBytes']))==(core,resident),(ch,method)
        storage.append(dict(channel=ch,method=method,core=core,resident=resident))
domain=read('results/core/combined_domain_summary.csv')
selected=next(x for x in domain if float(x['Factor'])==3)
assert (int(selected['Accepted']),int(selected['Queries']),int(selected['Nodes']),int(selected['Bytes']),int(selected['PooledBytes']))==(124,144,118,1920,2784)
archive=read('results/archive/full/archive_results_summary.json')
assert (archive['record_count'],archive['domain_count'],archive['query_count'])==(342,342*25,342*25*31)
report=dict(status='PASS',method='Exact rational elimination, independent floating-point full-nullspace reconstruction, raw-row timing reaggregation and array-byte arithmetic; no benchmark rerun.',
    finite_calibration=results,rounding=rounding,paired_timing=timingchecks,paired_primary_contrasts=contrastchecks,storage=storage,selected_core_domain=selected,archive=archive,input_sha256=USED)
(OUT/'science_targeted_checks.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps({'status':report['status'],'rank_checks':[(x['channel'],x['exact_rational_rank'],x['exact_rational_augmented_rank']) for x in results],'timing_methods':len(timingchecks),'storage_rows':len(storage)}))
