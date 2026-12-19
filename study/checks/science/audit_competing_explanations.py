from pathlib import Path
import csv, json, hashlib, math
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
SOURCE=HERE/'inputs'
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name, rows):
    with (HERE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def kernel(r,a,k):
    q=np.atleast_1d(a)[:,None]*r[None,:]/k
    return np.where(q<1,q**5,q**3)/1e7
def scalar_damage(r,n,a,k):
    return math.fsum(float(w)*(float(a)*float(v)/k)**(5 if a*v<k else 3)/1e7 for v,w in zip(r,n))
def integrated(r,n,nh,left,right,k):
    events=k/r;events=events[(events>left)&(events<right)]
    points=np.unique(np.r_[left,events,right]);x,w=np.polynomial.legendre.leggauss(32)
    value=0.
    for lo,hi in zip(points[:-1],points[1:]):
        loglo,loghi=np.log(lo),np.log(hi)
        a=np.exp((loghi-loglo)*x/2+(loglo+loghi)/2)
        g=kernel(r,a,k);low=a[:,None]*r<k
        f=(g*low)@n/(g@n);fh=(g*low)@nh/(g@nh)
        value+=(loghi-loglo)/2*np.dot(w,2*(fh-f))
    return float(value)
spectra=read(SOURCE/'spectra.csv')
queries=read(SOURCE/'development_queries.csv')
source_qc=read(SOURCE/'source_qc.csv')
knee=45*.2**(1/3)
allnodes=[];allcurves=[];summaries=[];checks=[];information=[]
for ch in ['My','Mz']:
    part=[x for x in spectra if x['Channel']==ch]
    r=np.array([float(x['Range']) for x in part]);n=np.array([float(x['Count']) for x in part])
    train=np.array([abs(float(x['Transfer_MPa_per_Nm'])) for x in queries if x['Channel']==ch and float(x['PrimaryTraining'])==1 and float(x['GammaM'])==1])
    row=next(x for x in source_qc if x['Channel']==ch)
    bounds=np.array([float(row['DevelopmentLower']),float(row['DevelopmentUpper'])])
    grid=np.unique(np.r_[np.geomspace(*bounds,501),train,knee/r[(knee/r>=bounds[0])&(knee/r<=bounds[1])]])
    g=kernel(r,grid,knee);d=g@n;gt=kernel(r,train,knee);dt=gt@n
    c0=[n/n.sum(),*(gt*n[None,:]/dt[:,None])]
    z=r/r.max();m3=n*z**3;m5=n*z**5
    for label,extras in [
        ('count_and_training',[]),
        ('count_training_and_global_moments',[m3/m3.sum(),m5/m5.sum()]),
        ('count_training_global_moments_and_branch_share',[m3/m3.sum(),m5/m5.sum(),*((gt*(train[:,None]*r<knee))*n[None,:]/dt[:,None])])]:
        A=np.array(c0+extras);u,s,vt=np.linalg.svd(A,full_matrices=True)
        rank=int(np.sum(s>1e-12*s[0]));null=vt[rank:].T
        phase=(np.arange(len(r))+.5)/len(r)
        direction=np.cos(2*np.pi*phase)+.5*np.sin(6*np.pi*phase)
        projected=null@(null.T@direction)
        v=.8*projected/max(abs(projected));nh=n*(1+v)
        dh=g@nh;fraction=(g*(grid[:,None]*r<knee))@n/d
        fractionh=(g*(grid[:,None]*r<knee))@nh/dh
        trainerr=max(abs(gt@nh/dt-1));counter=(label!='count_and_training')
        errors=[abs(nh.sum()/n.sum()-1),trainerr]
        if counter:errors += [abs((nh*z**3).sum()/m3.sum()-1),abs((nh*z**5).sum()/m5.sum()-1)]
        lowtrain=(gt*(train[:,None]*r<knee))
        branchmax=max(abs((lowtrain@nh)/(gt@nh)-(lowtrain@n)/dt))
        if 'branch_share' in label:errors.append(branchmax)
        for interval,lo,hi in [('training_hull',min(train),max(train)),('development_domain',*bounds)]:
            low_range=r<=knee/hi
            high_range=r>=knee/lo
            mid=~(low_range|high_range)
            def tail_error(mask,power):
                if not np.any(mask):return 0.
                return abs(sum(nh[mask]*r[mask]**power)/sum(n[mask]*r[mask]**power)-1.)
            errors_local=[max(abs(nh[mid]/n[mid]-1.),default=0.),tail_error(low_range,5),tail_error(high_range,3)]
            information.append(dict(Channel=ch,Control=label,Domain=interval,Lower=lo,Upper=hi,
                InteriorNodes=int(mid.sum()),MaximumInteriorCountRelativeError=errors_local[0],
                LowerTailMomentRelativeError=errors_local[1],UpperTailMomentRelativeError=errors_local[2],
                IntervalInformationSatisfied=bool(max(errors_local)<=1e-10)))
        explicit=np.array([scalar_damage(r,nh,a,knee) for a in grid])
        scalarerr=max(abs(explicit/dh-1))
        drift=abs(math.log(dh[-1]/d[-1])-math.log(dh[0]/d[0])-integrated(r,n,nh,grid[0],grid[-1],knee))
        assert min(nh/n)>=.199999999999
        assert max(errors)<1e-11 and scalarerr<1e-13 and drift<1e-12
        assert max(abs(dh/d-1))>1e-6
        for i in range(len(r)):
            allnodes.append(dict(Channel=ch,Control=label,Range=r[i],ObservedCount=n[i],ConstructedCount=nh[i],RelativePerturbation=v[i]))
        for i,a in enumerate(grid):
            allcurves.append(dict(Channel=ch,Control=label,EffectiveA=a,ReferenceDamage=d[i],ConstructedDamage=dh[i],SignedRelativeError=dh[i]/d[i]-1,SourceLowFraction=fraction[i],ConstructedLowFraction=fractionh[i],LogRatioSlope=2*(fractionh[i]-fraction[i]),IsTraining=bool(a in train)))
        hull=(grid>=min(train))&(grid<=max(train))
        summaries.append(dict(Channel=ch,Control=label,SourceNodes=len(r),ConstraintRows=len(A),ConstraintRank=rank,Nullity=len(r)-rank,TrainingQueries=len(train),TrainingLower=min(train),TrainingUpper=max(train),DevelopmentLower=bounds[0],DevelopmentUpper=bounds[1],MinWeightRatio=min(nh/n),CountRelError=abs(nh.sum()/n.sum()-1),MaxTrainingRelError=trainerr,Global3MomentRelError=abs((nh*z**3).sum()/m3.sum()-1),Global5MomentRelError=abs((nh*z**5).sum()/m5.sum()-1),MaxTrainingBranchShareAbsError=branchmax,MaxTrainingHullRelError=max(abs(dh[hull]/d[hull]-1)),MaxDomainRelError=max(abs(dh/d-1)),IndependentScalarRelError=scalarerr,IntegralIdentityAbsError=drift))
        checks.append(dict(Check=ch+'_'+label,Status='PASS',MaximumConstraintResidual=max(errors),Scope='Prescribed perturbation on the calibration support'))
write('competing_explanations_nodes.csv',allnodes)
write('competing_explanations_information.csv',information)
write('competing_explanations_curves.csv',allcurves)
write('competing_explanations_summary.csv',summaries)
write('competing_explanations_checks.csv',checks)
metadata=dict(status='PASS',title='Nested information-matched counterfactual measures',source='Pooled original support and calibration training queries; portable snapshots in inputs',holdout_queries_read=False,independence='Analytical controls on a common finite support',selection='One fixed deterministic direction cos(2*pi*u)+0.5*sin(6*pi*u), u=(rank-0.5)/N, projected onto each declared nullspace. Evaluate all 501 log-spaced development-domain points augmented with training and knee points.',weight_rule='n_hat=n*(1+0.8*v/||v||_infinity), v in the declared scaled-constraint nullspace; all weights >= 0.2*n',svd_rank_tolerance=1e-12,checks=checks,input_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [SOURCE/'spectra.csv',SOURCE/'development_queries.csv',SOURCE/'source_qc.csv']})
(HERE/'competing_explanations_manifest.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summaries,indent=2))
