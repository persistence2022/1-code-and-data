import csv, sys, json, math
from collections import defaultdict
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from pathlib import Path
import numpy as np
getcontext().prec=50
root=Path(sys.argv[1])
def entries(p):
    with (root/(p+'.csv')).open(encoding='utf-8-sig') as f:
        yield from csv.DictReader(f)
def data(name):
    return list(entries('results/diagnostics/'+name))
def close(a,b,tol=2.e-12,rel=2.e-12):
    assert math.isclose(float(a),float(b),rel_tol=rel,abs_tol=tol),(a,b)
def exact_bands():
    cases=0
    for ml,mh in [(5,3),(3,5),(6,2),(2,6)]:
        for ks in [[],[F(4,3)],[F(9,8),F(19,10)],[F(5,4),F(5,4)+F(1,10**7)]]:
            r=[F(1,5),*(1/a for a in ks),F(7,3)]
            for i in range(32):
                n=[F(1+(i+j*7)%13,3+j) for j in range(len(r))]
                m=[x*F((3*i+j*5)%23,11) for j,x in enumerate(n)]
                def sums(a,w):
                    left=sum((z*(a*x)**ml for z,x in zip(w,r) if a*x<1),F(0))
                    return left+sum(z*(a*x)**mh for z,x in zip(w,r) if a*x>=1),left
                e={};l={};share={}
                for a in [F(1),*ks,F(2)]:
                    t,b=sums(a,n);h,g=sums(a,m)
                    e[a]=(h-t)/t;l[a]=(g-b)/t;share[a]=b/t
                eps=max(abs(p[a]) for p in (e,l) for a in (1,2))
                amp=F(1)
                for j,y in enumerate(ks):
                    vals=[]
                    for a in ([F(1),F(2)] if len(ks)==1 else [F(1+j)]):
                        q=(y/a)**(ml-mh);den=1+(q-1)*share[a]
                        assert e[y]==(e[a]+(q-1)*l[a])/den
                        vals.append((1+abs(q-1))/den)
                    amp=max(amp,min(vals))
                assert max(map(abs,e.values()))<=amp*eps
                cases+=1
    return cases

def three_crossings():
    r=[F(i,20)for i in (11,13,17)]
    n=[F(1)]*3
    v=[r[j-2]**3*r[j-1]**5-r[j-1]**3*r[j-2]**5 for j in range(3)]
    weights=[1+x/(2*max(map(abs,v)))for x in v]
    assert weights==[F(3,2),F(12653,21970),F(25896,24565)]
    def damage(x,w):
        return sum(c*min((x*z)**3,(x*z)**5) for c,z in zip(w,r))/10
    for m in (3,5): assert sum((h-1)*z**m for h,z in zip(weights,r))==0
    loc=[F(1),*(1/j for j in r[::-1]),F(2)]
    err=[damage(a,weights)/damage(a,n)-1 for a in loc]
    assert err==[0,0,F(-31944,1362641),0,0] and sum(weights)!=sum(n)
    return dict(ranges=list(map(str,r)),weights=list(map(str,weights)),positions=list(map(str,loc)),errors=list(map(str,err)))


def grouped():
    ice=defaultdict(lambda:defaultdict(D))
    for item in entries('inputs/core/markov_normalized_long'):
        if D(item['Cycles'])>0:ice[item['Channel']][D(item['Range_Nm'])]+=D(item['Cycles'])
    return ice
def requests():
    pool=grouped()
    k=D(18225)**(D(1)/3)
    beams={(z['Geometry'],z['Case'],z['Group']):z for z in entries('results/geometry/all_group_peak_transfer')}
    coef={}
    for z in entries('results/core/queries'):
        b=beams[z['Geometry'],z['Case'],z['Group']]
        value=(abs(D(b['a_Pa_per_Nm']))+(D(b['b_Pa_per_Nm'])**2+D(b['c_Pa_per_Nm'])**2).sqrt())*D(z['GammaM'])*D('1e-6')
        close(value,z['EffectiveA'],1e-20)
        coef[z['QueryID']]=(z['Channel'],value)
    lookup={(z['QueryID'],round(float(z['Radius']),2)):z for z in data('requests')}
    assert len(lookup)==len(data('requests'))
    nr=0;maxdiff=0
    for ch,num in [('My',51),('Mz',67)]:
        a=pool[ch];lo,hi=min(a),max(a);q=defaultdict(D);n=defaultdict(D)
        for r,w in a.items():
            j=min(num-1,int((r-lo)*num//(hi-lo)));q[j]+=r*w;n[j]+=w
        b={q[j]/n[j]:n[j] for j in n}
        def value(ar,t):
            return sum(w*min((ar*r/k)**3,(ar*r/k)**5)for r,w in t.items())
        def err(ar):return value(ar,b)/value(ar,a)-1
        knots=sorted({k/r for m in (a,b) for r in m})
        cand={ar:err(ar)for ar in knots}
        ac=[D(h['Transfer_MPa_per_Nm']).__abs__()*D(h['GammaM'])for h in entries('inputs/core/development_queries')if h['Channel']==ch]
        lower=min(ac)**2/max(ac);upper=max(ac)**2/min(ac)
        for row in data('sign_changes'):
            if row['Channel']!=ch:continue
            delta=D(str(round(float(row['Radius']),2)))
            hits=[];missedpos=missedneg=0
            for uid,(channel,z)in coef.items():
                if channel!=ch:continue
                l=z*(1-delta);h=z*(1+delta)
                if l<lower or h>upper:continue
                exp=lookup[uid,float(delta)]
                v=[err(u) for u in (l,z,h)]
                tests=[v[0],v[-1]]+[cand[a0] for a0 in knots if l<a0<h]
                pos=int(max(v)<0<max(tests));neg=int(min(v)>0>min(tests))
                assert int(exp['MissedPositive'])==pos and int(exp['MissedNegative'])==neg
                for col,p in zip(['ErrLower','ErrCentre','ErrUpper','MinError','MaxError'],v+[min(tests),max(tests)]):
                    close(p,exp[col],4e-14);maxdiff=max(maxdiff,abs(float(p)-float(exp[col])))
                for key,col in [('MinAt','MinError'),('MaxAt','MaxError')]:
                    loc=D(exp[key]);assert l*D('0.999999999999')<=loc<=h*D('1.000000000001')
                    close(err(loc),exp[col],4e-14)
                missedpos+=pos;missedneg+=neg;nr+=1
                hits.append((max(map(abs,tests)),max(map(abs,v))))
            assert (len(hits),missedpos,missedneg)==tuple(int(row[j]) for j in ['Accepted','MissedPositive','MissedNegative'])
            close(max(z[0]for z in hits),row['LargestAbsError']);close(max(x-y for x,y in hits),row['MaxAbsGap'])
        if ch=='Mz':
            for pt in data('torsion_detail'):
                x=D(pt['Coefficient'])
                close(value(x,a)/D(10**7),pt['FullDamage'])
                close(value(x,b)/D(10**7),pt['BinnedDamage'])
                close(err(x),pt['SignedError'])
    assert nr==len(lookup)
    return dict(accepted_requests=nr,maximum_difference=maxdiff)
def stability():
    raw=grouped();out=[]
    shifts=defaultdict(list);events=defaultdict(list)
    for z in data('weight_directions'):shifts[z['Channel'],int(z['SingletonBand'])].append(z)
    for z in data('crossing_bounds'):events[z['Channel'],int(z['SingletonBand'])].append(z)
    knee=D(18225)**(D(1)/3)
    for row in data('conditioning'):
        ch=row['Channel'];h=int(row['SingletonBand'])
        rr,nn=zip(*sorted(raw[ch].items()));rr=list(rr);nn=list(nn)
        a=sorted({abs(D(r['Transfer_MPa_per_Nm'])) for r in entries('inputs/core/development_queries')if r['Channel']==ch and D(r['GammaM'])==1 and int(r['PrimaryTraining'])})
        k=sorted(knee/x for x in rr if a[0]<knee/x<a[-1])
        if h:
            lengths=[2]*10;lengths[h-1]=1;j=0
            anchors=[a[0]]
            for ln in lengths[:-1]:
                j+=ln;anchors.append((k[j-1]+k[j])/2)
            a=anchors+[a[-1]]
        vec=shifts[ch,h];assert len(vec)==len(rr)
        for z,x,w in zip(vec,rr,nn):
            close(z['Range'],x);close(z['Count'],w)
        delta=[D(z['RelativeChange'])for z in vec]
        change=[n*v for n,v in zip(nn,delta)]
        assert min(delta)>-1
        close(max(abs(e) for e,x in zip(delta,rr) if a[0]<knee/x<a[-1]),.1)
        mat=[];low=[];stats={};res=[]
        for p in (0,3,5):
            f=[w*x**p for w,x in zip(nn,rr)];su=sum(f)
            mat.append([float(v/su)for v in f]);res.append(sum(v*di for v,di in zip(f,delta))/su)
        for x in a+k:
            g=[(r*x/knee)**(5 if r*x<knee else 3) for r in rr]
            g0=[y if r*x<knee else D(0)for r,y in zip(rr,g)]
            dot=lambda p,w:sum(zi*wi for zi,wi in zip(p,w))
            de=dot(g,nn);stats[x]=[dot(g,change)/de,dot(g0,change)/de,dot(g0,nn)/de]
            if x in a:
                mat.append([float(gi*ni/de)for gi,ni in zip(g,nn)])
                low.append([float(gi*ni/de)for gi,ni in zip(g0,nn)])
        C=np.array(mat+low)
        _,sv,vt=np.linalg.svd(C,full_matrices=False)
        rank=int((sv>sv[0]*1e-12).sum());assert rank==int(row['Rank'])
        close(row['SVRatio'],sv[0]/sv[rank-1],rel=5e-9)
        assert abs(np.dot(vt[rank-1],np.array(delta,dtype=float))/np.linalg.norm(np.array(delta,dtype=float)))>1-1e-9
        b=max(abs(v) for x in a for v in stats[x][:2])
        residual=max(b,max(map(abs,res)))
        observed=max(abs(v[0])for v in stats.values())
        factor=D(1)
        assert len(k)==len(events[ch,h])
        for p,z in zip(k,events[ch,h]):
            choices=[x for x in a if not any(min(x,p)<y<max(x,p) for y in k)]
            assert choices
            ratio=lambda x:(p/x)**2
            amp=lambda x:(1+abs(ratio(x)-1))/(1+(ratio(x)-1)*stats[x][2])
            al=min(map(amp,choices));factor=max(factor,al)
            anchor=min(choices,key=lambda x:abs(D(z['Anchor'])-x))
            close(z['Crossing'],p,1e-19);close(z['Anchor'],anchor,1e-19)
            close(z['LowShare'],stats[anchor][2]);close(z['PowerRatio'],ratio(anchor))
            close(z['Gain'],al);close(z['SignedError'],stats[p][0]);close(z['ReconstructedError'],stats[p][0])
        assert observed<=b*factor+D('1e-28')
        for label,value in zip(('ConstraintResidual','BranchResidual','DamageChange','GainBound','ErrorBound'),[residual,b,observed,factor,factor*b]):
            close(row[label],value,2.e-14)
        out.append(float(factor))
    assert len(out)==11
    return dict(layouts=len(out),largest_gain=max(out),lowest_gain=min(out))

def archive():
    src=defaultdict(list)
    for z in entries('results/archive/full/spectrum_nodes'):
        src[int(z['run_id'])].append([float(z['range_Nm']),float(z['cycle_weight']),float(z['z'])])
    p=np.geomspace(.5,2,31)[:,None]
    grid=defaultdict(list);ecomp=[];gaps=[]
    for row in data('scale_records'):
        t=float(row['Fraction']);rid=int(row['Run'])
        r,n,z=np.array(src[rid]).T
        origin=math.sqrt(r.min()*r.max())
        ratio=math.sqrt(np.average(z**2,weights=n*z**3))
        close(origin,row['GeometricScale']);close(origin*ratio,row['MomentScale'])
        close(ratio,row['ScaleRatio']);close(origin*ratio**t,row['ReferenceRange'])
        a=p/ratio**t
        v=a*z;mat=n*np.minimum(v**3,v**5);base=mat.sum(axis=1)
        low=(v[-1]<=1);high=(v[0]>=1)
        rest=~low&~high
        qq=list(z[rest]);ww=list(n[rest])
        for cut,order in [(low,5),(high,3)]:
            if sum(cut)<=2:
                qq.extend(z[cut]);ww.extend(n[cut]);continue
            x=z[cut];y=n[cut];ll=x.min();uu=x.max()
            weights=np.linalg.solve([[1.,1.],[(ll/uu)**order,1.]],[y.sum(),y@((x/uu)**order)])
            assert np.all(weights>=0)
            qq.extend([ll,uu]);ww.extend(weights)
        comp=a*np.array(qq);recon=np.minimum(comp**3,comp**5)@np.array(ww)
        diff=max(abs(recon/base-1));ecomp.append(float(diff))
        assert diff<3e-14 and float(row['MaxExact'])<3e-14 and float(row['CountError'])<3e-14
        frac=mat[15,v[15]<1].sum()/base[15];err=base[15]*p[:,0]**3/base-1
        size=(len(ww)+1)/len(n)
        for key,truth in zip(['CentreShare','LowerCubic','UpperCubic','MaxCubic','StorageRatio'],[frac,err[0],err[-1],max(abs(err)),size]):
            close(row[key],truth)
        g0=mat[15]
        islow=v[15]<1
        powers=p[:16,0]**3
        den=base[15]*powers
        left=(powers*g0[islow].sum()-mat[:16,islow].sum(axis=1))/den
        right=(powers*g0[~islow].sum()-mat[:16,~islow].sum(axis=1))/den
        loss=left+right
        assert left.min()>-2e-14 and right.min()>-2e-14
        gap=max(abs(loss/(1-loss)-err[:16]))
        assert gap<2e-13 and np.all((loss>0.5)==(err[:16]>1))
        assert max(abs(left-(1-p[:16,0]**2)*frac))<3e-14
        gaps.append(float(gap))
        for key,truth in zip(['LowDeficit','CrossingDeficit','TotalDeficit'],[left[0],right[0],loss[0]]):
            close(row[key],truth,2e-14)
        grid[t].append([ratio,frac,max(abs(err)),size,left[0],right[0],loss[0]])
    assert len(src)==342 and len(grid)==9
    for row in data('scale_summary'):
        x=np.array(grid[float(row['Fraction'])]);assert x.shape==(342,7)
        for label,v in zip(['MedianScaleRatio','MedianCentreShare','MedianMaxCubic','MedianStorageRatio'],np.median(x,axis=0)):
            close(row[label],v)
        assert (x[:,2]>.01).sum()==int(row['AboveOnePercent'])
        metrics=[*np.median(x[:,4:],axis=0),x[:,4].max(),x[:,6].min(),(x[:,5]>x[:,4]).sum(),(x[:,4]>.5).sum(),(x[:,6]>.5).sum()]
        for label,value in zip(['MedianLowDeficit','MedianCrossingDeficit','MedianTotalDeficit','MaxLowDeficit','MinTotalDeficit','CrossingLarger','LowAboveHalf','TotalAboveHalf'],metrics):
            close(row[label],value,2e-14)
        close(row['SmallestMaxCubic'],x[:,2].min());close(row['LargestMaxCubic'],x[:,2].max())
    moment=np.array(grid[1.])
    return dict(records=len(src),scales=len(grid),probes=len(ecomp)*len(p),largest_exact_difference=max(ecomp),
                deficit_checks=len(gaps)*16,largest_deficit_identity_gap=max(gaps),
                crossing_larger_at_moment_scale=int(np.sum(moment[:,5]>moment[:,4])),
                largest_initial_deficit=float(moment[:,4].max()),smallest_total_deficit=float(moment[:,6].min()))

def decisions():
    ref=grouped()['Mz'];k=D(18225)**(D(1)/3)
    nodes=defaultdict(dict)
    for x in entries('results/core/nodes'):
        nodes[x['RepID']][D(x['Range'])]=D(x['Count'])
    a={z['QueryID']:D(z['EffectiveA'])for z in entries('results/core/queries')if z['Channel']=='Mz'}
    dom=next(i for i in entries('results/core/domains') if i['RepID']=='Mz_Domain3')
    l,h=(D(dom[s])for s in ['ALower','AUpper'])
    def dmg(x,t):return sum(w*min((x*r/k)**3,(x*r/k)**5)for r,w in t.items())/D('1e7')
    lookup={(x['RepID'],x['QueryID']):x for x in data('decision_queries')}
    assert len(lookup)==8*48==len(data('decision_queries'))
    res={};bands={};summaries={}
    details={(x['RepID'],x['QueryID'],D(x['Radius'])):x for x in data('interval_decision_queries')}
    summary={(x['RepID'],D(x['Radius'])):x for x in data('interval_decisions')}
    assert len(details)==len(data('interval_decision_queries'))
    global_root=D(next(s['ThresholdCoefficient'] for s in data('decisions') if s['RepID']=='Mz_Pooled'))
    radii=sorted({D(z['Radius']) for z in data('requests') if z['Channel']=='Mz'})
    assert len(radii)==4
    tested=0
    for v in data('decisions'):
        rid=v['RepID'];s=nodes[rid]
        assert int(v['Ranges'])==len(s) and float(v['Threshold'])==1
        near=[l,h]+[k/r for q in [ref,s]for r in q if l<k/r<h]
        e=[dmg(x,s)/dmg(x,ref)-1 for x in near]
        lo=min(e);hi=max(e)
        close(v['MinError'],lo);close(v['MaxError'],hi)
        x=D(v['ThresholdCoefficient']);assert l<x<h
        close(dmg(x,s),1,2e-13,0)
        zeros=[0]*8
        for key,val in a.items():
            z=lookup[rid,key];y=dmg(val,s);t=dmg(val,ref)
            close(z['Coefficient'],val,1e-20)
            close(z['ReferenceDamage'],t);close(z['Damage'],y)
            truth=[int(e) for e in [t>=1>y,t<1<=y,y<1+lo,y>=1+hi]]
            assert [int(z[j])for j in ['CrossedDown','CrossedUp','CertainBelow','CertainAboveOrEqual']]==truth
            assert (y>=1)==(val>=x)
            zeros=[x1+y1 for x1,y1 in zip(zeros,[1,t>=1,y>=1,*truth,1-truth[-1]-truth[-2]])]
        assert [int(v[j])for j in ['Queries','ReferenceAboveOrEqual','ComputedAboveOrEqual','CrossedDown','CrossedUp','CertainBelow','CertainAboveOrEqual','CheckFull']]==zeros
        res[rid]=zeros
        for radius in radii:
            counts=[0]*8
            for key,val in a.items():
                lower,upper=val*(1-radius),val*(1+radius)
                if lower<l or upper>h:continue
                tested+=1
                u=details[rid,key,radius]
                close(lower,u['Lower'],1e-19);close(upper,u['Upper'],1e-19)
                f1,f2=dmg(lower,ref),dmg(upper,ref)
                y1,y2=dmg(lower,s),dmg(upper,s)
                for col,truth0 in zip(['RefLower','RefUpper','PredLower','PredUpper'],[f1,f2,y1,y2]):
                    close(u[col],truth0)
                truth=int(lower>=global_root)+int(upper>=global_root)
                raw=int(lower>=x)+int(upper>=x)
                assert truth==int(f1>=1)+int(f2>=1) and raw==int(y1>=1)+int(y2>=1)
                signs=[]
                for y3 in (y1,y2):
                    bot,top=y3/(1+hi),y3/(1+lo)
                    signs.append(1 if bot>=1 else 0 if top<1 else -1)
                stage=-1 if min(signs)<0 else sum(signs)
                final=truth if stage<0 else stage
                assert final==truth and (stage<0 or raw==truth)
                assert [int(u[col]) for col in ['TruthClass','ApproxClass','ScreenClass','FinalClass']]==[truth,raw,stage,final]
                counts=[i+j for i,j in zip(counts,[1,truth==0,truth==1,truth==2,raw!=truth,stage<0,stage>=0,final!=truth])]
            vals=summary[rid,radius]
            assert [int(vals[k])for k in ['Eligible','Below','Straddles','AboveOrEqual','Changed','Refer','Resolved','RemainingChanges']]==counts
            summaries[rid+'_'+str(radius)]=counts
        bands[rid]=[str(lo),str(hi)]
    assert tested==len(details)==1528 and len(summaries)==len(summary)==32
    assert len(res)==8
    return dict(queries=48,methods=8,comparisons=len(lookup),counts=res,intervals_per_method=tested//8,interval_evaluations=tested,verified_rows=len(summaries))


if __name__=='__main__':
    report=dict(rational_cases=exact_bands(),three_crossings=three_crossings(),intervals=requests(),thresholds=decisions(),stability=stability(),archive=archive(),status='PASS')
    dest=root/'checks';dest.mkdir(exist_ok=True)
    (dest/'diagnostic_verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2))
