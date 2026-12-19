from pathlib import Path
import sys, csv
from decimal import Decimal as D, getcontext
from collections import defaultdict
getcontext().prec=50
root=Path(sys.argv[1])
def rows(name):
    with (root/name).open(encoding='utf-8-sig',newline='')as fh:
        return list(csv.DictReader(fh))
def close(x,y,rel=D('2e-12'),ab=D('3e-14')):
    x,y=D(x),D(y)
    assert x.is_finite() and y.is_finite() and abs(x-y)<=max(abs(x),abs(y))*rel+ab,(x,y)
def binned(a,m):
    lo,hi=min(a),max(a)
    r=defaultdict(D)
    n=defaultdict(D)
    for x,w in a.items():
        j=min(m-1,int((x-lo)*m//(hi-lo)))
        r[j]+=x*w
        n[j]+=w
    return {r[j]/n[j]:n[j] for j in n}
def interval(a,k,l,u):
    x={r:n for r,n in a.items() if l<k/r<u}
    for sl,p in [([r for r in a if k/r>=u],5),([r for r in a if k/r<=l],3)]:
        if not sl:continue
        i,j=min(sl),max(sl)
        if i==j:x[i]=a[i];continue
        total=sum(a[z] for z in sl)
        x[j]=sum(a[z]*(z**p-i**p) for z in sl)/(j**p-i**p)
        x[i]=total-x[j]
    return x
def value(a,r,n):
    return sum(w*min((x*a)**5,(x*a)**3) for x,w in zip(r,n))
def ratio(q,f,t):
    return value(q,t.keys(),t.values())/value(q,f.keys(),f.values())-1
one=D(1)
k=D(45)*(D('0.2')**(one/3))
pool=defaultdict(lambda:defaultdict(D))
for row in rows('inputs/core/markov_normalized_long.csv'):
    w=D(row['Cycles'])
    if w:pool[row['Channel']][D(row['Range_Nm'])]+=w
node=defaultdict(dict)
for row in rows('results/core/nodes.csv'):
    if row['Method'] not in ('Raw','Prefix'):
        node[row['RepID']][D(row['Range'])]=D(row['Count'])
summary=rows('results/envelopes/envelopes.csv')
events=defaultdict(list)
for row in rows('results/envelopes/events.csv'):
    events[row['RepID'],row['Factor']].append(row)
queries=rows('results/core/queries.csv')
assert len(summary)==84 and len(events)==84
gaps=[]
positions=[]
for row in summary:
    ch=row['Channel']
    rep=row['RepID']
    f=pool[ch]
    l,u=D(row['Lower']),D(row['Upper'])
    assert l>0 and u>l
    sel=node[rep]
    if 'Uniform' in rep: t=binned(f,len(interval(f,k,l,u)))
    elif 'Domain' in rep: t=interval(f,k,l,u)
    else:t=sel
    assert len(sel)==len(t)==int(row['Ranges'])
    for x,y in zip(sorted(sel),sorted(t)):
        close(x,y)
        close(sel[x],t[y])
    full={l,u}|{k/r for r in f if l<k/r<u}
    other={l,u}|{k/r for r in t if l<k/r<u}
    vs={x:ratio(x/k,f,t)for x in full|other}
    lo,hi=min(vs.values()),max(vs.values())
    close(lo,row['SignedMin'])
    close(hi,row['SignedMax'])
    close(max(abs(lo),abs(hi)),row['ContinuousAbs'])
    close(max(abs(vs[l]),abs(vs[u])),row['EndpointAbs'])
    close(min(vs[x]for x in full),lo)
    close(max(vs[x]for x in other),hi)
    close(max(vs[x]for x in full),row['FullKneeMax'])
    if 'Domain' not in rep:
        close(vs[min(vs,key=vs.get)],ratio(D(row['AtMin'])/k,f,t))
        close(vs[max(vs,key=vs.get)],ratio(D(row['AtMax'])/k,f,t))
    else:assert max(abs(lo),abs(hi))<D('1e-42')
    if 'Uniform' in rep:
        close(min(vs,key=vs.get),row['AtMin'],ab=D('1e-24'))
        close(max(vs,key=vs.get),row['AtMax'],ab=D('1e-24'))
        positions.append((lo,hi))
    e=events[rep,row['Factor']]
    supplied=[D(item['EffectiveA']) for item in e]
    assert supplied==sorted(set(supplied))
    for x in vs:close(min(supplied,key=lambda j:abs(x-j)),x,ab=D('1e-24'))
    for item,x in zip(e,supplied):
        exact=ratio(x/k,f,t)
        close(exact,item['SignedError'])
        gaps.append(abs(D(item['SignedError'])-exact))
    q=[D(j['EffectiveA']) for j in queries if j['Channel']==ch and l<=D(j['EffectiveA'])<=u]
    assert len(q)==int(row['Queries'])
    errors=[ratio(x/k,f,t)for x in q]
    close(min(errors),row['QueryMin'])
    close(max(errors),row['QueryMax'])
assert len(positions)==12
mini={D('.95'):one,D('1.05'):one}
rep={one:D(2)}
toy=[ratio(q,mini,rep) for q in [one/max(mini),one,one/min(mini)]]
assert toy[1]>abs(min(toy)) and max(toy[0],toy[-1])<0
print('Independent decimal check:',len(summary),'comparisons,',len(gaps),'event values, maximum absolute difference',max(gaps))
print('Two-range example:',*(format(v*100,'.8f')for v in toy))

extension=rows('results/envelopes/tail_intervals.csv')
tail_curves=rows('results/envelopes/tail_curves.csv')
assert len(extension)==12
ncase=nclose=nabove=ncross=ncheck=0
deltaerr=D(0)
for rec in extension:
    ch=rec['Channel']
    f=pool[ch]
    l,u=D(rec['Lower']),D(rec['Upper'])
    w=interval(f,k,l,u)
    knots=sorted(k/r for r,v0 in f.items() if abs(w.get(r,D(0))-v0)>v0*D('1e-38'))
    left=max((x for x in knots if x<=l),default=D(0))
    right=min((x for x in knots if x>=u),default=D('Infinity'))
    close(left,rec['ExactLower'],ab=D('1e-26'))
    if right.is_infinite():assert D(rec['ExactUpper']).is_infinite()
    else:close(right,rec['ExactUpper'],ab=D('1e-26'))
    assert not any(l<x<u for x in knots)
    assert sum(k/r>=u for r in f)==int(rec['LowRanges'])
    assert sum(k/r<=l for r in f)==int(rec['HighRanges'])
    signed=lambda x:ratio(x/k,f,w)
    xs=[D(t['EffectiveA']) for t in queries if t['Channel']==ch]
    errors=[signed(x)for x in xs]
    for dlt in (0,2,5,10):
        h=D(dlt)/100
        for key,lo,hi in [('Accepted',l,u),('Exact',left,right)]:
            n=sum(lo<=a*(one-h) and a*(one+h)<=hi for a in xs)
            assert n==int(rec[key+str(dlt)])
    assert len([x for x in xs if x<left])==int(rec['Below'])
    assert len([x for x in xs if x>right])==int(rec['Above'])
    if int(rec['Above'])>0:
        close(min(errors),rec['MinSignedQueryError'])
        close(xs[errors.index(min(errors))],rec['AtMin'],ab=D('1e-26'))
    assert D(rec['MaxExactError'])<D('1e-12')
    zero=D(0)
    if left:
        low=min(knots)
        close(low,rec['FirstHighKnee'],ab=D('1e-26'))
        hightop=max(x for x in knots if x<left)
        assert signed(low)>0 and signed(hightop)<0
        a1,b1=low,hightop
        for j in range(144):
            mid=(a1+b1)/2
            if signed(mid)>0:a1=mid
            else:b1=mid
        zero=(a1+b1)/2
        close(zero,rec['IsolatedEquality'],rel=D('4e-13'),ab=D('1e-26'))
        assert abs(signed(zero))<D('1e-40')
        ncross+=1
    else:
        assert D(rec['IsolatedEquality']).is_nan()
    for x,y0 in zip(xs,errors):
        if left<=x<=right:
            assert abs(y0)<D('1e-42')
            nclose+=1
        elif x>right:
            assert y0<0
            nabove+=1
        elif x<zero:assert y0>0
        elif x>zero:assert y0<0
        ncase+=1
    for sample in tail_curves:
        if sample['Channel']!=ch or D(sample['Factor'])!=D(rec['Factor']):continue
        a1=D(sample['EffectiveA'])
        v1=signed(a1)
        close(v1,sample['SignedError'])
        deltaerr=max(deltaerr,abs(v1-D(sample['SignedError'])))
        if int(sample['IsolatedEquality']):close(a1,zero,ab=D('1e-26'))
        ncheck+=1
assert ncase==864 and ncheck==len(tail_curves) and ncross==4
print('Exact tail intervals:',nclose,'of',ncase,'query and width combinations,',nabove,'above the upper boundary,',ncross,'isolated equalities,',ncheck,'curve points. Maximum absolute difference',deltaerr)

