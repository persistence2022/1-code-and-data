from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations,product
from fractions import Fraction as F
from math import gcd, comb
import csv,sys
root=Path(sys.argv[1])
out=root/'results/envelopes'
def data(name):
    with (out/name).open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def rank(it):
    pivots={}
    for row in it:
        x=list(row)
        while True:
            i=next((i for i,z in enumerate(x) if z),None)
            if i is None:break
            g=gcd(*x)
            if g>1:x=[v//g for v in x]
            if i not in pivots:pivots[i]=x;break
            p=pivots[i]
            x=[a*p[i]-b*x[i] for a,b in zip(x,p)]
    return len(pivots)
def ranks(r,g,bands):
    n=len(r);assert len(g)==n
    M=[[1]*n]+[[x**p for x in r]for p in (3,5)]
    for j in range(bands+1):
        for p in (3,5):
            M.append([x**p if k>j else 0 for x,k in zip(r,g)])
    A=[[int(i==j) for j in range(n)] for i,k in enumerate(g) if 1<=k<=bands]
    A.append([x**3 if j==0 else 0 for x,j in zip(r,g)])
    A.append([x**5 if j==bands+1 else 0 for x,j in zip(r,g)])
    a=rank(M);b=rank(M+A)
    cells=[g.count(k)for k in range(bands+2)]
    residual=[max(0,h-2)for h in cells]
    free=max(0,sum(residual[1:-1])-int(residual[0]+residual[-1]==0))
    assert a==n-max(0,sum(residual)-1)
    assert b-a==free
    return a,b-a,cells
def key(x):return x['Channel'],x['Design'],int(x['Added'])
a=defaultdict(list);W=defaultdict(list)
for p in data('placements.csv'):a[key(p)].append(p)
for p in data('calibration_weights.csv'):W[key(p)].append(p)
def damage(n,r,x):
    return sum(v*min((t*x)**5,(t*x)**3) for v,t in zip(n,r))
for row in data('calibration.csv'):
    k=key(row);sizes=[int(z['CrossingsToNext']) for z in a[k][:-1]]
    inputs=[t['Coefficient'] for t in a[k]]
    r=[int(v['Range'])for v in W[k]]
    vals=[[F(x)for x in inputs],[F(float(x))for x in inputs]]
    bins=[]
    for vec in vals:
        groups=[]
        for t in r:
            f=[(x*t)**3 for x in vec]
            assert 18225 not in f
            groups.append(sum(y<18225 for y in f))
        bins.append(groups)
    assert bins[0]==bins[1]
    init,missing,ct=ranks(r,bins[0],len(sizes))
    assert sizes==ct[1:-1] and init==int(row['ConstraintRank']) and missing==int(row['Unresolved'])
    n=[float(v['Original']) for v in W[k]]
    w=[float(v['Adjusted']) for v in W[k]]
    points=[1/t for t,b in zip(r,bins[0])if 1<=b<=len(sizes)]
    points+= [float(x)/18225**(1/3) for x in vals[0]]
    peak=max(abs(damage(w,r,q)/damage(n,r,q)-1) for q in points)
    assert abs(peak-float(row['MaxError']))<3e-14
    if k[1]=='Crossings':assert missing==max(0,17-2*k[2])
    if k[2]==9:assert missing=={'Crossings':0,'Linear':9,'Log':11}[k[1]]
assert len(a)==len(W)==31
num=0
for sizes in product(range(5),repeat=5):
    g=[k for k,m in enumerate(sizes)for _ in range(m)]
    if g:
        ranks(list(range(len(g),0,-1)),g,3);num+=1
tab=Counter()
for n in range(19):
    for cuts in combinations(range(1,19),n):
        v=(0,*cuts,19)
        tab[n,sum(max(0,j-i-2)for i,j in zip(v,v[1:]))]+=1
    assert sum(f for (m,d),f in tab.items() if m==n)==comb(18,n)
    assert min(d for m,d in tab if m==n)==max(0,17-2*n)
assert sum(tab.values())==2**18 and tab[9,0]==10 and num==3124
with (out/'gap_patterns.csv').open('w',encoding='utf8',newline='')as fp:
    w=csv.writer(fp);w.writerow(['Cuts','Unresolved','Patterns','Total'])
    for (n,d),f in sorted(tab.items()):w.writerow([n,d,f,comb(18,n)])
print('Exact ranks:',len(W),'calibration designs and',num,'synthetic supports. Gap subsets:',sum(tab.values()),'with nine cuts:',comb(18,9),'sufficient:',tab[9,0])
