"""Time-domain sufficient condition for lossless reuse of synchronized samples.
An influence box is constructed only from the two end designs."""
from prepare_six import sixsample
from response import *
def extrema(v):
 # First sample of each non-terminal plateau. Always keep the record endpoints.
 ix=np.flatnonzero(np.r_[True,v[1:]!=v[:-1]])
 keep=np.zeros(len(v),bool);keep[[0,-1]]=True
 if len(ix)>2:
  s=np.sign(np.diff(v[ix]))
  keep[ix[1:-1][s[:-1]!=s[1:]]]=True
 return keep
def keep_rows(v):
 return np.logical_or.reduce([extrema(x)for x in v.T])
def certify(delta,lo,hi):
 # Each row of lo and hi refers to one material location, with six components.
 c=(lo+hi)/2;h=(hi-lo)/2
 z=delta@c.T
 w=abs(delta)@(h+np.maximum(abs(lo),abs(hi))*64*np.finfo(float).eps).T
 v=np.where(z>w,1,np.where(z< -w,-1,0)).astype('int8')
 keep=np.ones((len(delta)+1,len(c)),dtype=bool)
 keep[1:-1,:]=(v[:-1]*v[1:]!=1)
 return keep
def check():
 from itertools import product
 rng=np.random.default_rng(8831)
 for n in [10,150,1105]:
  x=rng.standard_normal((n,6)).cumsum(axis=0)
  x[7]=x[6]
  c=rng.normal(size=(4,6));lim=abs(c)*rng.random((4,6))*.06
  l=c-lim;h=c+lim
  k=certify(np.diff(x,axis=0),l,h)
  for i in range(4):
   for v in [*product(*zip(l[i],h[i])),*(rng.uniform(l[i],h[i],size=(20,6)))]:
    z=x@v
    a,w=rainfall(z);b,p=rainfall(z[k[:,i]])
    assert np.array_equal(a,b) and np.array_equal(p,w)
 # The nine-sample construction contains an exact cancellation.
 ex=read(OUT/'order_example.csv')
 for ab in ['A','B']:
  v=ex[[ab+'_x',ab+'_y']].values
  q=v[:,0]-v[:,1];k=keep_rows(v);assert q[k].max()==0<q.max()
  z=np.array([[1.,-1.]])
  cert=certify(np.diff(v,axis=0),z,z).ravel()
  assert np.array_equal(rainfall(q)[1],rainfall(q[cert])[1])
 print('Passed 1,008 corner and interior direction checks and two constructed paths.')
def response0(v):
 r,n=rainfall(v);return float(np.dot(np.minimum((r/KNEE)**3,(r/KNEE)**5),n)/1e7),r,n
def go(pilot=False):
 mm=run_manifest()
 K=read(OUT/'six_positions.csv')
 k0,k1=[K[K.stage==n].sort_values('PairID').iloc[:,2:].values for n in (1,2)]
 field=list('Fx Fy Fz Mx My Mz'.split())
 m=read(OUT/'mid_positions.csv').sort_values('PairID')
 info=read(OUT/'paired_positions.csv').sort_values('PairID')
 assert np.array_equal(m.PairID,np.arange(1,49))
 assert np.max(abs((info.t0+info.t1)/2-m.thickness_m))<1e-11
 km=m[field].values
 lo=np.minimum(k0,k1);hi=np.maximum(k0,k1)
 L=lo-.1*(hi-lo);H=hi+.1*(hi-lo)
 yes=((km>=lo)&(km<=hi)).all(1);wide=((km>=L)&(km<=H)).all(1)
 assert np.all((~yes)|wide)
 print('Included positions',sum(yes),sum(wide),'all four',sum(yes.reshape(-1,4).all(1)),sum(wide.reshape(-1,4).all(1)))
 if pilot:mm=mm.iloc[[0,152,214,320]]
 rows=[];pairs=[];hist=[]
 tick=time.perf_counter()
 for seq,r in enumerate(mm.itertuples()):
  load=sixsample(r);N=len(load)
  dx=np.diff(load,axis=0)
  src=keep_rows(load);s0=load@k0.T;s1=load@k1.T;sm=load@km.T/1e6
  k=certify(dx,lo,hi);kw=certify(dx,L,H)
  assert not np.any(k&~kw)
  hist.append([r.run_id,N,src.sum(),k.any(1).sum(),kw.any(1).sum()])
  for start in range(0,48,4):
   sl=slice(start,start+4)
   join=k[:,sl].any(1);joinw=kw[:,sl].any(1)
   old=keep_rows(np.column_stack([s0[:,sl],s1[:,sl]]))
   vals=[]
   for j in range(start,start+4):
    y=sm[:,j]
    ref,r0,n0=response0(y)
    assert ref>0
    # Compare the two storage rules to direct counting at the new location.
    base=response0(y[src])[0];end=response0(y[old])[0]
    safe=y[join] if yes[j] else y
    new,r1,n1=response0(safe)
    fine,r2,n2=response0(y[joinw] if wide[j] else y)
    dk,r3,n3=response0(y[k[:,j]] if yes[j] else y)
    # The same projected samples are subselected, so exact floating ranges should match.
    for rg,nn in [(r1,n1),(r2,n2),(r3,n3)]:
     assert np.array_equal(rg,r0) and np.array_equal(nn,n0)
    equal=np.rint(np.linspace(0,N-1,int(k[:,j].sum()))).astype(int)
    assert len(np.unique(equal))==k[:,j].sum()
    uniform=response0(y[equal])[0]
    rows.append((r.run_id,j+1,yes[j],wide[j],N,k[:,j].sum(),kw[:,j].sum(),len(r0),ref,base,end,new,fine,uniform))
    vals.append([ref,base,end,new,fine])
   P=np.max(vals,axis=0)
   fails=not all(yes[sl]);miss=not all(wide[sl])
   pairs.append((r.run_id,info.Geometry.iloc[start],r.dlc,r.stratum_id,N,src.sum(),old.sum(),join.sum(),joinw.sum(),fails,miss,*P))
  if (seq+1)%40==0:print('Records',seq+1,'elapsed',round(time.perf_counter()-tick,1))
 col='id PairID Included Expanded N K Kw Ranges Truth RawTurns EndTurns Guard WideGuard UniformSingle'.split()
 cases=pd.DataFrame(rows,columns=col)
 groups=pd.DataFrame(pairs,columns='id Geometry dlc stratum N RawKept EndKept Kept WideKept Fallback WideFallback Truth RawTurns EndTurns Guard WideGuard'.split())
 rec=pd.DataFrame(hist,columns='id N RawKept Shared48 Expanded48'.split())
 for x in [cases,groups]:
  for y in ['RawTurns','EndTurns','Guard','WideGuard']:
   x[y+'Error']=x[y]/x.Truth-1
  assert x.GuardError.abs().max()<1e-9 and x.WideGuardError.abs().max()<1e-9
 cases['UniformError']=cases.UniformSingle/cases.Truth-1
 groups['High']=groups.groupby('Geometry').Truth.rank(method='first',ascending=False)<=86
 for c in ['RawKept','EndKept','Kept','WideKept']:
  print(c,'rows',groups[c].sum()/groups.N.sum())
 print('Pointwise',cases.K.sum()/cases.N.sum(),'48 at once',rec.Shared48.sum()/rec.N.sum())
 for c in ['RawTurnsError','EndTurnsError','GuardError','WideGuardError']:
  er=groups[c].abs()
  print(c,er.median(),(er>.01).sum(),(er>.05).sum(),er.max())
 if pilot:return
 assert len(groups)==4104 and len(cases)==16416
 write('sample_points.csv',cases);write('sample_groups.csv',groups);write('sample_records.csv',rec)
if __name__=='__main__':check();go('--pilot' in sys.argv)
