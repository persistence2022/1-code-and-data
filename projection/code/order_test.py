"""Combinatorial loss of response cycles under marginal reversal storage."""
from common import *
from collections import Counter
from response import rainfall,curve
def reversal(u):
 x=np.diff(u)
 assert np.all(x!=0)
 i=np.r_[0,np.flatnonzero(np.sign(x[:-1])!=np.sign(x[1:]))+1,len(u)-1]
 return tuple(zip(i,u[i]))
def seq(k,taper=False):
 # Every block shares the preceding zero and ends with one high, then zero sample.
 # Integer coordinates throughout; divide by 2*k for the dimensionless display scale.
 h=np.array([k+j if taper else 2*k for j in range(1,k+1)],dtype=np.int64)
 baseline=4*k*np.array([i for i in range(1,k+2)]+[0],dtype=np.int64)
 def make(m):
  y=np.tile(baseline,(k,1));x=y.copy()
  x[:,:k]+=m*h[np.newaxis,:]
  return np.c_[np.r_[0,x.ravel()],np.r_[0,y.ravel()]]
 same=np.zeros((k,k),dtype=np.int64);same[0,:]=1
 return make(same),make(np.eye(k,dtype=np.int64)),h
def calculation():
 # This family uses v=(1,1), w=(1,-1), h=(1,0).
 # All directions have v_j(v) nonzero and 2 |v_j(v)| > |v_j(h)|.
 vs=np.array([[1,0],[0,1],[1,1],[1,-2],[-1,2],[-1,-3],[2,1],[2,-5],[3,-1],[1,8],[-3,1],[4,-7]],dtype=np.int64)
 assert np.all(2*abs(vs.sum(axis=1))>abs(vs[:,0]))
 result=[];samp=[];w=np.array([1,-1],dtype=np.int64);gap=0
 for k in [2,3,4,8,16,32,64,100]:
  for fi,kind in enumerate(['level','rising']):
   A,B,h=seq(k,bool(fi))
   assert len(A)==len(B)==(k+1)**2
   assert Counter(map(tuple,A))==Counter(map(tuple,B))
   assert np.array_equal(A.T@A,B.T@B)
   for v in vs:
    u,z=A@v,B@v
    assert reversal(u)==reversal(z)
    r,n=rainfall(u);s,t=rainfall(z)
    assert np.array_equal(r,s) and np.array_equal(n,t) and len(r)==1 and n[0]==k
   a=A@w;b=B@w
   r,n=rainfall(a);s,t=rainfall(b)
   assert len(r)==1 and r[0]==2*k and n[0]==1 and t.sum()==k
   assert np.array_equal(np.repeat(s,t.astype(int)),h)
   rs=[.25,.8,1.,1.3,4.]
   for scale in rs:
    da=curve(r/(2*k),n,[scale])[0]*1e7
    db=curve(s/(2*k),t,[scale])[0]*1e7
    calc=lambda x:min(x**3,x**5)
    ref=sum(calc(scale*float(v)/(2*k))for v in h)/calc(scale)
    err=abs(db/da/ref-1);gap=max(gap,err)
    assert err<1e-12 and (fi or abs(ref-k)<1e-12)
    result.append((k,kind,len(A),len(vs),scale,da,db,db/da,abs(db-da)/(db+da)))
   if k==2 and not fi:
    for i,(l0,l1)in enumerate(zip(A,B)):samp.append((i,*l0/4,*l1/4,a[i]/4,b[i]/4))
 write('order_example.csv',pd.DataFrame(samp,columns='sample A_x A_y B_x B_y A_target B_target'.split()))
 write('order_counterexample.csv',pd.DataFrame(result,columns='blocks profile samples directions scale A_normalized B_normalized ratio pair_bound'.split()))
 print('PASS. 16 history pairs and 12 projections. 80 damage comparisons. Maximum relative gap',gap)
if __name__=='__main__':calculation()
