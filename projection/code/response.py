from common import *
sys.path.insert(0,str(S/'code/archive'))
from verify_archive_python import rainfall
FA=np.array([1.,1.3])
def curve(rv,n,alpha):
 q=np.asarray(alpha).reshape(-1,1)*rv
 return (np.where(q<1,q**5,q**3)@n)/1e7
def index_curve(rv,n,x):
 x=np.asarray(x)
 ix=np.searchsorted(rv,1/x,'left')
 lo=np.r_[0.,np.cumsum(n*rv**5)]
 hi=np.r_[np.cumsum((n*rv**3)[::-1])[::-1],0.]
 return (x**5*lo[ix]+x**3*hi[ix])/1e7
def thin(rv,n,x0,x1):
 # rv is the full range scaled to equal unity at the fatigue knee for x=1.
 lo=rv<=1/x1;hi=rv>=1/x0;it=~(lo|hi)
 def ends(mask,p):
  ranges=rv[mask];weights=n[mask]
  if len(ranges)<=2:return ranges,weights
  r=ranges/ranges[-1];u=r**p
  wh=np.dot(weights,u-u[0])/(1-u[0])
  wl=np.dot(weights,1-u)/(1-u[0])
  return ranges[[0,-1]],np.array([wl,wh])
 left=ends(lo,5);right=ends(hi,3)
 rc=np.r_[left[0],rv[it],right[0]];nc=np.r_[left[1],n[it],right[1]]
 assert abs(n.sum()-nc.sum())<2e-10*max(n.sum(),1) and nc.min()>=0
 knots=np.r_[x0,1/rv[it],x1]
 before=index_curve(rv,n,knots);after=index_curve(rc,nc,knots)
 e=np.max(np.abs(after/before-1))
 assert e<3e-10 and np.max(abs(curve(rv,n,[x0,x1])/before[[0,-1]]-1))<2e-10
 return rc,nc,it,e
def fitstats(rv,n):
 g=rv**3*np.minimum(1,rv**2)
 share=g[rv<1]@n[rv<1]/(g@n)
 D=curve(rv,n,FA)
 return D[0],D[1],share,1-D[0]*1.3**3/D[1],D[0]*1.3**5/D[1]-1
def ratio_gap(a,b):return np.abs(a-b)/(a+b)
def sanity():
 x=np.array([0.,2.,-1.,4.,0.,1.,-2.,0.])
 r,n=rainfall(x);tr,tn=rainfall(x[::-1]);assert np.array_equal(r,tr)and np.array_equal(n,tn)
 assert np.array_equal(rainfall(-x)[0],r)
 rng=np.random.default_rng(884);err=[]
 for intervals in ([.03,.1],[.2,1.7],[1.,1.3],[3.1,4.2]):
  for npts in [1,2,5,17,31,108]:
   v=np.unique(np.r_[np.exp(rng.uniform(-6,6,npts)),1/np.asarray(intervals)]);n=rng.integers(1,10,len(v))*.5
   rc,nc,it,e=thin(v,n,*intervals)
   xx=np.geomspace(*intervals,117)
   err.append(np.max(abs(curve(rc,nc,xx)/curve(v,n,xx)-1)))
 assert max(err)<1e-12
 print('Boundary and grid checks',len(err),max(err))

if __name__=='__main__':sanity()
