from response import *
from collections import defaultdict
class Batch:
 def __init__(self,cells):
  self.c=cells
  rr=[];prefix=[];suffix=[];offset=[];self.q=len(cells)
  for h,(r,n) in enumerate(cells):
   assert r.min()>0 and np.max(abs(np.log(r)))<43
   rr.append(np.r_[100*h+np.log(r),100*h+49])
   prefix.append(np.r_[0,np.cumsum(n*r**5)]/1e7)
   suffix.append(np.r_[np.cumsum((n*r**3)[::-1])[::-1],0]/1e7)
  self.r=np.concatenate(rr)
  assert (np.diff(self.r)>=0).all()
  self.p=np.concatenate(prefix);self.s=np.concatenate(suffix);self.off=np.arange(self.q)*100.
 def __call__(self,x):
  x=np.asarray(x);assert np.max(abs(np.log(x)))<43
  i=np.searchsorted(self.r,self.off-np.log(x),side='left')
  return x**5*self.p[i]+x**3*self.s[i]
 def straight(self,idx,x):
  rg,w=self.c[idx]
  return np.dot(np.minimum((rg*x)**3,(rg*x)**5),w)/1e7
def opt(idx,b,y):
 def loss(x):return b(x)[idx]/y[idx]-1
 def balance(x):
  er=loss(x)
  return er.min()+er.max()
 l=.25;u=4.
 while balance(l)>0:l=l/2
 while balance(u)<0:u=u*2
 for k in range(65):
  c=.5*(l+u)
  if balance(c)<0:l=c
  else:u=c
 a=(l+u)/2;er=loss(a)
 ii=idx[er.argmin()];jj=idx[er.argmax()]
 under=1-b.straight(ii,a)/y[ii]
 over=b.straight(jj,a)/y[jj]-1
 assert abs(under-over)<2e-10 and np.max(np.abs(er))<=max(under,over)+2e-11
 # For every smaller multiplier the first witness is at least as far below the target.
 # For every larger multiplier the second witness is at least as far above the target.
 return dict(OptimalRatio=a,BestWorstError=max(under,over),LowerWitness=int(ii+1),UpperWitness=int(jj+1),NegativeGap=under,PositiveGap=over,MedianAtOpt=np.median(np.abs(er)),Q90AtOpt=np.quantile(np.abs(er),.90))
def spec(s):
 r,n=rainfall(s)
 return r/KNEE,n
def check():
 rng=np.random.default_rng(214)
 v=[spec(rng.normal(size=217)*rng.uniform(.3,23))for k in range(13)]
 b=Batch(v)
 aa=[.2,.7,1.,1.3,2.1]
 for a in aa:assert np.max(abs(b(a)/[b.straight(j,a) for j in range(len(v))]-1))<1e-12
 o=opt(np.arange(len(v)),b,b(1.3));assert abs(o['OptimalRatio']-1.3)<1e-12 and o['BestWorstError']<1e-12
 p=Batch([v[0],v[0]]);z=opt(np.arange(2),p,np.array([1.,2.])*p(1.0))
 assert abs(z['BestWorstError']-1/3)<1e-12
 print('Direct sums, proportional test and analytic 1/3 example passed.')

if __name__=='__main__':check()
