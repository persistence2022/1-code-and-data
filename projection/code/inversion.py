from common import *
def damage(z,n,a):
 a=np.atleast_1d(a)
 mat=a[:,None]*z
 return np.minimum(mat**5,mat**3)@n/1.e7
def inversion():
 cf=read(R/'core/spectra.csv')
 g=cf[cf.Channel=='Mz']
 z=g.Range.values/(1e6*KNEE);n=g.Count.values
 assert len(n)>0 and len(n)==len(z) and np.all(n>0)
 q=read(R/'diagnostics/interval_decision_queries.csv');q=q[q.RepID=='Mz_Pooled'].copy()
 lo,hi=0.,100.
 for j in range(85):
  mid=.5*(lo+hi)
  if damage(z,n,mid)[0]<1:lo=mid
  else:hi=mid
 ac=(lo+hi)/2
 verify=read(R/'diagnostics/decisions.csv');assert abs(verify[verify.RepID=='Mz_Pooled'].ThresholdCoefficient.iloc[0]*1e6-ac)<1e-10
 q['Critical_MPa_per_MNm']=ac
 q['ClassByInverse']=np.where(q.Upper*1e6<ac,0,np.where(q.Lower*1e6>=ac,2,1))
 assert len(q)==191 and np.all(q.ClassByInverse==q.TruthClass)
 assert np.max(abs(damage(z,n,q.Upper.to_numpy()*1e6)/q.RefUpper-1))<1e-12
 assert np.max(abs(damage(z,n,q.Lower.to_numpy()*1e6)/q.RefLower-1))<1e-12
 write('threshold_shortcut.csv',q)
if __name__=='__main__':inversion()
