from ranking import *
def get(name):return read(OUT/(name+'.csv'))
def features(pilot=False):
 am=run_manifest();kk=get('six_positions')
 k0,k1=[kk[kk.stage==n].sort_values('PairID').iloc[:,2:].to_numpy()*1e-6 for n in (1,2)]
 rank=get('ranks').query("Method=='Covariance'").copy()
 pts=get('rank_points').set_index(['id','PairID'])
 if pilot:am=am.iloc[[0,170,202,214,330]]
 M=[];score=[];diff=0
 for rec in am.itertuples():
  t=sixsample(rec);u=t-t.mean(0);C=(u.T@u)/len(t)
  var=lambda k:np.sum((k@C)*k,axis=1)
  ratio=np.sqrt(var(k1)/var(k0))
  cross=np.sum((k1@C)*k0,axis=1)
  rho=cross/np.sqrt(var(k1)*var(k0))
  assert np.max(abs(rho))<=1+1e-13
  korth=k1-(np.sign(rho)*ratio)[:,None]*k0
  defect=np.sqrt(var(korth)/var(k1))
  assert np.allclose(defect**2,2*(1-abs(rho)),atol=1e-13,rtol=1e-9)
  A=u@k0.T;B=u@k1.T
  direct=np.sqrt(np.sum((B-A*(np.sign(rho)*ratio))**2,axis=0)/np.sum(B**2,axis=0))
  diff=max(diff,float(np.max(abs(direct-defect))))
  assert diff<2e-11
  for row in rank[rank.id==rec.run_id].itertuples():
   j=row.Critical-1; jj=row.Selected-1;b=4*(j//4);assert b<=jj<b+4
   v=pts.loc[(rec.run_id,j+1)]
   r0,n0=spec(t@k0[j]);r0=r0*ratio[j];r1,n1=spec(t@k1[j])
   def terms(r,n):
    five=n@r**5;three=n@r**3
    original=n@np.minimum(r**5,r**3)
    return original,three,five,original/three,float(max(r)),sum(n[r>=1])
   x,b3,b5,fb,m0,q0=terms(r0,n0);y,a3,a5,fa,m1,q1=terms(r1,n1)
   assert max(abs(x/1e7/v.Covariance-1),abs(y/1e7/v.Truth-1))<1e-10
   assert abs(np.log(x/y)-np.log(b3/a3)-np.log(fb/fa))<1e-12
   M.append((rec.run_id,row.Geometry,row.dlc,row.High,j+1,jj+1,v.Truth,row.PeakError,x/y-1,b3/a3-1,b5/a5-1,np.log(b3/a3),np.log(fb/fa),m0,m1,q0,q1))
   score.append((rec.run_id,row.Geometry,defect[b:b+4].max(),defect[jj],abs(np.log(ratio[jj])),rho[jj],ratio[jj]))
  if rec.run_id%100==0:print('Screen scores',rec.run_id)
 branches=pd.DataFrame(M,columns='id Geometry dlc High Critical Selected Peak PeakError ActualPointError PureCubicError PureFifthError LogCubic LogCorrection HattedMaxRange MaxRange HattedHighCount HighCount'.split())
 scores=pd.DataFrame(score,columns='id Geometry MaxDefect SelectedDefect ScaleChange SelectedRho SelectedRatio'.split())
 print('Waveform error in RMS identity',diff)
 if not pilot:
  write('branch_diagnostics.csv',branches)

  return rank.merge(scores,on=['id','Geometry'],how='inner',validate='one_to_one')

if __name__=='__main__':features()
