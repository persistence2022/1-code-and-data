from paired_effect import *
from prepare_six import sixsample
NAMES=['Driver','Diagonal','Covariance','Projected']
def describe(df):
 rows=[]
 for method,z in df.groupby('Method',sort=False):
  groups={'all':z,'top_quarter':z[z.High],'normal_operation':z[z.dlc=='1.2'],'N':z[z.Topology=='N'],'X3':z[z.Topology=='X3']}
  for sub,subgroup in z.groupby('Geometry'):
   groups['all_'+sub]=subgroup;groups['top_'+sub]=subgroup[subgroup.High]
  for key,dd in groups.items():
   if len(dd)==0:continue
   loss=dd.Shortfall;pe=dd.PeakError.abs()
   rows.append((method,key,len(dd),dd.Geometry.nunique(),dd.id.nunique(),sum(dd.Selected!=dd.Critical),sum(loss>.01),sum(loss>.05),sum(loss>.10),loss.max(),dd.loc[loss>.05,'Geometry'].nunique(),dd.loc[loss>.05,'id'].nunique(),pe.median(),pe.quantile(.9),sum(pe>.05),sum(pe>.10),pe.max(),int((dd.PeakError < -.05).sum())))
 return pd.DataFrame(rows,columns='Method Subset Cases Designs Records Different Above01 Above05 Above10 MaxShortfall Designs05 Records05 MedianPeakError Q90PeakError PeakAbove05 PeakAbove10 MaxPeakError PeakBelowMinus05'.split())
def analyse_rank(pilot=False):
 am=run_manifest();K=read(OUT/'six_positions.csv');pts=read(OUT/'paired_positions.csv')
 sets=read(OUT/'six_damages.csv').set_index(['id','PairID'])
 assert sets.index.is_unique
 assert len(K)==96 and pts.PairID.to_list()==list(range(1,49))
 for dr,i in enumerate(range(0,48,4)):
  assert pts.Geometry.iloc[i:i+4].nunique()==1 and len(pts.iloc[i:i+4][['Group','Channel']].drop_duplicates())==4
 k0,k1=[K.loc[K.stage==i].sort_values('PairID').iloc[:,2:].to_numpy()*1e-6 for i in [1,2]]
 fixed=read(OUT/'six_effect.csv').query('Subset=="all"').sort_values('PairID').RatioDriver.values
 body=[];sums=[]
 if pilot:am=am.iloc[[0,214,221,328]]
 for h in am.itertuples():
  u=sixsample(h)
  v=u-u.mean(axis=0)
  cov=v.T@v/len(v)
  def sd(k,t):return np.sqrt(((k@t)*k).sum(1))
  dg=np.diag(np.diag(cov))
  d=sd(k1,dg)/sd(k0,dg);c=sd(k1,cov)/sd(k0,cov)
  assert np.all(d>0) and np.all(c>0)
  pmat=np.zeros((48,5))
  prev=sets.loc[h.run_id].sort_index()
  assert np.array_equal(prev.index,np.arange(1,49))
  for i in range(48):
   a=u@k0[i]; b=u@k1[i]
   assert abs(np.std(b)/np.std(a)/c[i]-1)<1e-11
   o0,n0=spec(a); o1,n1=spec(b)
   rc,nc,it,err=thin(o1,n1,1,1.3)
   z=curve(o0,n0,[fixed[i],d[i],c[i]])
   gt=curve(o1,n1,[1])[0];alt=curve(rc,nc,[1])[0]
   pmat[i]=[*z,alt,gt]
   body.append((h.run_id,i+1,d[i],c[i],*pmat[i]))
  assert np.max(np.abs(pmat[:,0]/prev.predicted-1))<2e-10
  assert np.max(np.abs(pmat[:,4]/prev.target-1))<2e-10
  assert np.max(np.abs(pmat[:,3]/pmat[:,4]-1))<2e-10
  for b in range(0,48,4):
   est=pmat[b:b+4]
   ind=est.argmax(axis=0);base=ind[-1]
   gt=est[base,-1]
   second=np.sort(est[:,-1])[-2]
   for j,q in enumerate(NAMES):
    kk=ind[j];sel=est[kk,-1];z=est[kk,j]
    sums.append((h.run_id,h.dlc,h.stratum_id,pts.Geometry.iloc[b],pts.Topology.iloc[b],q,base+1+b,kk+1+b,gt,sel,z,1-sel/gt,z/gt-1,1-second/gt))
  if h.run_id%60==0:print('Record',h.run_id)
 nodes=pd.DataFrame(body,columns='id PairID DiagRatio CovRatio Driver Diagonal Covariance Projected Truth'.split())
 df=pd.DataFrame(sums,columns='id dlc stratum Geometry Topology Method Critical Selected Peak SelectedTrue PredictedPeak Shortfall PeakError Margin'.split())
 df['High']=df.groupby(['Method','Geometry']).Peak.rank(method='first',ascending=False)<=86
 assert df.Margin.min()>1e-11 and (df[df.Method=='Projected'].Shortfall==0).all()
 tab=describe(df)
 print(tab[tab.Subset.isin(['all','top_quarter'])].round(5).to_string(index=False))
 if not pilot:
  assert len(df)==4*12*342 and df.High.sum()==4*12*86
  write('rank_points.csv',nodes);write('ranks.csv',df);write('rank_summary.csv',tab)
if __name__=='__main__':analyse_rank('--pilot' in sys.argv)
