from paired_effect import *
from prepare_six import sixsample
def cube(pilot=False):
 meta=json.loads((OUT/'actions.json').read_text('utf8'))
 assert meta['cache']==sha(TMP/'actions.f64')
 am=run_manifest()
 cp=read((TMP if pilot else OUT)/'six_positions.csv')
 pts=read(OUT/'paired_positions.csv')
 pts=pts[pts.PairID.isin(cp.PairID)]
 if pilot:am=am.iloc[:10]
 else:assert len(pts)==48
 rid=list(am.itertuples())
 check=[]
 for r in rid:
  v=sixsample(r)
  for i in [0,4,5]:
   r1,n1=rainfall(v[:,i]);r2,n2=rainfall(v[::-1,i])
   assert np.array_equal(r1,r2) and np.array_equal(n1,n2)
   check.append((r.run_id,i+1,len(r1),n1.sum(),True))
 full=[];res=[]
 for point in pts.itertuples():
  key=point.PairID
  c=cp[cp.PairID==key].sort_values('stage')
  assert c.stage.tolist()==[1,2]
  k0,k1=(c[['Fx','Fy','Fz','Mx','My','Mz']].to_numpy())*1e-6
  ix=4 if point.Channel=='My' else 5
  dom=abs(k1[ix]/k0[ix]);old=[];lines=[];ds=[]
  for j,r in enumerate(rid):
   raw=sixsample(r)
   u=raw@k0; v=raw*k1
   tor=v[:,5];bend=v[:,0]+v[:,4]
   etc=v[:,1]+v[:,2]+v[:,3]
   q1=etc+bend+tor; q2=etc+bend+tor[::-1];q3=etc+bend[::-1]+tor
   q4=etc-bend+tor
   su=spec(u);r1,n1=spec(q1);old.append(su)
   d0=curve(*su,FA[:1])[0]
   d1=curve(r1,n1,FA);ds.append(d1[0])
   alt=np.array([curve(*spec(z),FA) for z in (q2,q3,q4)])
   if j%40==0:
    v1=curve(*spec(raw@k1),FA);assert np.max(abs(d1/v1-1))<1e-10
   rc,nc,it,gap=thin(r1,n1,1,1.3)
   lines.append((key,r.run_id,r.dlc,r.stratum_id,d0,*d1,*alt[:,0],*ratio_gap(alt,d1)[:,0],*ratio_gap(alt,d1)[:,1],len(r1),it.sum(),len(rc),gap))
  df=pd.DataFrame(lines,columns='PairID id dlc stratum base target target130 revz revxy flipxy Lz Lxy Lflip Lz130 Lxy130 Lflip130 full_ranges inside retained exact_peak_error'.split())
  T=np.array(ds);B=Batch(old);err=B(dom)/T-1
  assert max(abs(B(1.)/df.base-1))<2e-10
  ix_all=np.arange(len(rid));nq=math.ceil(len(T)/4)
  subsets={'all':ix_all,'top_quarter':np.argsort(-T,kind='stable')[:nq],'normal_operation':np.flatnonzero(am.dlc.values=='1.2')}
  df['predicted']=B(dom);df['driver_error']=err
  df['top_quarter']=df.index.isin(subsets['top_quarter'])
  df['sign_wrong']=(df.target-df.base)*(dom-1)<0
  df['relative_change']=df.target/df.base-1
  df['predicted_change']=df.predicted/df.base-1
  for label,ix in subsets.items():
   solution=opt(ix,B,T);z=df.iloc[ix]
   if label=='all':
    assert solution['BestWorstError']<=np.max(abs(err))+1e-10
    df['fit']=B(solution['OptimalRatio'])
   row=dict(PairID=key,Geometry=point.Geometry,Topology=point.Topology,Group=point.Group,Axis=point.Channel,RatioDriver=dom,Subset=label,N=len(ix),**solution,MedianDriver=np.median(abs(err[ix])),MaxDriver=max(abs(err[ix])),Lz=z.Lz.median(),Lxy=z.Lxy.median(),Lflip=z.Lflip.median(),Opposite=int(z.sign_wrong.sum()))
   for val in [1,5,10]:
    row['OppositeActual'+str(val)]=int((z.sign_wrong&(z.relative_change.abs()>=val/100)).sum())
    row['OppositeBoth'+str(val)]=int((z.sign_wrong&(z.relative_change.abs()>=val/100)&(z.predicted_change.abs()>=val/100)).sum())
   res.append(row)
  full.append(df)
  if key%8==0:print('Position',key)
 out=pd.DataFrame(res)
 print(out.groupby('Subset')[['BestWorstError','MedianDriver','MaxDriver','Lz','Lxy','Lflip']].median().to_string())
 print(out.groupby('Subset')[['Opposite','OppositeActual5','OppositeBoth5']].sum().to_string())
 s=TMP if pilot else OUT
 for name,tab in [('six_effect',out),('six_damages',pd.concat(full)),('six_marginals',pd.DataFrame(check,columns='id Channel_index ranges count equal'.split()))]:
  tab.to_csv(s/(name+'.csv'),index=False,float_format='%.17g',encoding='utf-8-sig')
if __name__=='__main__':cube('--pilot' in sys.argv)
