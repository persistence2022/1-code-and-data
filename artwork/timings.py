from engine import *
base='results/efficiency/'
names=['PooledDense','FullPrefix','DomainDensePooled','DomainDensePrefix','DomainIndexPooled','DomainIndexPrefix','DomainMomentDensePooled']
tags=['Full sum (S)','Full index (I)','Nodes + S','Nodes + I','Index + S','Index + I','Moments + S']
colors=[slate,purple,green,green,blue,blue,rose];marks=['o','d','s','h','>','^','v'];faces=colors.copy()
tagshort=['S','I','Nodes + S','Nodes + I','Index + S','Index + I','Moments + S']
def keyed(k,full=False):
 return ((tags if full else tagshort)[k],colors[k],marks[k],'point',faces[k],None,2.3)
@lru_cache(None)
def recheck(base=base):
 raw=[];summ=[]
 for name in ('construction','query'):
  p=csv(base+name+'_timings');s=csv(base+name+'_timing_summary')
  cols=['Channel','Method']+(['Workload','QueryCount','OutsideFraction']if name=='query'else [])
  assert len(p)==(294 if name=='construction'else 4998)
  assert np.all(p.groupby(cols).Repetition.nunique()==21)
  o=p.groupby(cols).Seconds.quantile([.1,.5,.9],interpolation='linear').unstack().reset_index()
  t=s.merge(o,on=cols,validate='1:1')
  assert len(t)==len(s)
  np.testing.assert_allclose(t[[.1,.5,.9]],t[['P10Seconds','MedianSeconds','P90Seconds']],rtol=1.e-11)
  raw.append(p);summ.append(s)
 p,q=raw;b=p.groupby(['Method','Repetition']).Seconds.sum().unstack()
 h=q[q.Workload=='known_geometry'].groupby(['Method','Repetition']).Seconds.sum().unstack()
 v=csv(base+'known_144_query_summary').set_index('Method').loc[names]
 p=csv(base+'paired_primary_contrasts')
 np.testing.assert_allclose(v[['QueryP10Seconds','QueryMedianSeconds','QueryP90Seconds']].to_numpy(),h.loc[names].quantile([.1,.5,.9],axis=1).T.to_numpy(),rtol=1e-12)
 np.testing.assert_allclose(v.BuildPlusOneBatchMedianSeconds,(h+b).median(axis=1).loc[names],rtol=1e-12)
 np.testing.assert_allclose(csv('results/efficiency/payload').groupby('Method')[['CoreBytes','ResidentBytes']].sum().loc[names],v[['CoreBytes','ResidentBytes']])
 np.testing.assert_allclose(v[['BuildPlusOneBatchP10Seconds','BuildPlusOneBatchP90Seconds']],(h+b).loc[names].quantile([.1,.9],axis=1).T,rtol=1e-12)
 for k in p.itertuples():
  np.testing.assert_allclose((h.loc[k.Baseline]/h.loc[k.Optimized]).quantile([.1,.5,.9]),[k.P10,k.MedianPairedRatio,k.P90],rtol=1e-12)
 print('Timing check OK. Maximum observed relative error',q.MaxRelError.max())
 return summ[0],summ[1],v,p
def S07():
 f=Fig('S07',523);rows=[0,169,346,523];con,bench,g,p=recheck()
 f.source={'ab':base+'construction_timings.csv and construction_timing_summary.csv','c–f':base+'query_timings.csv and query_timing_summary.csv'}
 for j,ch in enumerate(['My','Mz']):
  a=panelaxis(f,1+j,rows,(2.55,86),(.5,7.5),lx=True,offset=(75,21,8,35))
  a.frame([3,5,10,20,40,80],range(1,8),'Construction time (μs)','',ytl=tags[::-1],gx=True,gy=True,minorx=True,ty=9.7)
  v=con[con.Channel==ch].set_index('Method')
  for k,key in enumerate(names):
   r=v.loc[key];y=7-k;c=colors[k]
   xlo,xmid,xhi=r[['P10Seconds','MedianSeconds','P90Seconds']].to_numpy()*1e6
   assert xlo>2.55 and xhi<86
   np.testing.assert_allclose(xmid,1000*xy('S07',1+j,12-2*k)[0][0],rtol=1.e-12)
   a.err(y,xlo,xhi,c,2.72,1.04,True)
   a.dots([xmid],[y],c,marks[k],2.18,faces[k],1.03)
  hdr(a,[keytext(channels[j],channel[j]),('Median',ink,'o','point',paper),('10th–90th percentiles',slate,None,'whisker')],sz=9.85,gap=14)
 for i in range(3,7):
  j=(i-1)%2;ch=['My','Mz'][j];small=i<5
  a=panelaxis(f,i,rows,(.5,4.5),(.0045,10)if small else(.08,9),ly=True,offset=(38,37,8,33))
  for k in (0,2):a.vspan(k+.5,k+1.5,verylight)
  xt=[1,16,128,1024]if small else [0,25,50,100]
  a.frame(range(1,5),[.01,.1,1,10] if small else [.1,.2,.5,1,2,5],'Queries per batch'if small else 'Queries outside interval (%)','Batch time (ms)',xtl=['1','16','128','1 024']if small else list(map(str,xt)),yto=31,minory=True)
  hdr(a,[keytext(channels[j],channel[j])]+[keyed(k)for k in [0,1,2,3]],sz=9.6,gap=10.5)
  hdr(a,[keyed(k)for k in [4,5,6]],dy=21,sz=9.6,gap=10.5)
  for k,key in enumerate(names):
   v=bench[(bench.Method==key)&(bench.Channel==ch)&(bench.Workload=='synthetic')]
   v=v[v.OutsideFraction==0].sort_values('QueryCount')if small else v[v.QueryCount==1024].sort_values('OutsideFraction')
   assert list(v.QueryCount if small else v.OutsideFraction*100)==xt
   x=np.arange(1,5)+(k-3)*.122
   lo,mid,hi=v[['P10Seconds','MedianSeconds','P90Seconds']].to_numpy().T*1000
   np.testing.assert_allclose(mid,xy('S07',i,6-k)[1],rtol=1.e-11)
   assert np.all(lo>a.yl[0])and np.all(hi<a.yl[1])
   c=colors[k];a.err(x,lo,hi,c,2.44,.83)
   a.dots(x,mid,c,marks[k],1.88,faces[k],.93)
 f.save()

def S08():
 f=Fig('S08',375);rows=[0,198,375]
 f.source={'abd':base+' and repeat/ in the same folder. Use construction_timings.csv, query_timings.csv, known_144_query_summary.csv and paired_primary_contrasts.csv.','c':base+'payload.csv'}
 batches=[recheck(d)for d in (base,base+'repeat/')]
 session=[('Session 1',ink,'o','point',ink),('Session 2',ink,'o','point',paper),('P10–P90',slate,None,'whisker')]
 for i in (1,2):
  a=panelaxis(f,i,rows,(.032,1.5),(.5,7.5),lx=True,offset=(75,21,9,36))
  for y in (2,4,6):a.hspan(y-.5,y+.5,verylight)
  a.frame([.04,.1,.2,.5,1],range(1,8),['Batch time (ms)','Construction + first batch (ms)'][i-1],'',ytl=tags[::-1],gx=True,gy=False,minorx=True,ty=9.7)
  hdr(a,session,sz=9.75,gap=13)
  for k,key in enumerate(names):
   y=7-k;c=colors[k];prefix='Query' if i==1 else 'BuildPlusOneBatch'
   times=np.array([[r[2].loc[key,prefix+stat+'Seconds'] for stat in ['P10','Median','P90']]for r in batches])*1e3
   assert np.all(times[:,0]>.032) and np.all(times[:,2]<1.5)
   np.testing.assert_allclose(times,xy('S08',i,k)[1].reshape(2,3),rtol=1.e-12)
   for j,(lo,median,hi) in enumerate(times):
    pos=y+(.19 if not j else -.19)
    a.err(pos,lo,hi,c,2.95,1.02,True)
    a.dots([median],[pos],c,marks[k],2.25,paper if j else c,1.04)
 a=panelaxis(f,3,rows,(0,8.58),(.5,7.5),offset=(75,22,9,36))
 a.frame(range(9),range(1,8),'Storage (10^{3} bytes)','',ytl=tags[::-1],gx=True,gy=False,ty=9.7)
 hdr(a,[keypatch('Primary',green),keypatch('Backup','#B3C7D7')],sz=10,gap=15)
 for k,key in enumerate(names):
  r=batches[0][2].loc[key];y=7-k
  assert r.ResidentBytes==batches[1][2].loc[key].ResidentBytes
  np.testing.assert_allclose(xy('S08',3,k)[1],[r.CoreBytes,r.ResidentBytes])
  a.barh(y,r.CoreBytes/1000,green,.65)
  if r.ResidentBytes>r.CoreBytes:a.barh(y,r.ResidentBytes/1000,'#B3C7D7',.65,r.CoreBytes/1000)
  a.label(r.ResidentBytes/1000,y,'%.3f'%(r.ResidentBytes/1000),9.35,ink,al='left',dx=3.2)
 a=panelaxis(f,4,rows,(.44,14),(.5,3.5),lx=True,offset=(113,22,9,36))
 a.hspan(1.5,2.5,verylight)
 a.frame([.5,1,2,5,10],[3,2,1],'Paired time ratio','',ytl=['(Nodes + S) / (Index + S)','(Nodes + I) / (Index + I)','I / (Index + I)'],gx=False,gy=False,minorx=True,ty=9.55)
 a.vline(1,slate,1,dot)
 hdr(a,session,sz=9.75,gap=13)
 for j,batch in enumerate(batches):
  for k,t in enumerate(batch[3].itertuples()):
   c=[blue,blue,purple][k];y=3-k+(.158 if not j else -.158);ratio=t.MedianPairedRatio
   np.testing.assert_allclose(xy('S08',4,k)[1].reshape(2,3)[j],[t.P10,ratio,t.P90])
   a.err(y,t.P10,t.P90,c,3.04,1.15,True);a.dots([ratio],[y],c,['>','^','d'][k],2.65,paper if j else c,1.04)
   a.label(t.P10 if k!=2 else 1.03,y,f'{ratio:.3f}',10.05,c,dy=0,al='right' if k!=2 else 'left',dx=-6 if k!=2 else 4,f='b')
 f.save()
