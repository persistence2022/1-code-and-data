from engine import *
factors=[.5,1,1.5,2,3,4]
def F09():
 f=Fig('F09',534);rows=[0,177,353,534]
 p=csv('figure_data/data/F09_positive_ordering');u=csv('figure_data/data/F09_common_query_comparison')
 f.source={'ab':'figure_data/data/F09_positive_ordering.csv','cd':'figure_data/data/F09_common_query_comparison.csv'}
 a=panelaxis(f,1,rows,(1.1e-13,7e-11),(.32,4.6),True,True,offset=(41,23,10,34))
 a.frame(tk([-12,-11]),[.5,1,2,4],'Maximum calibration error','Maximum query error',yto=33,minorx=True,minory=True)
 hdr(a,[chan(0),chan(1)],gap=18,sz=10.1)
 labels=[[(0,-12),(13,-8),(-7,-13),(1,14),(-10,10)],[(9,9),(-9,-9),(10,8),(-9,-11),(11,-5)]]
 for j,ch in enumerate(['My','Mz']):
  part=p[p.Channel==ch];c=channel[j];m=['o','s'][j]
  xx=part.TrainingMaxRelError.to_numpy();yy=part.NewMaxRelError.to_numpy()
  np.testing.assert_allclose([xx,yy],xy('F09',1,11-6*j),rtol=1e-11)
  for k,(xi,yi)in enumerate(zip(xx,yy)):
   x=a.X(xi);y=a.Y(yi);dx,dy=labels[j][k];length=math.hypot(dx,dy)
   f.line(x+dx*2.9/length,y+dy*2.9/length,x+dx*(1-5.7/length),y+dy*(1-5.7/length),c,.69)
   f.text(x+dx,y+dy,str(k+1),10.1,c,f='b')
  a.dots(xx,yy,c,m,2.24,paper,w=1.07)
 a=panelaxis(f,2,rows,(.55,5.45),(-10,306),offset=(41,23,10,34))
 a.frame([1,2,3,4,5],[0,50,100,150,200,250,300],'Elimination order','Absolute query error (%)',yto=32)
 hdr(a,[chan(0),chan(1),('Median',ink,'o','point',paper),('Maximum',ink,None,'whisker')],sz=9.9,gap=12)
 for j,ch in enumerate(['My','Mz']):
  v=p[p.Channel==ch];xx=v.Order.to_numpy()+[-.085,.085][j];yy=v.NewMedianRelError.to_numpy()*100;hi=v.NewMaxRelError.to_numpy()*100;c=channel[j]
  np.testing.assert_allclose(yy,xy('F09',2,1-j)[1],rtol=1.e-12)
  np.testing.assert_allclose(hi,yy+ob('F09',2,1-j)['YPositiveDelta'],rtol=1e-12)
  a.err(xx,yy,hi,c,2.9,1.13);a.dots(xx,yy,c,['o','s'][j],2.45,paper,1.25)
 for j,ch in enumerate(['My','Mz']):
  a=panelaxis(f,3+j,rows,(.20,4.31),(1.4e-17,1.),ly=True,offset=(44,23,7,33))
  a.frame(factors,tk([-16,-12,-8,-4,0]),'Width factor '+beta,'Maximum query error',yto=37,minory=True)
  v=u[u.Channel==ch];assert list(v.Factor)==factors
  for k,(y,c,m,d) in enumerate([(v.DomainMaxError,green,'o',None),(v.UniformMaxError,orange,'s',dash)]):
   np.testing.assert_allclose(y,xy('F09',3+j,7-k)[1],rtol=1e-12)
   a.curve(factors,y,c,1.25,d,m,paper,2.24,sw=1.07)
  for k,t in enumerate(v.itertuples()):
   a.label(t.Factor,10**(-6.05),f'{t.DomainNodes}/{t.UniformOccupiedNodes}',9.24,ink)
  hdr(a,[keytext(channels[j],channel[j]),('Interval',green,'o',None,paper),('Equal width',orange,'s',dash,paper)],gap=15,sz=10)
 f.source['ef']='results/envelopes/binned_curves.csv, results/envelopes/envelopes.csv, results/core/nodes.csv and results/diagnostics/torsion_detail.csv'
 t=csv('results/envelopes/binned_curves')
 t=t[(t.Channel=='Mz')&(t.Factor==3)]
 h=csv('results/envelopes/envelopes')
 r=h[h.RepID=='Mz_Uniform3'].iloc[0]
 full=t.FullKnee.eq(1)
 new=t.ComparisonKnee.eq(1)&~full
 common=t.ComparisonKnee.eq(1)&full
 q=t.Query.eq(1)
 x=t.EffectiveA*1e6;y=t.SignedError*100
 assert r.SignedMax>0>r.QueryMax and r.FullKneeMax<0 and (y[q]<0).all()
 assert math.isclose(y.max(),100*r.SignedMax) and math.isclose(y.min(),100*r.SignedMin)
 assert math.isclose(y[new].max(),100*r.SignedMax) and math.isclose(y[full].min(),100*r.SignedMin)
 for k in (5,6):
  lo=0.0 if k==5 else 7.0
  a=panelaxis(f,k,rows,(lo,10.12),(-.23,.12),offset=(43,23,10,34))
  if k==5:a.vspan(7,float(x.max()),paleB)
  a.frame([0,2,4,6,8,10]if k==5 else [7,7.5,8,8.5,9,9.5,10],[-.2,-.1,0,.1],ua,'Signed error (%)',yto=34)
  a.hline(0,slate,.78,(3.5,2.5))
  ix=x.ge(lo)
  xx=x[ix].to_numpy();yy=y[ix].to_numpy()
  if k==6:
   nodes=csv('results/core/nodes');kn=45*(.2**(1/3))
   def response(id,z):
    a0=nodes[nodes.RepID==id]
    u=np.outer(z*1e-6,a0.Range.to_numpy())/kn
    return np.minimum(u**5,u**3)@a0.Count.to_numpy()
   xx=np.r_[7,xx]
   ys=100*(response('Mz_Uniform3',xx)/response('Mz_Pooled',xx)-1)
   np.testing.assert_allclose(ys[1:],yy,rtol=1e-9,atol=1e-11)
   yy=np.r_[ys[0],yy]
  a.curve(xx,yy,ink,1.23)
  if k==5:
   hdr(a,[keytext(channels[1],orange),('Equal width',ink,None,None),('Tower queries',orange,'s','point',paper),keypatch('Detail',paleB,blue)],gap=11,sz=9.8)
   a.dots(x[q].values,y[q].values,orange,'s',2.21,paper,.96)
  else:
   hdr(a,[('Full only',blue,'v','point',paper),('Both',slate,'o','point',paper),('Binned only',purple,'^','point',paper)],gap=16,sz=9.8)
   for mask,c,m in [(full&~common,blue,'v'),(common,slate,'o'),(new,purple,'^')]:
    sel=mask&ix
    a.dots(x[sel].values,y[sel].values,c,m,2.62,paper,1.16)
   detail=csv('results/diagnostics/torsion_detail')
   peak=detail[detail.Peak==1].iloc[0];xm=peak.Coefficient*1e6;ym=peak.SignedError*100
   assert np.min(np.abs(x[new]-xm))<1e-12 and peak.NewKnee==1 and abs(ym-.06782)<.00001
   a.label(xm,ym,'+'+format(ym,'.4f'),9.95,purple,'left',dx=8,dy=-4,f='b')
   a.label(r.AtMax*1e6,100*r.SignedMax,'+'+format(100*r.SignedMax,'.4f'),9.95,purple,'right',dx=-8,dy=1,f='b')
   a.label(r.AtMin*1e6,100*r.SignedMin,clean(format(100*r.SignedMin,'.4f')),9.95,blue,'right',dx=-12,dy=-18,f='b')
   f.line(a.X(r.AtMin*1e6)-19,a.Y(100*r.SignedMin)-12,a.X(r.AtMin*1e6)-2.1,a.Y(100*r.SignedMin)-3.5,blue,.7)
 f.save()
def F11():
 f=Fig('F11',368);rows=[0,177,368];u=csv('results/core/uncertainty');dt=csv('results/core/domains');payload=csv('results/efficiency/payload')
 f.source={'abd':'results/core/uncertainty.csv','c':'results/efficiency/payload.csv','d':'results/core/domains.csv and results/core/uncertainty.csv'}
 for i in (1,2):
  a=panelaxis(f,i,rows,(-.28,10.36),(55,104) if i==1 else (-5,109),offset=(38,23,9,35))
  a.frame([0,2,5,10],range(60,101,10)if i==1 else range(0,101,20),'Relative half-width ~δ~ (%)','Interval coverage (%)'if i==1 else 'Relative bound width (%)',yto=30)
  hdr(a,[chan(0),chan(1)]+([('Range',slate,None,'whisker'),('Median',slate,'o','point',paper)]if i==2 else[]),gap=13,sz=10)
  for j,ch in enumerate(['My','Mz']):
   q=u[(u.Channel==ch)&(u.Factor==3)];g=q.groupby('Radius');x=g.size().index.to_numpy()*100
   c=channel[j];m=['o','s'][j]
   if i==1:
    y=g.AcceptedGuard.mean().to_numpy()*100;n=int(g.AcceptedGuard.sum().iloc[-1]);nn=g.AcceptedGuard.size().iloc[-1]
    a.label(10,y[-1],f'{n}/{nn}',9.8,c,'right',-1,11,'b')
    np.testing.assert_allclose(y,xy('F11',1,3-j*2)[1],rtol=1.e-10)
   else:
    y=g.RelativeWidth.median().to_numpy()*100;lo=g.RelativeWidth.min().to_numpy()*100;hi=g.RelativeWidth.max().to_numpy()*100
    np.testing.assert_allclose(y,xy('F11',2,1-j)[1],rtol=1.e-10)
    np.testing.assert_allclose([hi-y,y-lo],[ob('F11',2,1-j)['YPositiveDelta'],ob('F11',2,1-j)['YNegativeDelta']],atol=1.e-10)

    x[1:]+=(-.115 if not j else .115);a.err(x[1:],lo[1:],hi[1:],c,1.95,.92)
   a.curve(x,y,c,1.22,None,m,paper,2.34,sw=1.1)
   if i==2 and j==1:

    a.dots([0],[0],blue,'o',3.32,paper,1.04)
    a.dots([0],[0],orange,'s',1.45,paper,.96)
 a=panelaxis(f,3,rows,(.49,2.51),(0,3.42),offset=(38,38,9,34))
 a.frame([1,2],np.arange(0,3.1,.5),'Moment component','Storage (10^{3} bytes)',xtl=channels,yto=30,tx=10.3)
 clr=[slate,green,blue,purple]
 for k,(m,label) in enumerate(zip(['PooledDense','DomainDensePooled','DomainDensePooled','DomainDensePrefix'],['Full','Compressed','Compressed + full','Compressed + full index'])):
  t=payload[payload.Method==m].sort_values('Channel')
  v=(t.CoreBytes if k==1 else t.ResidentBytes).to_numpy()/1000
  np.testing.assert_allclose(v*1000,xy('F11',3,3-k)[1]*1024,rtol=1e-12)
  a.bar(np.array([1,2])+(k-1.5)*.192,v,clr[k],.165)
 hdr(a,[keypatch('Full',clr[0]),keypatch('Compressed',clr[1])],sz=9.9,gap=16)
 hdr(a,[keypatch('Compressed + full',clr[2]),keypatch('Compressed + full index',clr[3])],dy=21,sz=9.9,gap=13)
 a=panelaxis(f,4,rows,(0,103),(0,110),offset=(38,32,9,34))
 a.frame(range(0,101,20),range(0,101,20),'Compressed storage / full storage (%)','Coverage (%)',yto=30)
 hdr(a,[chan(0),chan(1),keytext('Labels give '+beta)],sz=9.9,gap=16)
 for j,ch in enumerate(['My','Mz']):
  d=dt[dt.SourceChannel==ch];v=u[(u.Radius==0)&(u.Channel==ch)];g=v.groupby('Factor')
  x=d.CoreBytes.to_numpy()/(16*[94,80][j])*100;y=g.AcceptedGuard.mean().to_numpy()*100
  np.testing.assert_allclose([x,y],xy('F11',4,13-7*j),rtol=1.e-12)
  a.curve(x,y,channel[j],1.21,None,['o','s'][j],paper,2.42,sw=1.04)
  shifts=[[(-7,-6),(-6,-7),(-9,-5),(-8,-6),(-8,-4),(-7,-6)],[(11,3),(6,6),(10,5),(7,6),(-5,-6),(6,6)]][j]
  for xx,yy,factor,(dx,dy)in zip(x,y,factors,shifts):
   a.label(xx,yy,fmt(factor),9.25,channel[j],dx=dx,dy=dy,f='b')
 f.save()
