from engine import *

def S06():
 rows=[0,184,363,540];f=Fig('S06',rows[-1])
 f.source={'a':'results/diagnostics/torsion_detail.csv','b':'results/diagnostics/decisions.csv','cdf':'results/diagnostics/scale_records.csv','e':'results/diagnostics/scale_summary.csv'}
 z=csv('results/diagnostics/torsion_detail')
 x=z.Coefficient.to_numpy()*1e6;y=z.SignedError.to_numpy()*100
 np.testing.assert_allclose([x,y],xy('S06',1))
 a=panelaxis(f,1,rows,(7.251,7.565),(-.169,.094),offset=(46,24,10,34))
 a.hspan(0,.094,paleG)
 a.frame([7.26,7.33,7.40,7.47,7.54],[-.15,-.10,-.05,0,.05],ua,'Signed error (%)',yto=36)
 hdr(a,[('Equal width',ink,None,None),('Three checks',orange,'s','point',paper),('New knee',purple,'^','point',paper)],sz=9.9,gap=11)
 a.hline(0,slate,.85,dot);a.curve(x,y,ink,1.3)
 dots=(z.EndPoint==1)|(z.Centre==1);pk=(z.Peak==1)
 assert dots.sum()==3 and np.all(y[dots]<0) and y[pk][0]>0 and z.NewKnee[pk].all()
 a.dots(x[dots],y[dots],orange,'s',2.78,paper,1.21)
 a.dots(x[pk],y[pk],purple,'^',3.16,paper,1.26)
 for i,(dx,dy,al) in zip(np.where(dots|pk)[0],[(5.5,10,'left'),(8,-2,'left'),(-10,0,'right'),(-4,-14,'right')]):
  a.label(x[i],y[i],clean('%+.4f'%y[i]),9.84,purple if pk[i]else orange,al,dx,dy,'b')
 z=csv('results/diagnostics/decisions')
 assert list(z.Ranges)==[80,67,65,3,3,3,3,3]
 co=z.ThresholdCoefficient.to_numpy()*1e6;np.testing.assert_allclose(co,xy('S06',2)[1])
 a=panelaxis(f,2,rows,(4.32,6.93),(-.65,7.72),offset=(49,24,9,34))
 a.frame([4.5,5,5.5,6,6.5],range(8),ua,'',ytl=['Order 5','Order 4','Order 3','Order 2','Order 1','Bins','Interval','Full'],gy=False)
 hdr(a,[keytext('~D~ = 1'),('Full',slate,None,dot),('Higher',orange,'s','point',paper),('Lower',blue,'o','point',paper)],sz=9.85,gap=12)
 a.vline(co[0],slate,1,dot)
 for i,loc in enumerate(co):
  col=green if i==1 else slate if i==0 else orange if loc>co[0]else blue
  mk='d' if i<2 else 's' if loc>co[0] else 'o'
  f.line(a.X(co[0]),a.Y(7-i),a.X(loc),a.Y(7-i),col,1.25)
  a.dots([loc],[7-i],col,mk,2.45,paper,1.22)
  a.label(max(loc,co[0]),7-i,'%.4f'%loc,9.45,col,'left',dx=7)
 tab=csv('results/diagnostics/scale_records');m=csv('results/diagnostics/scale_summary')
 assert (tab.groupby('Fraction').size()==342).all() and len(m)==9
 x=m.Fraction.values;vname='Reference range parameter ~λ~'
 for i,metric,scale,limits,ys,label,col,mark,sty in [
  (3,'CentreShare',1,(1.e-9,1.7),tk([-9,-7,-5,-3,-1]),'Central '+fl,blue,'o',None),
  (4,'MaxCubic',1,(3.e-9,10.),tk([-8,-6,-4,-2,0]),'Peak cubic error',orange,'s',dash),
  (6,'StorageRatio',100,(0.,58),[0,10,20,30,40,50], 'Storage ratio (%)',green,'d',None)]:
  a=panelaxis(f,i,rows,(-.045,1.045),limits,ly=i!=6,offset=(43,23,10,34))
  a.frame([0,.25,.5,.75,1],ys,vname,label,yto=34)
  med,lo,hi=[tab.groupby('Fraction')[metric].quantile(u).to_numpy()*scale for u in (.5,.1,.9)]
  keys=[('Median',col,mark,sty,paper),('10th–90th percentiles',col,None,'whisker')]
  if i==4:
   keys.append(('1%',ink,None,dot));a.hline(.01,ink,.86,dot)
  hdr(a,keys,gap=16,sz=9.88)
  np.testing.assert_allclose([med,lo,hi],[xy('S06',i,j)[1]for j in range(3)],rtol=1e-11)
  a.err(x,lo,hi,col,2.67,.94)
  a.curve(x,med,col,1.28,sty,mark,paper,2.33,sw=1.15)
 a=panelaxis(f,5,rows,(-.067,1.067),(0,402),offset=(43,23,10,34))
 a.frame([0,.25,.5,.75,1],[0,100,200,300,400],vname,'Number of records',yto=34)
 hdr(a,[keypatch('Peak cubic error > 1%',orange),keytext('342 records')],gap=18,sz=10)
 y=m.AboveOnePercent.to_numpy()
 np.testing.assert_allclose(y,xy('S06',5)[1])
 np.testing.assert_array_equal(y,(tab.MaxCubic>.01).groupby(tab.Fraction).sum().to_numpy())
 a.bar(x,y,orange,.077)
 for xi,yi in zip(x,y):a.label(xi,yi,'%d'%yi,9.93,ink,dy=-7.2,f='b')
 f.save()
