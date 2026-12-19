from engine import *
knee=45*(2./10.)**(1./3.)
control_dir='results/theory_controls/'
def meth(k,a,n):
 m=n[n.RepID==k]
 r=m.Range.to_numpy()[:,None];p=r*a[None,:]/knee
 g=np.where(p<1,p**5,p**3)*m.Count.to_numpy()[:,None]/1e7
 return g.sum(axis=0),np.where(p<1,g,0).sum(axis=0)/g.sum(axis=0)
def fixture():
 t=csv(control_dir+'counterexample_curve');u=csv(control_dir+'counterexample_nodes')
 y1=t.A.to_numpy()[:,None]*u.Range.to_numpy();g1=np.where(y1<1,y1**5,y1**3)
 D=g1@u.SourceCount.to_numpy();Dhat=g1@u.CompressedCount.to_numpy()
 np.testing.assert_allclose([D,Dhat],[t.SourceDamage,t.CompressedDamage],rtol=1e-13)
 np.testing.assert_allclose(t.LogRatioChange,t.IndependentIntegral,atol=2.e-15)
 return t,u
def controls_panel(f,i,rows,direct):
 t,u=fixture();x=t.A.to_numpy()
 a=panelaxis(f,i,rows,(.32,2.84),(-.063,.0045)if direct else(-.52,6.32),offset=(42,23,8,33))
 a.frame([.5,1,1.5,2,2.5],[-.06,-.04,-.02,0]if direct else [0,2,4,6],'Coefficient ~a~','Change in ln '+rho if direct else 'Change in '+rho+' (%)',yto=35)
 if direct:
  a.curve(x,t.LogRatioChange,blue,1.37);ix=np.arange(0,len(x),12)
  np.testing.assert_allclose(x[ix],xy('F06',5,0)[0],atol=1e-12)
  a.dots(x[ix],t.IndependentIntegral.to_numpy()[ix],orange,'o',2.15,paper,1)
  f.leg(a.r-5,a.Y(-.01),[('Direct',blue),('Integral',orange,'o','point',paper)],'right',sz=10)
 else:
  a.vline(1,slate,refw,dot)
  a.curve(x,t.BilinearDriftPct,green,1.4)
  a.curve(x,t.Power3DriftPct,orange,1.2,dash)
  a.dots(x[::15],t.Power5DriftPct.to_numpy()[::15],purple,'d',2.1,paper,1)
  for k,v in enumerate([('Two slopes',green),('Cubic',orange,None,dash),('Quintic',purple,'d','point',paper)]):
   f.leg(a.r-7,a.t+14+k*12.3,[v],'right',sz=10)
def F06():
 rows=[0,169,338,496];f=Fig('F06',rows[-1])
 f.source={'a–d':'results/core/mechanism.csv, results/core/domains.csv, results/core/nodes.csv, calibration coefficients in series/F06.json','ef':control_dir+'counterexample_curve.csv'}
 t=csv('results/core/mechanism');ddom=csv('results/core/domains');nodes=csv('results/core/nodes')
 for i in range(1,5):
  j=(i-1)%2;ch=['My','Mz'][j];top=i<=2
  domain=ddom[(ddom.SourceChannel==ch)&(ddom.Factor==3)].iloc[0];l=domain.ALower*1e6;h=domain.AUpper*1e6
  dat=t[t.Channel==ch];xl=[(.133,.536),(.16,18.5)][j]
  a=panelaxis(f,i,rows,xl,(.20,1.126)if top else(-1,.16),lx=True,offset=(42,24,8,35))
  a.vspan(l,h,paleG)
  a.frame([[.15,.2,.25,.3,.4,.5],[.2,.5,1,2,5,10]][j],[.2,.4,.6,.8,1]if top else[-1,-.8,-.6,-.4,-.2,0],ua,'Damage ratio '+rho if top else 'Fraction difference '+df,yto=34,minorx=True)
  hdr(a,[keytext(channels[j],channel[j]),('Point fit',blue),('Equal width',orange,None,dash),('Interval',green)],gap=9.4)
  for m,method in enumerate(['Positive','Uniform','Domain']):
   part=dat[dat.Method==method]
   xx=part.EffectiveA.to_numpy();x=xx*1e6
   yy=part.Ratio.to_numpy() if top else (part.RepLowFraction-part.SourceLowFraction).to_numpy()
   assert len(xx)==1201 and np.all(np.diff(xx)>0)
   d0,g0=meth(ch+'_Pooled',xx,nodes);d,g=meth(part.RepID.iat[0],xx,nodes)
   np.testing.assert_allclose(d0,part.ReferenceDamage.to_numpy(),rtol=3e-13)
   np.testing.assert_allclose(d/d0,part.Ratio.to_numpy(),rtol=3e-13)
   np.testing.assert_allclose(g-g0,part.RepLowFraction-part.SourceLowFraction,atol=3e-13)
   old=xy('F06',i,(3 if top else 2)-m)[1];valid=np.isfinite(old)
   np.testing.assert_allclose(yy[valid],old[valid],atol=5e-15)
   if m<2:a.curve(x,yy,[blue,orange][m],[1.36,1.06][m],[None,dash][m])
   else:
    mask=(x>=l*(1-5.e-14))&(x<=h*(1+5.e-14));assert mask.sum()==901
    a.curve(x[mask],yy[mask],green,1.17)
    for outside in [x<=x[mask][0],x>=x[mask][-1]]:
     a.curve(x[outside],yy[outside],green,1.2,dot)
  if top:
   v=xy('F06',i,0)[0]
   a.dots(v,np.repeat(1.073,len(v)),blue,'|',2.8,blue,.92)
   for k,item in enumerate([('Calibration',blue,'|','point',None,None,2.8),keypatch(beta+' = 3',paleG,green),('Extrapolation',green,None,dot)]):
    f.leg(a.l+6,a.b-55.5+23*k,[item],'left',sz=9.6)
  else:
   for idx,v in enumerate([keypatch(beta+' = 3',paleG,green),('Extrapolation',green,None,dot)]):f.leg(a.l+6,a.b-33+18*idx,[v],'left',sz=9.55)
 controls_panel(f,5,rows,True);controls_panel(f,6,rows,False)
 f.save()
def S01():
 rows=[0,164,328,493];f=Fig('S01',rows[-1]);t,u=fixture()
 f.source={'a–d':control_dir+'counterexample_nodes.csv and counterexample_curve.csv','e':control_dir+'knee_jump_curve.csv','f':control_dir+'domain_boundary_curve.csv'}
 a=panelaxis(f,1,rows,(.45,3.55),(0,15),offset=(42,24,8,33))
 a.frame([1,2,3],[0,3,6,9,12,15],'Range ~r~','Cycle weight ~n~',xtl=['0.5','1.5','2'],yto=30)
 a.bar(np.arange(1,4)-.18,u.SourceCount,blue,.325);a.bar(np.arange(1,4)+.18,u.CompressedCount,orange,.325)
 hdr(a,[keypatch('Original',blue),keypatch('Matched at ~a~ = 1',orange)],sz=10,gap=14)
 for j,(xs,counts)in enumerate([(np.arange(1,4)-.18,u.SourceCount),(np.arange(1,4)+.18,u.CompressedCount)]):
  for k,(xx,v) in enumerate(zip(xs,counts)):a.label(xx,v,fmt(v)if not j else f'{v:.2f}',9.3,ink,dy=-6.2)
 a=panelaxis(f,2,rows,(.32,2.84),(-.04,1.04),offset=(42,24,8,33))
 a.frame([.5,1,1.5,2,2.5],[0,.25,.5,.75,1],'Coefficient ~a~','Low-stress fraction '+fl,yto=34)
 a.vline(1,slate,.9,dot)
 a.curve(t.A,t.SourceLowFraction,blue,1.38);a.curve(t.A,t.CompressedLowFraction,orange,1.2,dash)
 hdr(a,[('Original',blue),('Matched at ~a~ = 1',orange,None,dash)],sz=10,gap=14)

 match=t[t.A==1].iloc[0]
 for n,(k,v,c) in enumerate([('Original',match.SourceLowFraction,blue),('Matched',match.CompressedLowFraction,orange)]):
  f.text(a.r-6,a.Y(.625-.25*n),k+'   '+f'{v:.6f}',9.6,c,'right')
 f.text(a.r-6,a.Y(.875),'~a~ = 1',9.6,slate,'right')
 controls_panel(f,3,rows,False);controls_panel(f,4,rows,True)
 a=panelaxis(f,5,rows,(.59,1.36),(0,8),offset=(42,23,8,33))
 a.frame([.6,.8,1,1.2,1.35],[0,2,4,6,8],'Coefficient ~a~','Right derivative d~D~/d~x~',yto=32)
 d=csv(control_dir+'knee_jump_curve')
 a.curve(d.A,d.LeftDerivative,blue,1.46);a.curve(d.A,d.RightDerivative,orange,1.46)
 a.curve([1,1],[3,5],slate,.97,dot);a.dots([1],[5],blue,'o',2.6,paper,1.2);a.dots([1],[3],orange,'o',2.6)
 hdr(a,[('5~a~^{5}  (~a~ < 1)',blue,'o',None,paper),('3~a~^{3}  (~a~ ≥ 1)',orange,'o')],sz=10,gap=16)
 a.label(1,3.47,'−2',10.4,slate,'right',-6)
 a=panelaxis(f,6,rows,(.122,8.18),(-1.2,7.45),lx=True,offset=(42,23,8,33));a.vspan(.5,2,paleG)
 a.frame([.125,.25,.5,1,2,4,8],[-1,0,2,4,6],'Coefficient ~a~','Damage error (%)',yto=32)
 v=csv(control_dir+'domain_boundary_curve');mask=v.Inside.to_numpy()
 a.hline(0,slate,.75,dot)
 a.curve(v.A,v.ErrorPct,green,1.33,dot)
 a.curve(v.A[mask],v.ErrorPct[mask],green,1.48);a.dots([.5,2],[0,0],green,'o',2.38)
 hdr(a,[keypatch('[0.5, 2]',paleG,green),('Within bounds',green),('Extrapolation',green,None,dot)],sz=9.45,gap=10)
 f.save()


def controls(f,rows,main):
 name='F07'
 curves=csv('checks/science/competing_explanations_curves')
 info=csv('checks/science/competing_explanations_information')

 weights=csv('checks/science/competing_explanations_nodes')
 for row in info.itertuples():
  frame=weights[(weights.Channel==row.Channel)&(weights.Control==row.Control)]
  r=frame.Range.to_numpy();n=frame.ObservedCount.to_numpy();c=frame.ConstructedCount.to_numpy()
  low=r<=knee/row.Upper;high=r>=knee/row.Lower;interior=~(low|high)
  assert np.sum(interior)==row.InteriorNodes and not np.any(low&high)
  def moment_error(mask,p):
   if not np.any(mask):return 0.
   return abs(sum(c[mask]*r[mask]**p)/sum(n[mask]*r[mask]**p)-1.)
  expected=[max(abs(c[interior]/n[interior]-1.)),moment_error(low,5),moment_error(high,3)]
  recorded=[row.MaximumInteriorCountRelativeError,row.LowerTailMomentRelativeError,row.UpperTailMomentRelativeError]
  np.testing.assert_allclose(expected,recorded,atol=2.e-15,rtol=2.e-13)
  assert bool(max(expected)<=1e-10)==row.IntervalInformationSatisfied
 info=info[info.Domain=='training_hull']
 method=curves.Control.unique().tolist();assert method==['count_and_training','count_training_and_global_moments','count_training_global_moments_and_branch_share']

 styles=[(blue,None,'o'),(orange,dash,'s'),(green,dd,'^')]
 for i in (range(1,5) if main else range(5,7)):
  j=(i-1)%2;ch=['My','Mz'][j];t=curves[curves.Channel==ch];cs=info[info.Channel==ch]
  l=cs.Lower.iloc[0]*1e6;h=cs.Upper.iloc[0]*1e6
  if i<=4:
   xl=[(.223,.318),(.93,3.14),(.2245,.23905),(1,2.41)][i-1]
   yl=[(-.714,.063),(-1.84,.13),(-.46,1.93),(-.056,.008)][i-1]
   xt=[[.23,.25,.27,.29,.31],[1,1.5,2,2.5,3],[.225,.228,.231,.234,.237],[1.1,1.4,1.7,2,2.3]][i-1]
   yt=[[-.6,-.4,-.2,0],[-1.5,-1,-.5,0],[0,.5,1,1.5],[-.05,-.04,-.03,-.02,-.01,0]][i-1]
   a=panelaxis(f,i,rows,xl,yl,offset=(43,23,9,34))
   if i<=2:a.vspan(l,h,paleG)
   a.frame(xt,yt,ua,'Damage error (%)'if i!=3 else 'Damage error (10^{−3} %)',yto=36)
   a.hline(0,slate,.87,dot)
   for k,key in enumerate(method):
    dat=t[t.Control==key];x=dat.EffectiveA.to_numpy()*1.e6;y=100*dat.SignedRelativeError.to_numpy()
    if i>2:
     mask=(x>=l*(1-2.e-14))&(x<=h*(1+2.e-14));x=x[mask];y=y[mask]
    x0,y0=xy(name,i,2-k)
    np.testing.assert_allclose(x,x0,atol=1.e-13)
    np.testing.assert_allclose(y,y0,atol=4.e-13)
    if i==3:y=y*1000
    c,ds,m=styles[k]
    ix=np.linspace(0,len(x)-1,19).round().astype(int);ix=ix[(k+1)::3]
    a.curve(x,y,c,[1.32,1.16,1.16][k],ds,m,paper,1.63,ix,.82)
   hdr(a,[keytext(channels[j],channel[j])]+[('C'+str(k+1),c,m,d,paper) for k,(c,d,m) in enumerate(styles)]+([keypatch('Calibration',paleG,green)]if i<=2 else []),gap=9,sz=9.85)
  else:
   a=panelaxis(f,i-4,rows,(.46,3.54),(1.4e-16,5),ly=True,offset=(43,23,9,34))
   a.frame([1,2,3],tk([-15,-12,-9,-6,-3,0]),'Interval condition','Relative discrepancy',xtl=['Interior','Low tail','High tail'],yto=36,minory=True)
   a.hline(1e-10,slate,1.02,dot)
   for k,key in enumerate(method):
    val=cs.loc[cs.Control==key,['MaximumInteriorCountRelativeError','LowerTailMomentRelativeError','UpperTailMomentRelativeError']].to_numpy().ravel()
    c,ds,m=styles[k];x=np.arange(1,4)+(k-1)*.17
    y=np.maximum(1e-15,val)
    np.testing.assert_allclose(y,xy('S04',i-4,3-k)[1],rtol=1.e-11)
    last=3 if j==0 else 2
    a.dots(x[:last],y[:last],c,m,2.65,paper,1.24)
   if j==1:a.label(3,1.e-5,'Empty',10,slate)
   hdr(a,[keytext(channels[j],channel[j])]+[('C'+str(k+1),c,m,'point',paper)for k,(c,d,m)in enumerate(styles)]+[('Tolerance',slate,None,dot)],sz=10,gap=11)

def F07():
 from calibration_plot import placement
 rows=[0,148,296,441,590];f=Fig('F07',rows[-1])
 f.source={'abcd':'checks/science/competing_explanations_curves.csv','e':'results/envelopes/crossings.csv and results/envelopes/placements.csv','f':'results/envelopes/placements.csv','g':'results/envelopes/calibration.csv','h':'results/envelopes/gap_patterns.csv'}
 controls(f,rows,True)
 placement(f,rows)
 f.save()
def F08():
 name='F08';rows=[0,181,356];f=Fig(name,rows[-1]);sp=csv('results/core/spectra');nodes=csv('results/core/nodes')
 dd=csv('results/core/domains');q=csv('results/geometry/new_queries')
 f.source={'ab':'results/core/spectra.csv, results/core/nodes.csv, results/core/domains.csv','cd':'results/core/domains.csv, results/geometry/new_queries.csv'}
 for j,ch in enumerate(['My','Mz']):
  t=sp[sp.Channel==ch];v=dd[(dd.SourceChannel==ch)&(dd.Factor==3)].iloc[0]
  rr=nodes[nodes.RepID==ch+'_Domain3'];xr=rr.Range.to_numpy()/1e6;yr=np.log10(rr.Count.to_numpy())
  np.testing.assert_allclose([xr,yr],xy('F08',j+1,0),rtol=1.e-12)
  ux=knee/v.AUpper/1e6
  x=t.Range.to_numpy()/1e6;y=np.log10(t.Count.to_numpy());mask=x<=ux
  assert (len(x)-mask.sum())==v.InternalNodes and max(x)<knee/v.ALower/1e6
  a=panelaxis(f,1+j,rows,[(-3,169),(-.31,15.7)][j],(-2,10.23)if j==0 else(.76,10.23),offset=(36,24,9,35))
  a.frame([np.arange(0,161,40),np.arange(0,16,3)][j],range(-2,11,2)if not j else[1,3,5,7,9],'Moment range ~r~ (MN m)','log_{10} ~n~',yto=27)
  a.vline(ux,slate,.93,dot)
  a.dots(x[mask],y[mask],blue,'o',1.55,blue,.4)
  a.dots(x[~mask],y[~mask],green,'o',1.55,green,.4)
  np.testing.assert_allclose(xr[2:],x[~mask],atol=1.e-13);np.testing.assert_allclose(yr[2:],y[~mask],atol=1.e-13)
  for xx,yy,yold in zip(xr[:2],yr[:2],y[mask][[0,-1]]):
   f.line(a.X(xx),a.Y(yold),a.X(xx),a.Y(yy),ink,.68)
   f.circ(a.X(xx),a.Y(yy),2.68,None,ink,.88)
  hdr(a,[keytext(channels[j],channel[j]),('Low tail',blue,'o','point'),('Interior',green,'o','point'),('Reweighted',ink,'o','point',paper)],gap=11,sz=9.9)
  f.leg(a.r-4,a.t+12,[(sk+'/'+au+' = '+f'{ux:.2f}'+' MN m',slate,None,dot)],'right',sz=9.75)
  f.text(a.r-4,a.t+27,f'{int(v.CoreNodes)} of {len(x)} ranges',10,ink,'right')
 xm=[.5,1,1.5,2,3,4]
 a=panelaxis(f,3,rows,(.35,4.15),(0,80),offset=(36,25,9,32))
 b=panelaxis(f,4,rows,(.35,4.15),(0,108),offset=(36,25,9,32))
 for i,v in enumerate((a,b)):
  f.group(chr(99+i));f.pane=chr(99+i)
  v.frame(xm,range(0,81+20*i,20),'Width factor '+beta,'Number of ranges' if not i else 'Coverage (%)',yto=28)
  v.vline(3,slate,.87,dot)
  for j,ch in enumerate(['My','Mz']):
   sub=dd[dd.SourceChannel==ch];t=q[q.Channel==ch];c=channel[j];m=['o','s'][j]
   if not i:
    np.testing.assert_allclose(sub.CoreNodes,xy(name,3,2-j)[1])
    a.curve(xm,sub.InternalNodes,c,.95,dash)
    a.curve(xm,sub.CoreNodes,c,1.2,None,m,paper,2.24,sw=1)
   else:
    n=[np.sum((t.EffectiveA>=u.ALower)&(t.EffectiveA<=u.AUpper))for u in sub.itertuples()]
    np.testing.assert_allclose(100*np.array(n)/len(t),xy('F08',4,3-j)[1])
    b.curve(xm,100*np.array(n)/len(t),c,1.23,None,m,paper,2.35,sw=1.04)
    b.label(3,100*n[4]/len(t),f'{n[4]}/{len(t)}',9.8,c,'right'if j else 'left',-6 if j else 6,-6 if j else 9,'b')
  hdr(v,[chan(0),chan(1)]+([('Retained',ink),('Interior',ink,None,dash)]if not i else [])+[(beta+' = 3',slate,None,dot)],sz=9.65,gap=10)
 f.save()
