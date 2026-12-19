from engine import *
def F02():
 name='F02';rows=[0,161,377];f=Fig(name,rows[-1])
 spec=csv('results/core/spectra');q=csv('results/geometry/new_queries');dom=csv('results/core/domains')
 f.source={'ab':'results/core/spectra.csv','cd':'results/geometry/new_queries.csv, results/core/domains.csv'}
 for j,key in enumerate(['My','Mz']):
  s=spec.loc[spec.Channel==key];c=channel[j];mk=['o','s'][j];x=s.Range.to_numpy()/1e6;y=s.Count.to_numpy()
  np.testing.assert_allclose(np.c_[x,y],np.c_[xy(name,j+1)[0],xy(name,j+1)[1]],rtol=1e-11)
  a=panelaxis(f,1+j,rows,[(-3,169),(-.26,15.7)][j],(.01,1e10),ly=True,offset=(43,12,8,34))
  a.frame([np.arange(0,161,40),np.arange(0,16,3)][j],tk(range(-2,11,2)),'Moment range ~r~ (MN m)','Cycle weight ~n~',yto=36,minory=True)
  a.curve(x,y,c,.83);a.dots(x,y,c,mk,1.45,c,.45)
  f.leg(a.r-5,a.t+10,[(channels[j]+'   '+str(len(x))+' ranges',c,mk)],'right',sz=10.4)
  a=panelaxis(f,3+j,rows,[(.12,.97),(.25,11)][j],(.45,12.55),lx=True,offset=(47,26,8,31))
  v=q.loc[q.Channel==key];sub=dom.loc[dom.SourceChannel==key].set_index('Factor')
  left,right=sub.loc[3,['ALower','AUpper']].to_numpy()*1e6
  a.vspan(left,right,paleG);a.hline(6.5,grey,.74,None)
  a.frame([[.15,.2,.3,.5,.7,.9],[.3,.5,1,2,3,5,10]][j],range(1,13),'Effective coefficient '+ua,'',ytl=groups(),ty=9.25,xto=23)
  for k in ('ALower','AUpper'):a.vline(sub.loc[1,k]*1e6,slate,1,dot)
  for z,mdl in enumerate(sorted(v.ModelID.unique())):
   w=v.loc[v.ModelID==mdl];expected=xy('F02',3+j,(3 if j==0 else 2)+11-z)[0]
   np.testing.assert_allclose(sorted(w.EffectiveA.to_numpy()*1e6),sorted(expected),rtol=1e-11)
   for g,off in zip([1.,1.3],[-.225,.225]):
    t=w.loc[w.GammaM==g];vals=np.sort(t.EffectiveA.to_numpy()*1e6)
    levels=np.zeros(len(vals))
    for n,pointx in enumerate(a.X(vals)):
     if n>0 and pointx-a.X(vals[n-1])<3.8:
      levels[n-1]=-.11 if levels[n-1]==0 else levels[n-1]
      levels[n]=-levels[n-1]
    a.dots(vals,z+1+off+levels,c,mk,1.68,c if g==1. else paper,.8)
  hdr(a,[(channels[j],c,None,'text'),(gam+' = 1.0',c,mk,'point'),('1.3',c,mk,'point',paper),keypatch(beta+' = 3',paleG,green),('Development',slate,None,dot)],sz=9.6,gap=9.1)
 f.save()


@lru_cache(None)
def members(typ):
 d=csv('results/geometry/'+typ+'_G03/geometry_elements');d=d[d.Group!='tube']
 m=[]
 for k,g in d.groupby('Parent'):
  g=g.sort_values('Element')
  p=g[['x1_m','y1_m','z1_m']].to_numpy();q=g[['x2_m','y2_m','z2_m']].to_numpy()
  np.testing.assert_allclose(q[:-1],p[1:],atol=2e-10)
  a=p[0];b=q[-1]
  assert np.max(np.abs(np.cross(p-a,b-a)))<1.e-8
  m.append((g.Group.iloc[0].split('_')[-1],a,b,int(g.Panel.iloc[0]),k))
 assert len(m)==(96 if typ=='N' else 256)
 return m
membercol={'leg':ink,'brace':orange,'crossbar':green}
def tower(f,typ,cx,base,h,angle=22,el=9,pen=1.0,bay=False,top=False):

 co,si=np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))
 ce,se=np.cos(np.deg2rad(el)),np.sin(np.deg2rad(el));s=h/81.9
 def project(p):
  x,y,z=p;d=-x*si+y*co
  return cx+s*(x*co+y*si),base-s*(z*ce+d*se),ce*d-z*se
 bars=[]
 for g,a,b,bn,k in members(typ):
  p=project(a);q=project(b)
  bars.append(((p[2]+q[2])*.5,g,p,q,bn,k,(a[2]+b[2])/2))
 old=f.gr;f.sect('member')
 for dep,g,p,q,bn,k,z in sorted(bars,reverse=True):
  dist=dep+z*se;isrear=dist>0.
  c=membercol[g];w={'leg':1.28,'brace':.91,'crossbar':1.02}[g]*pen
  if isrear:c=blend(c,paper,.50);w*=.78
  f.group(old+' / '+('Far' if isrear else 'Near')+' members')
  f.line(*p[:2],*q[:2],c,w)
 f.group(old);f.sect('ink')
 if top:

  x,y,_=project((0,0,87.5))
  f.line(x-7,y,x+7,y,blue,1.5)
  f.line(x,y-4,x,y+3,blue,.86)
  f.circ(x,y,1.8,paper,blue,1)
 if bay:
  pts=[project(t)[:2] for g,a,b,n,k in members(typ) for t in (a,b) if n==1]
  left=min(p[0] for p in pts)-3;right=max(p[0]for p in pts)+3
  high=min(p[1] for p in pts)-3;low=max(p[1]for p in pts)+3
  f.rect(left,high,right-left,low-high,None,muted,.75,[3,1.9])
  return right,high,low
 return project
def towerpanel(f,j):
 typ=['N','X3'][j];x=j*(PW+GW);f.panel(j+1,x,0,PW,173)
 f.leg(x+138,8,[keytext(typ+'–G03'),('Leg',ink,None,None,None,1.75),('Brace',orange,None,None,None,1.5),('Crossbar',green,None,None,None,1.5)],sz=10,gap=10)
 base=156;h=130;r,hi,lo=tower(f,typ,x+59,base,h,angle=23,el=11,pen=1.08,bay=True)
 for z in (0,40.95,81.9):
  y=base-z*h/81.9*math.cos(math.radians(11))
  f.line(x+25,y,x+30,y,slate,.75)
  f.text(x+22,y,fmt(z)if z!=40.95 else '',9.6,ink,'right')
 f.line(x+27.5,base-h*math.cos(math.radians(11)),x+27.5,base,slate,.72)
 f.text(x+14,base-h/2,'Height (m)',10,ink,rot=-90)

 points={};sel=[];ix=x+167;iy=117;sz=6.23
 for g,a,b,n,k in members(typ):
  if n!=1 or a[1]>-1.e-7 or b[1]>-1.e-7:continue
  u,v=[(ix+t[0]*sz,iy-t[2]*sz)for t in [a,b]]
  sel.append((g,u,v))
  for t,tv in [(a,u),(b,v)]:points[tuple(np.round(t,6))]=tv
 assert len(sel)==[4,10][j]
 x0=ix-9.28077650307344*sz;x1=ix*2-x0;yt=iy-10.2375*sz
 f.path([(r,hi),(x0-5,yt-3)],muted,.65,dot);f.line(r,lo,x0-5,iy+4,muted,.65,dot)
 f.group(typ+' / First bay')
 f.sect('member')
 for g,u,v in sel:f.line(*u,*v,membercol[g],{'leg':2.55,'brace':1.82,'crossbar':1.88}[g])
 for u,v in points.values():f.circ(u,v,2.33,paper,ink,1.02)
 f.sect('ink')
 for xx in [x0,x1]:f.line(xx,iy+5,xx,iy+21,muted,.58)
 f.line(x0,iy+14,x1,iy+14,slate,.65)
 for xx in (x0,x1):f.line(xx-1.8,iy+16.35,xx+1.8,iy+11.65,slate,.82)
 f.text(ix,iy+24,'18.56 m',9.9)
 xr=x1+10
 for yy in [iy,yt]:
  f.line(x1+4,yy,xr+4,yy,slate,.65)
  f.line(xr-2.4,yy+1.9,xr+2.4,yy-1.9,slate,.82)
 f.line(xr,yt,xr,iy,slate,.65)
 f.text(xr+9,(iy+yt)/2,'10.24 m',9.9,ink,rot=-90)
 if j:
  yj=iy-5.282587970254829*sz
  f.line(ix,yj-3.2,ix,yt-16,slate,.74)
  f.text(ix,yt-22,'5.28 m',9.7,ink)
  f.text(ix+26,yt-7,'12 mm',9.65,orange)
  f.line(ix+26,yt-1,ix+29,yt+12,slate,.65)
 else:
  f.line(ix-20,yt+17,ix-16,yt+39,slate,.74)
  f.text(ix-20,yt+11,'12 mm',9.65,orange)
 f.group(typ+' / Topology')
def F03():
 name='F03';rows=[0,173,349,529];f=Fig(name,rows[-1])
 f.source={'ab':'results/geometry/{N,X3}_G03/geometry_elements.csv','c':'figure_data/data/F05_section_design.csv','de':'figure_data/data/F05_queries.csv; results/geometry/all_group_peak_transfer.csv; figure_data/data/F05_source_group_peak_transfer.csv','f':'figure_data/data/F05_verification.csv'}
 for j in range(2):towerpanel(f,j)
 t=csv('figure_data/data/F05_section_design')
 a=panelaxis(f,3,rows,(.72,6.28),(5.35,12.75),offset=(36,27,8,35))
 hdr(a,[('Brace',orange,'o'),('Crossbar',green,'s',None,paper),('Reference',slate,None,dash)],sz=10)
 a.frame(range(1,7),[6,7,8,9,10,11,12],'Section variant','Wall thickness (mm)',xtl=['G0'+str(i)for i in range(1,7)],yto=27)
 for j,(col,c,m) in enumerate(zip(['Brace_t_mm','Cross_t_mm'],[orange,green],['o','s'])):
  a.hline(t['Source'+col].iat[0],c,1,dash);a.curve(t.Variant,t[col],c,lw,None,m,[c,paper][j],2.55,sw=1.12)
 q=csv('figure_data/data/F05_queries')
 src=csv('figure_data/data/F05_source_group_peak_transfer').rename(columns={'Geometry':'SourceGeometry','z_m':'Ref_z'})
 new=csv('results/geometry/all_group_peak_transfer');p=new[new.Role=='primary'].merge(src[['SourceGeometry','Group','Case','Ref_z']],on=['SourceGeometry','Group','Case'],validate='1:1')
 assert len(q)==144 and len(p)==72
 for i in (4,5):
  d=i==4;v=q if d else p
  ll=(.105,12.35)if d else(-3,86)
  a=panelaxis(f,i,rows,ll,ll,d,d,offset=(38,27,8,35))
  tkx=[.2,.5,1,2,5,10]if d else [0,20,40,60,80]
  a.frame(tkx,tkx,'Reference '+ua if d else 'Reference peak height (m)','Modified '+ua if d else 'Modified peak height (m)',yto=29,minorx=d,minory=d,xsz=10.4,ysz=10.4)
  hdr(a,[('N',ink,'o','point',paper),('X3',ink,'^','point',ink),keypatch('Brace',orange),keypatch('Crossbar',green),('Equality',slate,None,dash)],gap=8.4,sz=9.75)
  a.curve(ll,ll,slate,.9,dash)
  for k in (3,2,1,0):
   fam=['X3','X3','N','N'][k];gr=['crossbar','brace'][k%2];c=[green,orange][k%2];m='^'if k<2 else 'o'
   data=v[(v.Topology==fam)&(v.Group=='lattice_'+gr)]
   xx=data.SourceEffectiveA*1e6 if d else data.Ref_z;yy=data.EffectiveA*1e6 if d else data.z_m
   xx0,yy0=xy(name,i,k if d else k+2)
   np.testing.assert_allclose(sorted(zip(xx,yy)),sorted(zip(xx0,yy0)),rtol=1.e-10)
   a.dots(xx,yy,c,m,1.85 if k<2 else 2.3,paper if k>=2 else c,.79)
  if not d:
   for xi,yi,l,dx,dy in [(18.20,77.3763,'G06',17,8),(56.4417,66.65642,'G03',-23,-5)]:
    x=a.X(xi);y=a.Y(yi);f.circ(x,y,4.4,None,ink,.67)
    f.line(x+np.sign(dx)*4.8,y,x+dx-np.sign(dx)*2,y+dy,slate,.62)
    f.text(x+dx,y+dy,l,NS,ink,'left'if dx>0 else'right','b')
 v=csv('figure_data/data/F05_verification').sort_values('Geometry')
 a=panelaxis(f,6,rows,(.5,12.5),(1e-15,2e-8),ly=True,offset=(44,27,8,35))
 a.frame(range(1,13),tk([-15,-13,-11,-9]),'Section variant','Normalized residual',xtl=list('123456')*2,yto=37,minory=True)
 a.vline(6.5,grey,.9,dot)
 f.text(a.X(3.5),a.Y(4.e-13),'N',10.1,ink,f='b');f.text(a.X(9.5),a.Y(4.e-13),'X3',10.1,ink,f='b')
 items=[]
 for j,(n,c,d,m) in enumerate([('Force',blue,None,'o'),('Moment',orange,dash,'s'),('Energy',green,dd,'^'),('Stress',purple,dot,'d')]):
  for start in [0,6]:
   values=v.iloc[start:start+6,j+1].to_numpy()
   np.testing.assert_allclose(values,xy('F03',6,3-j)[1][start:start+6],rtol=1.e-9)
   a.curve(np.arange(1,7)+start,values,c,1.03,d,m,paper if j%2 else c,2)
  items.append((n,c,m,d,paper if j%2 else c))
 hdr(a,items,sz=9.65,gap=8.4)
 f.note='The two G03 lattice structures are orthographic views of the beam centerlines. The insets project the first bay on the x–z plane. Open circles mark shared member ends. The model has four fixed base nodes. Dimensions are taken from the input coordinates. Colors distinguish the legs, braces and crossbars. Source tables are listed below.'
 f.save()
