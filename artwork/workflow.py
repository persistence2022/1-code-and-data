from engine import *
from mechanisms import knee
from structural import tower,members
from timings import names,colors,faces,marks
MAX=525
def link(f,pts,c=slate,w=1.28):

 old=f.role;f.sect('connector');f.path(pts,c,w);f.ops[-1]['arrow']=True;f.sect(old)
def head(f,i,x,y,txt,w=PW,h=140):
 f.panel(i,x,y,w,h);f.text(x+24,y+8,txt,13.4,ink,'left','b')
def source(j,beta):
 ch=['My','Mz'][j];spec=csv('results/core/spectra');n=csv('results/core/nodes');d=csv('results/core/domains')
 s=spec[spec.Channel==ch].sort_values('Range');a=d[(d.Factor==beta)&(d.SourceChannel==ch)].iloc[0]
 nodes=n[n.RepID==a.RepID].sort_values('Range')
 x=s.Range.to_numpy()/1e6;y=s.Count.to_numpy();xx=nodes.Range.to_numpy()/1e6;yy=nodes.Count.to_numpy()
 l=knee/a.AUpper/1e6;h=knee/a.ALower/1e6
 for power,one,two in [(5,x<=l,xx<=l),(3,x>=h,xx>=h)]:
  np.testing.assert_allclose(y[one].sum(),yy[two].sum(),rtol=1e-13)
  np.testing.assert_allclose(np.dot(y[one],x[one]**power),np.dot(yy[two],xx[two]**power),rtol=1e-13)
 one=(x>l)&(x<h);two=(xx>l)&(xx<h);assert one.sum()==a.InternalNodes
 np.testing.assert_allclose([x[one],y[one]],[xx[two],yy[two]],rtol=1e-12)
 return x,np.log10(y),xx,np.log10(yy),l,h
def fixed(f,pr,small=1):
 old=f.gr;f.group(old+' / Fixed supports')
 for a in [1,-1]:
  for b in [1,-1]:
   x,y,_=pr([a*9.28077650307344,b*9.28077650307344,0])
   f.line(x-2.9*small,y,x+2.9*small,y,ink,.85*small)
   for j in [-1,0,1]:f.line(x+j*1.9*small,y+.25,x+(j*1.9-1.25)*small,y+2*small,ink,.57*small)
 f.group(old)
def inputs(f):
 head(f,2,0,0,'Tower and load spectra')
 f.group('b / N–G03')
 proj=tower(f,'N',43,131,92,angle=26,el=9,pen=1.08,top=True);fixed(f,proj)
 f.text(43,22.5,'87.5 m',10.35,blue)
 f.text(43,146,'N–G03',10.1,ink)
 f.group('b / Moment ranges')
 f.text(78,81,'log_{10} ~n~',10.8,ink,rot=-90)
 for j in (0,1):
  x,y=source(j,.5)[:2];c=channel[j];xmax=[165,15.5][j]
  b=71+j*60;left=99;right=241
  a=Ax(f,(left,b-34,right-left,34),(0,xmax),(-2,10))
  f.group('b / '+['Bending','Torsion'][j])
  f.line(left,b,right,b,slate,.65);f.line(left,b-34,left,b,slate,.65)
  for yy in (-2,10):
   f.line(left-1.65,a.Y(yy),left,a.Y(yy),slate,.55);f.text(left-3.3,a.Y(yy),fmt(yy),8.9,slate,'right')
  for xx,yy in zip(x,y):a.stem(xx,yy,-2,c,.70)
  f.text(left+13,b-42,channels[j],11.75,c)
  f.text(right,b-42,str(len(x))+' ranges',10.25,c,'right','b')
  f.text(left,b+7,'0',9.1,slate)
  for v in ([80,160]if j==0 else [7.5,15]):
   f.line(a.X(v),b,a.X(v),b+2.4,slate,.55)
   f.text(a.X(v),b+7,fmt(v),9.05,slate)
 f.text(170,148,'~r~ (MN m)',10.4)
 link(f,[(246,81),(270,81)],green,1.48)
def law(f):
 head(f,3,271,0,'Stress transfer and damage',254)
 f.group('c / Constitutive relation')
 a=Ax(f,[299,36,116,85],(-1,1),(-5,3))
 f.line(a.l,a.b,a.r+2,a.b,slate,.75);f.line(a.l,a.t-2,a.l,a.b,slate,.75)
 a.curve([-1,0],[-5,0],blue,1.83);a.curve([0,1],[0,3],orange,1.83)
 f.line(a.X(0),a.Y(0),a.X(0),a.b,grey,.73,dot)
 f.line(a.l,a.Y(0),a.X(0),a.Y(0),grey,.73,dot)
 f.circ(a.X(0),a.Y(0),2.57,ink,paper,.78)
 f.text(284,78,'ln [~N~_{k} ~g~(~s~)]',10.85,ink,rot=-90)
 f.text(a.mid,136,'ln (~s~/~s~_{k})',10.85)
 f.text(322,51,'~m~_{L} = 5',10.8,blue)
 f.text(395,75,'~m~_{H} = 3',10.8,orange)
 f.text(355,36,'Knee',9.7,ink)
 f.text(472,34,'~s~ = ~ar~',14,ink)
 f.text(472,58,'~g~(~s~) = (~s~/~s~_{k})^{~m~}/~N~_{k}',10.65,ink)
 f.line(430,75,517,75,grid,.72)
 f.text(472,92,'~D~(~a~) = ∑~n~_{~i~} ~g~(~ar~_{~i~})',10.65,ink)
 f.text(472,119,'d ln ~ρ~_{~D~}/d~x~',11.7,green)
 f.text(472,136,'= 2 Δ~f~_{L}',12.45,green)
def partition(f):

 f.group('b, c to d');f.pane=''
 link(f,[(133,155),(133,162),(262.5,162),(262.5,174)],slate,1.1)
 f.path([(396,155),(396,162),(262.5,162)],slate,1.1)
 head(f,4,0,178,'Exact compression over an interval',525,138)
 f.group('d / Sweep')
 f.text(433,186,'0 < ~a~_{L} < ~a~_{U}',12.4,ink)
 left,div1,div2,right=10,175,350,515
 for l,r,c in zip([left,div1,div2],[div1,div2,right],[paleB,paleG,paleO]):f.rect(l,229,r-l,41,c)
 link(f,[(div2,219),(div1,219)],green,1.33)
 f.text(262.5,205,'~s~_{k}/~a~  as  ~a~  increases',10.7,green)
 f.text(div1-4,215,sk+'/'+au,11,ink,'right');f.text(div2+4,215,sk+'/'+al,11,ink,'left')
 f.line(div1,223,div1,272,blue,.87);f.line(div2,223,div2,272,orange,.87)
 f.line(left,262,right,262,slate,.62)
 for k,(u,v,col,loc) in enumerate(zip([left,div1,div2],[div1,div2,right],support,[[.11,.26,.43,.53,.70,.87,1.],[.10,.29,.43,.56,.66,.84,.93],[0.,.09,.31,.51,.69,.86]])):
  f.group(['d / Low tail','d / Interior','d / High tail'][k])
  hts=[[25,14,20,11,24,14,21],[20,11,18,14,23,9,17],[18,24,13,21,15,9]][k]
  for i,(v1,y)in enumerate(zip(loc,hts)):
   xp=u+(v-u)*v1
   f.line(xp,262,xp,262-y,col,1.12);f.circ(xp,262-y,2.18,col)
  xx=(u+v)/2
  f.text(xx,282,['Low tail','Interior crossings','High tail'][k],11.9,col,f='b')
  f.text(xx,301,['∑~n~_{~i~} ~r~_{~i~}^{5}','Each weight  ~n~_{~i~}','∑~n~_{~i~} ~r~_{~i~}^{3}'][k],12.7,col)
 f.text(520,262,'~r~',10.7)
 link(f,[(131,312),(131,326)],green,1.34)
def example(f):
 head(f,5,0,330,'Reweight the tails')
 f.group('e / Retained weights')
 x,y,xx,yy,l,h=source(0,.5);assert len(xx)==12
 f.text(215,338,'94 → 12',14.1,green,f='b')
 f.text(57,360,channels[0]+',  ~β~ = 0.5',10.85)
 f.leg(173,360,[('Full',grey,'o','point'),('Retained',ink,'o','point',paper)],sz=9.55,gap=9)
 a=Ax(f,[36,374,209,66],(-3,166),(-2,10));a.vspan(l,h,paleG)
 a.frame([0,40,80,120,160],[-2,2,6,10],'~r~ (MN m)','log_{10} ~n~',ty=9,tx=9.1,xsz=10.5,ysz=10.3,yto=27,xto=22)
 a.dots(x,y,grey,'o',1.01,grey,.22)
 for xp,yp in zip(xx,yy):
  col=blue if xp<=l else orange if xp>=h else green
  f.circ(a.X(xp),a.Y(yp),1.85,paper,col,.95)
 f.text(207,384,'2 + 8 + 2',11.2,ink,f='b')
 f.text(207,400,'≤ ~K~ + 4',11.15,ink)
 link(f,[(251,401),(269,401)],green,1.42)
def route(f):
 head(f,6,271,330,'Check each request',254)
 f.group('f / Reuse test')
 f.rect(342,355,110,28,verylight,slate,.82)
 f.eq(397,369,'~I~ ⊆ [~a~_{L}, ~a~_{U}] ?','interval',12.1)
 link(f,[(342,369),(327,369),(327,395)],green,1.2)
 link(f,[(452,369),(467,369),(467,395)],orange,1.2)
 f.text(308,381,'Yes',10.95,green,f='b');f.text(485,381,'No',10.95,orange,f='b')
 f.rect(274,398,106,25,paleG);f.rect(414,398,106,25,paleO)
 f.text(327,410.5,'Compressed',11.35,green,f='b')
 f.text(467,410.5,'Full spectrum',11.35,orange,f='b')
 f.path([(327,423),(327,436),(397,436)],green,1.15)
 f.path([(467,423),(467,436),(397,436)],orange,1.15)
 link(f,[(397,436),(397,447)],slate,1.12)
 f.text(397,459,'Damage or endpoint bounds',11.85,ink,f='b')
def validate(f):
 f.group('f to g');link(f,[(397,470),(397,482)],slate,1.2)
 f.line(2,485,523,485,grey,.66)
 head(f,7,0,490,'Verification and use',525,92)
 f.group('g / Demand');f.text(373,498,'Direct summation as reference',10.45,slate)

 u=np.fromfile(study/'inputs/archive/archive_my_timehistories.f64le',dtype='<f8',count=482).reshape(-1,2)
 np.testing.assert_allclose(np.diff(u[:,0]),.05,atol=1e-12)
 f.group('g / Tower variants')
 for typ,x in [('N',14),('X3',37)]:tower(f,typ,x,558,42,pen=.63)
 f.text(56,525,'12 variants',11.35,ink,'left','b')
 f.text(56,541,'36 unit-load solutions',9.5,slate,'left')
 f.text(56,556,'144 queries',10.15,ink,'left')
 f.line(167,516,167,558,grid,.72)
 f.group('g / Histories')
 a=Ax(f,[178,522,50,30],(0,12),(np.min(u[:,1]),np.max(u[:,1])))
 a.curve(u[:,0]-u[0,0],u[:,1],blue,.77)
 f.text(236,525,'342 histories',11.35,ink,'left','b')
 f.text(236,541,'62 strata',9.85,slate,'left')
 f.text(236,556,'25 intervals',10.15,ink,'left')
 f.line(335,516,335,558,grid,.72)
 f.group('g / Timing')
 v=csv('results/efficiency/known_144_query_summary').set_index('Method').loc[names]
 for j,y in enumerate(v.QueryMedianSeconds):
  f.rect(346,519+5.72*j,45*y/v.QueryMedianSeconds.max(),3.15,colors[j])
 f.text(399,525,'7 methods',11.35,ink,'left','b')
 f.text(399,541,'2 × 21 paired trials',9.85,slate,'left')
 f.text(399,556,'Time and storage',10.15,ink,'left')
def transfer(f):
 from projection_plots import tables
 f.source={'a':'../projection/results/increment_trace.csv. N–G01, first brace location, midpoint thicknesses. The curve shows nominal stress relative to its starting value over the first second of record 1. Orange points are the interior times selected by the increment test. The record continues beyond this excerpt.',**f.source}
 head(f,1,0,0,'Recover stress cycles after a change in thickness',525,92)
 f.group('a / Reuse directions')
 f.text(7,34,'Proportional response',11.2,green,'left','b')
 f.text(7,66,'New direction',11.2,ink,'left','b')
 link(f,[(124,34),(149,34)],green,1.18)
 f.text(155,34,'Scale the stored ranges',11.05,ink,'left')
 link(f,[(85,66),(106,66)],slate,1.18)
 f.text(138,59,'Test scaled',10.05,ink)
 f.text(138,72,'vector',10.05,ink)
 link(f,[(166,66),(178,66),(178,54),(197,54)],green,1.1)
 link(f,[(166,66),(178,66),(178,78),(197,78)],orange,1.1)
 f.text(201,54,'Pass',10.1,green,'left','b')
 f.text(201,78,'Fail',10.1,orange,'left','b')
 f.text(241,54,'Retained samples',10.2,ink,'left')
 f.text(241,78,'All samples',10.2,ink,'left')
 f.path([(318,54),(329,54),(329,78),(318,78)],slate,1)
 link(f,[(329,66),(343,66)],slate,1.15)
 f.text(367,59,'Project',10.45,ink,f='b');f.text(367,72,'and count',10.45,ink,f='b')
 link(f,[(396,66),(411,66)],slate,1.13)
 f.group('a / First second at the brace')
 data=tables('F01',['increment_trace'])['increment_trace']
 v=np.r_[0.,data.MidMPa.values.cumsum()];ts=np.r_[0,data.Seconds.values]
 ax=Ax(f,[421,36,90,36],(0,1),(v.min(),v.max()))
 ax.curve(ts,v,blue,1.15)
 for i in data.loc[data.Retain,'Increment']:
  f.circ(ax.X(ts[i]),ax.Y(v[i]),2.33,orange,paper,.55)
 f.text(466,23,'Stress change',10.45,ink,f='b')
 f.text(421,82,'0',9.5,slate);f.text(511,82,'1 s',9.5,slate)
 f.line(2,93,523,93,grey,.65)
def F01():
 f=Fig('F01',666)
 f.source={'b':'results/geometry/N_G03/geometry_elements.csv, results/core/spectra.csv. The lattice is shown up to 81.9 m. The separate section mark is at 87.5 m. Both spectra span −2 to 10 in log10 cycle weight.','c, d':'Main manuscript, Eqs. (1), (2), (8), (11) and (12). The ranges in (d) illustrate set membership. Spacing and weights are schematic, with both boundaries assigned to the tails.','e, f':'results/core/domains.csv and nodes.csv, My_Domain0.5. The shaded region is the open interior. The plot uses the two extreme ranges of each tail and eight interior ranges at their calculated coordinates. Panel (f) applies the containment rule in Eq. (17).','g':'results/geometry/{N,X3}_G03/geometry_elements.csv. inputs/archive/archive_my_timehistories.f64le, record 1, first 241 samples at 0.05 s, time relative to the first sample. results/efficiency/known_144_query_summary.csv, first-session median query times ordered as in Fig. S8a. Two sessions each used 21 paired repetitions. The three small glyphs represent the test families.'}
 f.note='A change in the direction of the influence vector requires projection of the simultaneous loads before rainflow counting. The coefficient test admits any common positive multiple in the box. The synchronized samples come from 342 simulated records at 87.5 m. Once a direction is fixed, damage varies with one positive coefficient. The two 20-year spectra illustrate the fixed-direction calculation. The separate study of spectrum shape uses the same records at 11.5 m. The logarithmic derivative applies between crossings.'
 transfer(f)
 idx=len(f.ops)
 inputs(f);law(f);partition(f);example(f);route(f);validate(f)
 for obj in f.ops[idx:]:
  if 'y' in obj:obj['y']+=100
  if 'pts' in obj:
   for point in obj['pts']:point[1]+=100
 for k in 'bcdefg':
  x,y,w,h=f.panels[k];f.panels[k]=(x,y+100,w,min(h,f.h-y-100))
 f.save()

def GA():
 f=Fig('GA',388)
 f.note='Exact preservation of fatigue damage as a positive transfer coefficient varies. The original and compressed spectra have nonnegative weights and share the same continuous two-slope stress–life law. Panel (b) illustrates bending at width factor 0.5. Panel (c) evaluates both channels at width factor 3. All plots are original vector objects.'
 f.source={'a':'results/geometry/N_G03/geometry_elements.csv, centerline coordinates of the 81.9 m lattice. The section mark refers to height 87.5 m. Lower diagram, Eq. (2) in logarithmic coordinates.','b':'results/core/spectra.csv, domains.csv and nodes.csv. My_Domain0.5. The two spectra use the same horizontal and vertical scales. Shading marks the interior. Tail and interior counts are 64, 8, 22 before compression and 2, 8, 2 afterward. Logarithmic cycle weights are drawn from −2 to 10.','c':'results/core/combined_domain_summary.csv, results/core/evaluations.csv. For both spectra at width factor 3, the intervals cover 76 of 96 My queries and 48 of 48 Mz queries. Storage is for the compressed spectra and bounds alone, excluding backup arrays. The other 20 queries use the full spectrum.'}
 f.group('Title');f.text(5,13,'When does compression preserve tower fatigue damage?',17.8,ink,'left','b');f.line(5,30,520,30,grey,.64)
 f.panel(1,3,36,115,231);f.text(26,44,'Tower loads',12.9,ink,'left','b')
 f.group('a / Lattice')
 proj=tower(f,'N',53,168,90,angle=25,el=10,pen=1.09,top=True);fixed(f,proj)
 f.text(53,61,'87.5 m',10.5,slate)
 f.text(53,187,'~s~ = ~ar~',13,ink)
 link(f,[(86,125),(108,125)],slate,1.37)
 f.group('a / Damage per cycle')
 a=Ax(f,[23,205,75,42],(-1,1),(-5,3))
 f.line(a.l,a.b,a.r,a.b,slate,.72);f.line(a.l,a.b,a.l,a.t,slate,.72)
 a.curve([-1,0],[-5,0],blue,1.65);a.curve([0,1],[0,3],orange,1.65)
 f.circ(a.X(0),a.Y(0),2.13,ink)
 f.text(8,225,'ln [~N~_{k} ~g~(~s~)]',9.7,ink,rot=-90);f.text(64,257,'ln (~s~/~s~_{k})',10.3,ink)
 f.text(37,217,'5',11.5,blue,f='b');f.text(86,228,'3',11.5,orange,f='b')
 f.panel(2,119,36,234,231);f.text(143,44,'Which ranges matter?',12.9,ink,'left','b')
 f.group('b / Numerical example')
 x,y,xx,yy,l,h=source(0,.5);clamp=lambda v:blue if v<=l else orange if v>=h else green
 f.text(173,64,'94 ranges',11.25,ink,f='b')
 f.text(307,64,channels[0]+', ~β~ = 0.5',11,ink)
 for i,(xt,yt)in enumerate([(x,y),(xx,yy)]):
  b=[133,217][i];a=Ax(f,[140,b-56,205,56],(-2,165),(-2,10))
  f.group('b / '+['Full','Retained'][i])
  a.vspan(l,h,paleG);f.line(a.l,b,a.r,b,slate,.69);f.line(a.l,a.t,a.l,b,slate,.69)
  f.text(a.l-21,b-28,'log_{10} ~n~',9.8,slate,rot=-90)
  for yy1 in (-2,4,10):
   f.line(a.l-1.7,a.Y(yy1),a.l,a.Y(yy1),slate,.58);f.text(a.l-3.35,a.Y(yy1),fmt(yy1),8.95,slate,'right')
  for xp,yp in zip(xt,yt):
   c=clamp(xp);a.stem(xp,yp,-2,c,.72 if not i else 1.05)
   f.circ(a.X(xp),a.Y(yp),.76 if not i else 1.49,c if not i else paper,c,.28 if not i else .91)
  if i==1:
   for v in (0,40,80,120,160):
    f.line(a.X(v),b,a.X(v),b+2,slate,.62);f.text(a.X(v),b+8,str(v),9.45,ink)
   f.text(174,241,'12 ranges',11.3,green,f='b');f.text(304,241,'~r~ (MN m)',10.8,ink)
  else:
   for k,(xxp,val,c)in enumerate([(176,'64 → 2',blue),(260,'8 → 8',green),(316,'22 → 2',orange)]):
    f.text(xxp,146,val,11.55,c,f='b')
 f.group('b / Exactness conditions')
 for u,c,val in [(162,blue,'∑~n~_{~i~} ~r~_{~i~}^{5}'),(239,green,'Each ~n~_{~i~}'),(318,orange,'∑~n~_{~i~} ~r~_{~i~}^{3}')]:
  f.text(u,258,val,12,c)
 link(f,[(348,125),(363,125)],slate,1.35)
 f.panel(3,368,36,157,230);f.text(392,44,'Reuse test',12.9,ink,'left','b')
 f.group('c / Joint evaluation')
 t=csv('results/core/combined_domain_summary');v=t[t.Factor==3].iloc[0]
 assert (v.Accepted,v.Queries,v.Bytes,v.PooledBytes)==(124,144,1920,2784)
 assert abs(v.MaxAcceptedRelError/8.881784197001252e-16-1)<1.e-11
 f.text(414,64,'12 variants',11.1,slate);f.text(491,64,beta+' = 3',11,ink)
 f.text(445,88,'124 / 144',19.2,green,f='b')
 f.text(445,106,'inside the reuse intervals',11.0,ink)
 f.rect(378,119,134,8,grey);f.rect(378,119,134*v.Accepted/v.Queries,8,green)
 f.text(445,140,'20 use the full spectrum',10.35,slate)
 f.text(445,162,'Max. relative error in 124 queries',10.15,ink)
 f.eq(445,179,'8.88 × 10^{−16}','error',13.45,green)
 f.line(378,195,512,195,grid,.71)
 f.text(445,209,'Storage without backup',10.55,ink)
 f.text(445,231,'31.0 % less',16.9,green,f='b')
 f.text(445,252,'2 784 → 1 920 bytes',11.15,ink)
 f.group('Common conditions');f.line(5,272,520,272,grey,.62)
 f.text(262.5,286,'Keep each interior weight and one power sum per tail',12.4,ink,f='b')
 f.text(168,304,'Fixed load direction and a two-slope law',10.8,slate)
 f.text(385,304,'Interior   ~s~_{k}/~a~_{U} < ~r~ < ~s~_{k}/~a~_{L}',10.55,green)
 f.line(5,319,520,319,grey,.65)
 f.panel(4,3,327,518,61)
 f.text(26,335,'When the influence vector changes direction',12.9,ink,'left','b')
 f.text(28,360,'6 synchronized loads',10.95,ink,'left')
 link(f,[(126,360),(146,360)],slate,1.2)
 f.text(158,360,'Retain possible reversals',11.2,green,'left','b')
 link(f,[(280,360),(302,360)],slate,1.2)
 f.text(308,360,'Project and count',11,ink,'left')
 f.line(393,327,393,382,grid,.85)
 f.text(456,338,'53.80%',16,green,f='b')
 f.text(456,357,'of samples kept',10.6,ink)
 f.text(456,376,'4 locations per model',10.4,slate)
 f.text(29,377,'12 midpoint models, 342 records, identical cycle counts',10.5,slate,'left')
 from projection_plots import tables
 dd=tables('GA',['joint_response'])['joint_response']
 assert dd.MaxRelativeError.max()<1.e-10 and len(dd)==16416
 assert abs(dd.Stored.sum()/dd.Rows.sum()-.5380)<.00005
 f.source['d']='../projection/results/joint_response.csv, sample_groups.csv. For each of 12 tower pairs the four fixed locations use a common set of samples from 342 simulated histories. The fraction pools sampling times within these groups. Each location uses the actual midpoint coefficients. MATLAB independently compared cycle ranges, means and counts.'
 f.note+=' The direction test in (d) precedes range compression when the relative contributions of the six loads change.'
 f.save()
