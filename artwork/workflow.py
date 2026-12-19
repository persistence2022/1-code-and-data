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
