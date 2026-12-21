from engine import *
from mechanisms import knee
from structural import tower,members
from timings import names, colors
from projection_plots import tables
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
 head(f,2,0,0,'20-year moment spectra')
 f.group('b / N–G03')
 proj=tower(f,'N',40,131,81,angle=26,el=9,pen=1.11)
 fixed(f,proj)
 f.group('b / Rigid links and loading node')
 model=json.loads((study/'inputs/geometry/N_G03/model.json').read_text(encoding='utf-8-sig'))
 cut=model['key_nodes']['cut']
 node=lambda j:model['nodes'][j-1]
 assert abs(node(cut)[2]-87.5)<1e-7
 x0,y0,_=proj(node(cut))
 for j in model['key_nodes']['lattice_top']:
  assert {'master':cut,'slave':j} in model['rigid_links']
  assert abs(node(j)[2]-81.9)<1.e-7
  xx,yy,_=proj(node(j))
  f.line(x0,y0,xx,yy,slate,.91)
  f.circ(xx,yy,.99,ink)
 f.circ(x0,y0,2.03,paper,blue,1.15)
 f.text(40,23,'Applied at',9.65,slate)
 f.text(40,36,'87.5 m',10.6,blue,f='b')
 f.text(40,146,'N–G03',10.1,ink)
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
 head(f,3,271,0,'Transfer and fatigue damage',254)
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
 f.text(354,39,'Knee',10.2,ink)
 f.text(472,34,'~s~ = ~ar~',14,ink)
 f.text(472,58,'~g~(~s~) = (~s~/~s~_{k})^{~m~}/~N~_{k}',10.65,ink)
 f.line(430,75,517,75,grid,.72)
 f.text(472,92,'~D~(~a~) = ∑~n~_{~i~} ~g~(~ar~_{~i~})',10.65,ink)
 f.text(472,119,'d ln ~ρ~_{~D~}/d ln ~a~',10.8,green)
 f.text(472,136,'= 2 Δ~f~_{L}',12.45,green)
def partition(f):

 f.group('b, c to d');f.pane=''
 link(f,[(133,155),(133,162),(262.5,162),(262.5,174)],slate,1.1)
 f.path([(396,155),(396,162),(262.5,162)],slate,1.1)
 head(f,4,0,178,'Partition the ranges for a fixed direction',525,138)
 f.group('d / Sweep')
 f.text(442,186,'0 < ~a~_{L} < ~a~_{U}',12.4,ink)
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
 head(f,5,0,330,'Reweight each tail')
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
 f.text(207,383,'2 + 8 + 2',11.2,ink,f='b')
 f.text(207,400,'≤ ~K~ + 4',11.15,ink)
 link(f,[(251,401),(269,401)],green,1.42)
def route(f):
 head(f,6,271,330,'Select the spectrum',254)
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
 f.text(397,459,'Damage and error bounds',11.85,ink,f='b')
def validation(f):
 f.group('f to g');link(f,[(397,470),(397,482)],slate,1.15)
 f.line(2,485,523,485,grey,.67)
 head(f,7,0,490,'Check accuracy, spatial coverage and cost',525,76)
 f.text(518,498,'Add 64 angles at each candidate end',10.2,slate,'right')
 f.group('g / Structural coverage')
 d=csv('results/core/combined_domain_summary')
 t=d[d.Factor==3].iloc[0]
 assert (int(t.Accepted),int(t.Queries))==(124,144)
 for typ,x in [('N',12),('X3',34)]:tower(f,typ,x,557,42,pen=.62)
 f.text(48,522,'12 variants',10.95,ink,'left','b')
 f.text(48,538,'124/144 inside',9.75,slate,'left')
 f.text(48,554,'~β~ = 3',10.2,green,'left')
 for x in (122,265,410):f.line(x,512,x,561,grid,.8)
 f.group('g / Sample retention')
 dat=tables('F01',['sample_groups','sample_records'])
 groups=dat['sample_groups'];records=dat['sample_records']
 fr=[groups.Kept.sum()/groups.N.sum(),records.Shared48.sum()/records.N.sum()]
 assert [round(100*v,2) for v in fr]==[53.80,95.64]
 f.text(193,522,'Samples retained',10.95,ink,f='b')
 for y,s,v,col in zip([538,554],['4 sites','48 sites'],fr,[green,slate]):
  f.text(130,y,s,9.75,ink,'left')
  f.rect(166,y-2.8,49,5.6,light)
  f.rect(166,y-2.8,49*v,5.6,col)
  f.text(257,y,('%.2f%%'%(100*v)),9.85,col,'right','b')
 f.group('g / Spatial coverage')
 bases=[study.parent,here.parent,Path(os.environ.get('FIG_SOURCE',str(here))).parent]
 file='spatial/results/records_grid_64.csv'
 fp=next((root/file for root in bases if (root/file).is_file()),None)
 if fp is None:raise FileNotFoundError(file)
 tab=pd.read_csv(fp)
 count=int((tab.gap_pool>0.05).sum())
 assert len(tab)==4104 and count==407
 f.text(337,522,'Static vs expanded search',10.6,ink,f='b')
 f.text(337,538,f'{count} of {len(tab):,} pairs',10.45,orange,f='b')
 f.text(337,554,'Peak shortfall > 5%',9.9,ink)
 f.group('g / Timing')
 v=csv('results/efficiency/known_144_query_summary').set_index('Method').loc[names]
 for j,y in enumerate(v.QueryMedianSeconds):
  f.rect(418,518+5.7*j,31*y/v.QueryMedianSeconds.max(),3.25,colors[j])
 f.text(455,522,'7 methods',10.95,ink,'left','b')
 f.text(455,538,'2 × 21 trials',9.75,slate,'left')
 f.text(455,554,'Time and bytes',9.75,slate,'left')

def transfer(f):
 head(f,1,0,0,'Count cycles and sum damage at each fixed site',525,92)
 f.text(519,8,'342 records  ·  6 channels labeled 87.5 m',10.6,slate,'right')
 f.group('a / Direction test')
 f.text(7,33,'Proportional response',11.2,green,'left','b')
 link(f,[(124,33),(150,33)],green,1.15)
 f.text(157,33,'Scale the stored ranges',11.05,ink,'left')
 f.text(7,66,'New direction',11.2,ink,'left','b')
 link(f,[(83,66),(98,66)],slate,1.15)
 f.rect(101,50,68,32,verylight,slate,.72)
 f.text(135,59,'Scaled vector',10.0,ink)
 f.text(135,72,'in box?',10.0,ink)
 f.line(169,66,181,66,slate,1.1)
 link(f,[(181,66),(181,54),(197,54)],green,1.1)
 link(f,[(181,66),(181,78),(197,78)],orange,1.1)
 f.text(201,54,'Yes',10.4,green,'left','b')
 f.text(201,78,'No',10.4,orange,'left','b')
 f.text(231,54,'Retained samples',10.2,ink,'left')
 f.text(231,78,'All samples',10.2,ink,'left')
 f.path([(310,54),(320,54),(320,78),(310,78)],slate,1)
 link(f,[(320,66),(339,66)],slate,1.1)
 f.text(365,59,'Project',10.55,ink,f='b');f.text(365,72,'and count',10.55,ink,f='b')
 f.group('a / First second at the brace')
 f.line(401,23,401,85,grid,.8)
 data=tables('F01',['increment_trace'])['increment_trace']
 v=np.r_[0.,data.MidMPa.values.cumsum()];ts=np.r_[0,data.Seconds.values]
 ax=Ax(f,[418,40,95,31],(0,1),(v.min(),v.max()))
 ax.curve(ts,v,blue,1.15)
 for i in data.loc[data.Retain,'Increment']:
  f.circ(ax.X(ts[i]),ax.Y(v[i]),2.33,orange,paper,.55)
 f.line(410,28,421,28,blue,1.15)
 f.text(425,28,'Stress',9.65,ink,'left')
 f.circ(464,28,2.25,orange)
 f.text(470,28,'Retained',9.65,ink,'left')
 f.text(418,82,'0',9.5,slate);f.text(513,82,'1 s',9.5,slate)
 f.line(2,93,523,93,grey,.65)

def F01():
 f=Fig('F01',666)
 f.source={
 'a':'../projection/results/increment_trace.csv and sample_records.csv. The N–G01 midpoint brace trace shows nominal stress relative to its initial value in the first second of record 1. Orange dots mark retained interior samples. At each fixed site, sum the weighted record damages before comparing sites.',
 'b':'inputs/geometry/N_G03/model.json and results/geometry/N_G03/geometry_elements.csv supply the rigid links, the loading node and lattice centerlines. The fixed base and top of the lattice are at 0 and 81.9 m. The two 20-year spectra in results/core/spectra.csv are applied separately at 87.5 m. The simulated channels labeled 80.5 m match the occupied cells under the counting convention in Section S8.6.',
 'c':'Main text, Eqs. (1), (2) and (8). The derivative with respect to log coefficient holds between knee crossings.',
 'd':'Main text, Eqs. (11) and (12). Schematic ranges, with both boundaries in the tails.',
 'e':'results/core/domains.csv and nodes.csv for bending at width factor 0.5. Two extreme ranges in each tail and eight interior ranges are shown at the computed coordinates.',
 'f':'The request interval must be contained in the prescribed coefficient interval. Outside it, use direct summation of the full spectrum.',
 'g':'results/core/combined_domain_summary.csv and results/geometry/{N,X3}_G03/geometry_elements.csv. Retention fractions use ../projection/results/sample_groups.csv and sample_records.csv. In ../spatial/results/records_grid_64.csv the shortfall is one minus the peak over static angles from both stages divided by the peak after adding 64 uniform angles at the same ends. Each of the 342 histories contributes one pair per revised design. Small bars show first-session median query times from results/efficiency/known_144_query_summary.csv in Fig. S8a order.'}
 f.note='A positive multiple of the new influence vector must lie in the tested box to use the reduced histories. The six synchronized loads are labeled 87.5 m. Separate 20-year spectra are used for the scalar stress law. For sample retention the four locations share one sequence per midpoint design. The 48 locations use a single common sequence. The spatial search uses complete histories on the revised designs with a resistance factor of one. Record peaks compare candidate sites for one record. For cumulative damage, first sum across records at each fixed site.'
 transfer(f)
 idx=len(f.ops)
 inputs(f);law(f);partition(f);example(f);route(f);validation(f)
 for obj in f.ops[idx:]:
  if 'y' in obj:obj['y']+=100
  if 'pts' in obj:
   for point in obj['pts']:point[1]+=100
 for k in 'bcdefg':
  x,y,w,h=f.panels[k];f.panels[k]=(x,y+100,w,min(h,f.h-y-100))
 f.save()

if __name__=='__main__':F01()
