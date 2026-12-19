import os,sys,math,re,json,subprocess
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor

here=Path(__file__).resolve().parent
study=Path(os.environ.get('FIG_STUDY',str(here.parent/'study')))
dest=Path(os.environ.get('FIG_BUILD',str(here/'drawings')));dest.mkdir(exist_ok=True,parents=True)
fonts=Path(os.environ.get('FIG_FONTS',str(Path(os.environ['WINDIR'])/'Fonts')))
for code,file in [('r','times'),('i','timesi'),('b','timesbd'),('bi','timesbi'),('m','cambria')]:
 if code!='m':fm.registerFont(TTFont(code,str(fonts/(file+'.ttf'))))
fm.registerFont(TTFont('cm',str(fonts/'cambria.ttc'),subfontIndex=1))
def csv(name):return pd.read_csv(study/(name+'.csv'),encoding='utf-8-sig',float_precision='round_trip')
@lru_cache(None)
def axdata(name):
 f=here/'series'/(name+'.json')
 raw=json.loads(f.read_text('utf8'))
 return {int(a['tile']):a for a in raw['axes'] if a.get('tile') is not None}
def ob(name,i,j=0):return axdata(name)[i]['children'][j]
def xy(name,i,j=0):
 ch=ob(name,i,j);return np.atleast_1d(np.array(ch['XData'],float)),np.atleast_1d(np.array(ch['YData'],float))
def clean(t):return str(t).replace('-','−')
def fmt(t):return clean('%g'%t)

ink='#183449'; black='#172E41'; slate='#4F6678'; muted='#708493'; grey='#8FA3B1'
grid='#DCE5EB'; paper='#FFFFFF'; verylight='#F5F8FA'; light='#E8F0F5'
blue='#176FA4'; orange='#C35A17'; green='#007D70'; purple='#7B529C'; rose='#B23B69'
gold='#AC7607'; sky='#418FAE'; greyblue='#53728A'; teal='#007D70'; red='#BA4230'
paleB='#E5F0F7'; paleG='#E1F2EE'; paleO='#FBEBDC'; paleP='#F2EBF7'
support=[blue,green,orange]; channel=[blue,orange]; channels=['~M~_{~y~}','~M~_{~z~}']
point=[blue,orange,green]; dash=[4.6,2.6];dot=[1.25,2.1];dd=[5.6,2.2,1.3,2.2];long=[7,3]
beta='~β~';alpha='~α~';a0='~α~_{0}';ra='~ρ~_{A}';rho='~ρ~_{~D~}';fl='~f~_{L}';df='Δ~f~_{L}';gam='~γ~_{M}';sk='~s~_{k}';au='~a~_{U}';al='~a~_{L}';uun='MPa/(MN m)';ua='~a~ ('+uun+')'
lw=1.25; refw=.87; axesw=.72;hair=.45
TS=9.6; LS=10.85; KS=9.7; PS=13.5; NS=9.4
CM=525; GW=13;PW=(CM-GW)/2
def blend(a,b,x):
 u=lambda c:[int(c[i:i+2],16) for i in (1,3,5)]
 return '#'+''.join('%02X'%round((1-x)*i+x*j) for i,j in zip(u(a),u(b)))
def p10(n):return '10^{'+fmt(n)+'}' if n!=0 else '1'
def tk(powers):return [10.**i for i in powers],[p10(i) for i in powers]
def limax(v):return np.array(v,dtype=float)
def plain(s):
 return re.sub(r'[~{}_^*]','',str(s))
def tpieces(t,size,style='r'):

 if not isinstance(t,str):t=str(t)
 res=[];bot=0;ix=0
 while ix<len(t):
  c=t[ix];shift=0;scale=1.0;face=style
  if c in ('_','^') and ix+1<len(t) and t[ix+1]=='{':
   k=t.index('}',ix+2);s=t[ix+2:k];scale=.74;shift=(.21 if c=='_' else -.39)*size;ix=k+1
   if '~' in s:face='bi' if style=='b' else 'i';s=s.replace('~','')
  elif c in ('~','*'):
   k=t.index(c,ix+1);face=('bi'if style=='b'else'i')if c=='~'else'b';s=t[ix+1:k];ix=k+1
  else:
   k=ix+1
   while k<len(t) and t[k] not in '~*^_':k+=1
   s=t[ix:k];ix=k
  if s:
   sz=size*scale
   absent=[c for c in s if ord(c) not in fm.getFont(face).face.charToGlyph]
   if absent and all(ord(c) in fm.getFont('cm').face.charToGlyph for c in absent):face='cm'
   elif absent:raise ValueError(f'Missing glyph: {absent} in {s}')
   w=fm.stringWidth(s,face,sz);res.append([s,face,sz,bot,shift,w]);bot+=w
 return res
def measure(s,z=KS,f='r'):return sum(q[-1] for q in tpieces(str(s),z,f))
def norm(pts):return [[float(v)for v in t]for t in pts]
def aseg(a,b):return [(a[0],a[1]),(b[0],b[1])]
class Fig:
 def __init__(self,name,h,w=CM):
  self.name=name;self.h=h;self.w=w;self.ops=[];self.gr='drawing';self.note='';self.role='ink';self.panels={};self.pane='';self.source={}
 def group(self,g):self.gr=g
 def sect(self,s):self.role=s
 def add(self,typ,**kw):self.ops.append(dict(kind=typ,g=self.gr,role=self.role,panel=self.pane,**kw))
 def rect(self,x,y,w,h,fill=None,stroke=None,width=axesw,ds=None):
  if w<0:x+=w;w=-w
  if h<0:y+=h;h=-h
  if w and h:self.add('rect',x=x,y=y,w=w,h=h,fill=fill,stroke=stroke,width=width,ds=ds)
 def circ(self,x,y,r,fill=None,stroke=None,width=.75):
  if r>0:self.add('circ',x=x,y=y,r=r,fill=fill,stroke=stroke,width=width,ds=None)
 def path(self,pts,c=ink,width=lw,ds=None,fill=None,closed=False):
  if len(pts)>=2:self.add('path',pts=norm(pts),stroke=c,width=width,ds=ds,fill=fill,closed=closed)
 def line(self,x1,y1,x2,y2,c=ink,width=lw,ds=None):
  if abs(x1-x2)+abs(y1-y2)>1e-7:self.path([(x1,y1),(x2,y2)],c,width,ds)
 def arrow(self,x1,y1,x2,y2,c=ink,width=1.35,head=5,ds=None):
  L=math.hypot(x2-x1,y2-y1);dx=(x2-x1)/L;dy=(y2-y1)/L
  x3=x2-head*dx;y3=y2-head*dy
  self.line(x1,y1,x3+.5*dx,y3+.5*dy,c,width,ds)
  self.path([(x2,y2),(x3+head*.5*dy,y3-head*.5*dx),(x3-head*.5*dy,y3+head*.5*dx)],None,0,None,c,True)
 def sym(self,x,y,m='o',c=blue,r=2.3,face=None,width=.85):
  if not m or m=='none':return
  bg=face or c
  if m in ('o','circle'):self.circ(x,y,r,bg,c,width);return
  if m in ('s','square'):r*=.89;self.rect(x-r,y-r,2*r,2*r,bg,c,width);return
  if m in ('^','v','>','<','triangle'):
   r*=1.35
   a={'^':-90,'v':90,'>':0,'<':180}.get(m,-90)
   t=[(x+r*math.cos(math.radians(a+120*j)),y+r*math.sin(math.radians(a+120*j)))for j in range(3)]
  elif m in ('d','diamond'):r*=1.18;t=[(x,y-r),(x+r,y),(x,y+r),(x-r,y)]
  elif m in ('x','+','|','-'):
   if m=='x':self.line(x-r,y-r,x+r,y+r,c,width);self.line(x-r,y+r,x+r,y-r,c,width)
   else:
    if m!='-':self.line(x,y-r,x,y+r,c,width)
    if m!='|':self.line(x-r,y,x+r,y,c,width)
   return
  elif m=='h':t=[(x+1.1*r*math.cos(j*math.pi/3),y+1.1*r*math.sin(j*math.pi/3))for j in range(6)]
  else:raise ValueError(m)
  self.path(t,c,width,None,bg,True)
 def text(self,x,y,t,size=LS,c=ink,al='center',f='r',rot=0,mathkey=''):
  t=str(t)
  if not t:return
  runs=tpieces(t,size,f);W=sum(p[-1]for p in runs)
  self.add('text',x=x,y=y,t=t,z=size,c=c,al=al,f=f,rot=rot,runs=runs,tw=W,eq=mathkey)
 def eq(self,x,y,t,key,size=LS,c=ink,al='center',rot=0):self.text(x,y,t,size,c,al,'r',rot,key)
 def panel(self,i,x,y,w=PW,h=160):
  self.pane=chr(96+i);self.group(self.pane);self.panels[self.pane]=(x,y,w,h)
  self.sect('letter');self.text(x+2,y+8,'('+self.pane+')',PS,black,'left','b');self.sect('ink')
 def leg(self,x,y,items,al='center',sz=KS,gap=10,sample=14,check=None):

  old=self.role;self.sect('key');lengths=[]
  for item in items:
   kind=(item[3] if len(item)>3 else None)
   w=0 if kind=='text' else (7.5 if kind in ('point','patch','whisker') else sample)
   lengths.append((w,measure(item[0],sz)))
  W=sum(a+b+(3.4 if a else 0)for a,b in lengths)+gap*(len(items)-1)
  if check and W>check:print('LEGEND',self.name,self.pane,W,'>',check,[k[0]for k in items])
  xp=x-(W/2 if al=='center' else W if al=='right' else 0)
  for item,(a,b) in zip(items,lengths):
   t,c,m,d,face,wt,r=(list(item)+[None]*6)[:7]
   c=c or ink;rr=r or 2.05
   if d=='patch':self.rect(xp,y-3.3,a,6.6,c,face,.55)
   elif d=='whisker':
    self.line(xp+a/2,y-4,xp+a/2,y+4,c,.8);self.line(xp+.8,y-4,xp+a-.8,y-4,c,.8);self.line(xp+.8,y+4,xp+a-.8,y+4,c,.8)
   elif d not in ('point','text'):self.line(xp,y,xp+a,y,c,wt or lw,d)
   if m:self.sym(xp+a/2,y,m,c,rr,face,.88)
   if a:xp+=a+3.4
   self.text(xp,y,t,sz,c if d=='text' else ink,'left');xp+=b+gap
  self.sect(old);return W
 def save(self,scale=2,preview=True):
  path=dest/self.name
  def conv(q):
   if isinstance(q,(np.integer,np.floating)):return q.item()
   if isinstance(q,np.ndarray):return q.tolist()
   raise TypeError(type(q))
  path.with_suffix('.json').write_text(json.dumps(vars(self),ensure_ascii=False,default=conv,allow_nan=False,separators=(',',':')),encoding='utf8')
  savepdf(self,path.with_suffix('.pdf'))
  if preview:render(path.with_suffix('.pdf'),path,scale)
  print(self.name,'size',self.w,self.h,'elements',len(self.ops))
def savepdf(fig,f):
 can=Canvas(str(f),pagesize=(fig.w,fig.h),pageCompression=1,invariant=1,initialFontName='r')
 can.setAuthor('');can.setCreator('Scientific figure source');can.setTitle(fig.name)
 can.setLineJoin(1);can.setLineCap(0)
 for o in fig.ops:
  k=o['kind']
  if k=='text':
   can.saveState();can.translate(o['x'],fig.h-o['y']);can.rotate(-o['rot']);can.setFillColor(HexColor(o['c']))
   x0=-o['tw']*dict(left=0,center=.5,right=1)[o['al']]
   for s,face,sz,x,dy,w in o['runs']:
    can.setFont(face,sz);can.drawString(x+x0,-dy-o['z']*.308,s)
   can.restoreState();continue
  can.setDash(o.get('ds')or [])
  a=o['stroke'];b=o['fill']
  if a:can.setStrokeColor(HexColor(a));can.setLineWidth(o['width'])
  if b:can.setFillColor(HexColor(b))
  kw={'stroke':int(bool(a)),'fill':int(bool(b))}
  if k=='rect':can.rect(o['x'],fig.h-o['y']-o['h'],o['w'],o['h'],**kw)
  elif k=='circ':can.circle(o['x'],fig.h-o['y'],o['r'],**kw)
  elif k=='path':
   p=can.beginPath()
   for j,(x,y)in enumerate(o['pts']):(p.moveTo if not j else p.lineTo)(x,fig.h-y)
   if o['closed']:p.close()
   can.drawPath(p,**kw)
  else:raise ValueError(k)
 can.showPage();can.save()
def render(path,prefix,scale=2):
 pp=Path(os.environ.get('PDFTOPPM',''))
 if pp.is_file():subprocess.run([str(pp),'-r',str(int(72*scale)),'-png','-singlefile',str(path),str(prefix)],check=True)


class Ax:
 def __init__(self,f,box,xl,yl,lx=False,ly=False):
  self.f=f;self.l,self.t,self.w,self.h=box;self.b=self.t+self.h;self.r=self.l+self.w
  self.xl=xl;self.yl=yl;self.lx=lx;self.ly=ly;self.mid=self.l+self.w/2;self.my=self.t+self.h/2
  self.x0,self.x1=np.log10(xl) if lx else xl;self.y0,self.y1=np.log10(yl) if ly else yl
 def X(self,x):
  if self.lx:x=np.log10(x)
  return self.l+(x-self.x0)*self.w/(self.x1-self.x0)
 def Y(self,y):
  if self.ly:y=np.log10(y)
  return self.b-(y-self.y0)*self.h/(self.y1-self.y0)
 def label(self,x,y,t,z=NS,c=ink,al='center',dx=0,dy=0,f='r'):self.f.text(self.X(x)+dx,self.Y(y)+dy,t,z,c,al,f)
 def vspan(self,x1,x2,c):self.f.rect(self.X(x1),self.t,self.X(x2)-self.X(x1),self.h,c)
 def hspan(self,y1,y2,c):self.f.rect(self.l,self.Y(y2),self.w,self.Y(y1)-self.Y(y2),c)
 def vline(self,x,c=slate,w=refw,d=dot):self.f.line(self.X(x),self.t,self.X(x),self.b,c,w,d)
 def hline(self,y,c=slate,w=refw,d=dot):self.f.line(self.l,self.Y(y),self.r,self.Y(y),c,w,d)
 def frame(self,xt,yt,xname,yname,xtl=None,ytl=None,gx=False,gy=True,full=False,tx=TS,ty=TS,xto=24,yto=34,xx=0,yy=0,tick=3,xrot=0,xsz=LS,ysz=LS,xc=ink,yc=ink,minorx=False,minory=False,base=True,omitx=False,omity=False):
  f=self.f;f.sect('axis')
  if isinstance(xt,tuple):xt,xtl=xt
  if isinstance(yt,tuple):yt,ytl=yt
  if xtl is None:xtl=[fmt(v)for v in xt]
  if ytl is None:ytl=[fmt(v)for v in yt]
  assert len(xt)==len(xtl)and len(yt)==len(ytl)
  for v,t in zip(xt,xtl):
   x=self.X(v)
   if gx and x>self.l+.1 and x<self.r-.1:f.line(x,self.t,x,self.b,grid,hair)
   if tick:f.line(x,self.b,x,self.b+tick,slate,axesw)
   if t!='':f.text(x,self.b+tick+6.1,t,tx,ink,'center' if xrot==0 else 'right',rot=xrot)
  for v,t in zip(yt,ytl):
   y=self.Y(v)
   if gy and y<self.b-.1 and y>=self.t-.01:f.line(self.l,y,self.r,y,grid,hair)
   if tick:f.line(self.l-tick,y,self.l,y,slate,axesw)
   if t!='':f.text(self.l-2.8-tick,y,t,ty,ink,'right')
  if minorx and self.lx:
   for k in range(math.floor(self.x0),math.ceil(self.x1)):
    for m in range(1,10):
     x=self.X(m*10.**k)
     if self.l<x<self.r and all(abs(x-self.X(v))>.1 for v in xt):f.line(x,self.b,x,self.b+1.7,slate,.52)
  if minory and self.ly:
   for k in range(math.floor(self.y0),math.ceil(self.y1)):
    for m in ([1] if self.y1-self.y0>5 else range(1,10)):
     y=self.Y(m*10.**k)
     if self.t<y<self.b and all(abs(y-self.Y(v))>.1 for v in yt):f.line(self.l,y,self.l-1.7,y,slate,.52)
  if base and not omitx:f.line(self.l,self.b,self.r,self.b,slate,axesw)
  if base and not omity:f.line(self.l,self.t,self.l,self.b,slate,axesw)
  if full:
   f.line(self.l,self.t,self.r,self.t,slate,.64);f.line(self.r,self.t,self.r,self.b,slate,.64)
  if xname:f.text(self.mid+xx,self.b+xto,xname,xsz,xc)
  if yname:f.text(self.l-yto,self.my+yy,yname,ysz,yc,rot=-90)
  f.sect('data')
 def dots(self,x,y,c=blue,m='o',r=2.2,face=None,w=.88):
  for a,b in zip(np.atleast_1d(x),np.atleast_1d(y)):
   if np.isfinite(a) and np.isfinite(b):self.f.sym(self.X(a),self.Y(b),m,c,r,face,w)
 def curve(self,x,y,c=blue,w=lw,d=None,m=None,face=None,r=2.15,mi=None,sw=.85):
  x=limax(x);y=limax(y)
  if len(x)!=len(y):raise ValueError((len(x),len(y)))
  if w>0:
   line=[]
   for a,b in zip(self.X(x),self.Y(y)):
    if np.isfinite(a) and np.isfinite(b):line.append((a,b))
    elif line:self.f.path(line,c,w,d);line=[]
   if line:self.f.path(line,c,w,d)
  if m:
   if mi is None:mi=np.arange(len(x))
   self.dots(x[mi],y[mi],c,m,r,face,sw)
 def stem(self,x,y,y0,c,w=.67):self.f.line(self.X(x),self.Y(y0),self.X(x),self.Y(y),c,w)
 def err(self,x,lo,hi,c,cap=2.15,w=.92,hor=False):
  for a,b,d in zip(np.atleast_1d(x),np.atleast_1d(lo),np.atleast_1d(hi)):
   if not hor:
    self.f.line(self.X(a),self.Y(b),self.X(a),self.Y(d),c,w)
    for y in (self.Y(b),self.Y(d)):self.f.line(self.X(a)-cap,y,self.X(a)+cap,y,c,w)
   else:
    self.f.line(self.X(b),self.Y(a),self.X(d),self.Y(a),c,w)
    for z in (self.X(b),self.X(d)):self.f.line(z,self.Y(a)-cap,z,self.Y(a)+cap,c,w)
 def bar(self,x,y,c=blue,w=.64,y0=0,stroke=None,wd=.55):
  for a,b,v in zip(np.atleast_1d(x),np.atleast_1d(y),np.broadcast_to(y0,np.atleast_1d(y).shape)):
   self.f.rect(self.X(a-w/2),self.Y(b),self.X(a+w/2)-self.X(a-w/2),self.Y(v)-self.Y(b),c,stroke,wd)
 def barh(self,y,x,c=blue,w=.64,x0=0,stroke=None,wd=.55):
  for a,b,v in zip(np.atleast_1d(y),np.atleast_1d(x),np.broadcast_to(x0,np.atleast_1d(x).shape)):
   self.f.rect(self.X(v),self.Y(a+w/2),self.X(b)-self.X(v),self.Y(a-w/2)-self.Y(a+w/2),c,stroke,wd)
def corner(i,rows):return ((i-1)%2*(PW+GW),rows[(i-1)//2])
def panelaxis(f,i,rows,xl,yl,lx=False,ly=False,offset=(40,23,8,32)):
 x,y=corner(i,rows);rh=rows[(i-1)//2+1]-y
 l,t,r,b=offset
 f.panel(i,x,y,PW,rh)
 return Ax(f,[x+l,y+t,PW-r-l,rh-b-t],xl,yl,lx,ly)
def hdr(a,items,dy=8.2,**kw):
 f=a.f;x,y,w,h=f.panels[f.pane]
 return f.leg(x+21+(w-22)/2,y+dy,items,check=w-24,**kw)
def chan(j,text='',marker=None):
 return (channels[j]+text,channel[j],marker or ['o','s'][j],'point',paper)
def titleChan(a,j,x=0,y=0):
 a.f.text(a.r-3+x,a.t+7+y,channels[j],11.4,channel[j],'right')
def curves(a,name,i,j,*d,**kw):a.curve(*xy(name,i,j),*d,**kw)
def ecdf(a,v,c=blue,d=None,w=lw,m=None):
 vals=np.sort(np.asarray(v,float));n=len(vals)
 x=np.repeat(vals,2);y=np.repeat(np.arange(n+1)/n,2)[1:-1]
 if a.lx:
  valid=x>0;x=x[valid];y=y[valid]
 a.curve(x,y,c,w,d,m,paper,1.85,np.arange(5,len(x),max(4,len(x)//5)))
def keypatch(t,c,edge=None):return (t,c,None,'patch',edge)
def keytext(t,c=ink):return (t,c,None,'text')
def groups():
 return [t+str(i).zfill(2)for t in ('N–G','X3–G')for i in range(1,7)]
