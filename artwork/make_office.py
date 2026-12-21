from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from lxml import etree as E
from copy import deepcopy
from pptx import Presentation
from pptx.util import Pt
import sys,json,os,re,math
from engine import dest
P='http://schemas.openxmlformats.org/presentationml/2006/main'
A='http://schemas.openxmlformats.org/drawingml/2006/main'
M='http://schemas.openxmlformats.org/officeDocument/2006/math'
A14='http://schemas.microsoft.com/office/drawing/2010/main'
ns={'p':P,'a':A,'m':M,'a14':A14}
sc=2.
def prepare(n):
 j=json.loads((dest/(n+'.json')).read_text(encoding='utf8'));t=dest/(n+'_canvas.pptx')
 pres=Presentation();pres.slide_width=Pt(sc*j['w']);pres.slide_height=Pt(sc*j['h'])
 s=pres.slides.add_slide(pres.slide_layouts[6])
 prop=pres.core_properties;prop.author='';prop.title={'S09':'Spatial coverage and circumferential damage','F01':'Load histories and spectra in tower fatigue assessment','GA':'Reuse of tower fatigue data','F03':'Tower variants and structural checks'}[n];prop.comments='';prop.last_modified_by=''
 pres.save(t);print('Prepared',t)
def elem(text,**params):
 base,tag=text.split(':');return E.Element('{'+ns[base]+'}'+tag,**params)
def kid(r,t,**kw):v=elem(t,**kw);r.append(v);return v
def style(r,size,c,font='Times New Roman',face='r'):
 rp=kid(r,'a:rPr',lang='en-US',sz=str(round(size*sc*100)),b='1'if 'b'in face else'0',i='1'if'i'in face else'0',dirty='0')
 kid(kid(rp,'a:solidFill'),'a:srgbClr',val=c[1:]);kid(rp,'a:latin',typeface=font);return rp
def mrun(s,face,z,c):
 r=elem('m:r');rp=kid(r,'m:rPr')
 kid(rp,'m:sty').set('{'+M+'}val',{'r':'p','b':'b','i':'i','bi':'bi','cm':'p'}[face])
 style(r,z,c,'Cambria Math')
 kid(r,'m:t').text=s
 return r
def omath(p,o):
 mat=kid(p,'a14:m');om=kid(mat,'m:oMath')
 elems=[]
 for s,face,sz,dx,dy,w in o['runs']:
  v=mrun(s,face,o['z'],o['c'])
  if dy==0:
   if '̂' in s:
    if len(s)!=2:raise ValueError(s)
    a=elem('m:acc');pr=kid(a,'m:accPr');kid(pr,'m:chr').set('{'+M+'}val','̂');kid(a,'m:e').append(mrun(s[0],face,o['z'],o['c']));v=a
   elems.append(v)
  else:
   upper=dy<0;base=elems.pop();prev=E.QName(base).localname
   if upper and prev=='sSub':
    el=elem('m:sSubSup');el.extend(list(base));kid(el,'m:sup').append(v)
   else:
    el=elem('m:sSup'if upper else 'm:sSub');kid(el,'m:e').append(base)
    kid(el,'m:sup' if upper else 'm:sub').append(v)
   elems.append(el)
 om.extend(elems)
def txtshape(o,i,j):
 hasmath=bool(o['eq']) or any(p[1]=='i'or p[4]!=0 for p in o['runs'])
 shp=elem('p:sp');nv=kid(shp,'p:nvSpPr')
 nsn=re.sub(r'[~*{}^_]','',o['t'])
 kid(nv,'p:cNvPr',id=str(i+1),name=nsn+' ['+str(i)+']');kid(nv,'p:cNvSpPr',txBox='1');kid(nv,'p:nvPr')
 sp=kid(shp,'p:spPr');xfrm=kid(sp,'a:xfrm')
 W=o['tw']*(1.38 if hasmath else 1.09)+4;H=o['z']*(1.85 if hasmath else 1.48)
 theta=math.radians(o['rot'])
 x,y=o['x'],o['y']
 if o['rot']:xfrm.set('rot',str((int(o['rot']*60000))%21600000))
 if hasmath and o['al']=='right' and o['t'].startswith('10^{'):x+=3.15;W=o['tw']*1.27
 if not o['rot']:
  if o['al']=='center':W=min(W,2*min(x,j['w']-x))
  if o['al']=='left':W=min(W,j['w']-x)
  if o['al']=='right':W=min(W,x)
  H=min(H,2*min(y,j['h']-y))
 else:
  W=min(W,2*min(y,j['h']-y))
  H=min(H,2*min(x,j['w']-x))
 tx={'left':0,'right':-1,'center':-.5}[o['al']]
 ix=x+math.cos(theta)*W*(.5+tx);iy=y+math.sin(theta)*W*(.5+tx)
 u=lambda r:str(round(12700*sc*r))
 kid(xfrm,'a:off',x=u(ix-W/2),y=u(iy-H/2))
 kid(xfrm,'a:ext',cx=u(W),cy=u(H))
 kid(kid(sp,'a:prstGeom',prst='rect'),'a:avLst');kid(sp,'a:noFill')
 box=kid(shp,'p:txBody');bp=kid(box,'a:bodyPr',wrap='none',anchor='ctr',lIns='0',tIns='0',rIns='0',bIns='0',vert='horz')
 kid(bp,'a:noAutofit');kid(box,'a:lstStyle');p=kid(box,'a:p');ppr=kid(p,'a:pPr',algn={'left':'l','right':'r','center':'ctr'}[o['al']]);kid(ppr,'a:buNone')
 if hasmath:omath(p,o)
 else:
  for txt,face,z,dx,dy,w in o['runs']:
   ru=kid(p,'a:r');style(ru,z,o['c'],face=face);kid(ru,'a:t').text=txt
 kid(p,'a:endParaRPr',lang='en-US',sz=str(round(o['z']*sc*100)))
 return shp
if __name__=='__main__'and sys.argv[1]=='prepare':prepare(sys.argv[2])


def bundle(n):
 j=json.loads((dest/(n+'.json')).read_text('utf8'))
 with ZipFile(dest/(n+'_canvas.pptx')) as zf,ZipFile(dest/(n+'.pptx'),'w',ZIP_DEFLATED)as z:
  for part in zf.infolist():
   b=zf.read(part.filename)
   if part.filename=='ppt/slides/slide1.xml':
    r=E.fromstring(b);root=r.find('.//p:spTree',ns)
    objects={}
    for sp in list(root)[2:]:
     name=sp.find('.//p:cNvPr',ns).get('name')
     if name.startswith('Geometry '):
      objects[int(name.split()[-1])]=sp;root.remove(sp)
    last=None;groupid=1+len(j['ops'])
    for i,o in enumerate(j['ops'],1):
     if o['kind']=='text':sp=txtshape(o,i,j)
     else:
      sp=objects[i];pr=sp.find('.//p:cNvPr',ns);pr.set('id',str(i+1));pr.set('name',o['role'].title()+' '+str(i))
      for sty in sp.findall('p:style',ns):sp.remove(sty)
      for l in sp.findall('.//a:ln',ns):
       l.set('cap','flat')
       if o.get('ds'):
        for old in list(l):
         if E.QName(old).localname in ['prstDash','custDash']:l.remove(old)
        dash=elem('a:custDash');l.insert(1,dash)
        for d,s in zip(o['ds'][::2],o['ds'][1::2]):
         kid(dash,'a:ds',d=str(round(100000*d/o['width'])),sp=str(round(100000*s/o['width'])))
     gkey=(o['panel'],o['g'],o['role'] if o['role']=='member' else '')
     if last!=gkey:
      last=gkey;groupid+=1;grp=kid(root,'p:grpSp')
      nv=kid(grp,'p:nvGrpSpPr');kid(nv,'p:cNvPr',id=str(groupid),name=o['g']+' / '+o['role'].title());kid(nv,'p:cNvGrpSpPr');kid(nv,'p:nvPr')
      kid(kid(grp,'p:grpSpPr'),'a:xfrm')
     grp.append(sp)
    for g in list(root.findall('p:grpSp',ns)):
     kids=list(g)[2:]
     if len(kids)==1:
      root.replace(g,kids[0]);continue
     bounds=[]
     for k in kids:
      offset=k.find('.//a:xfrm/a:off',ns);sz=k.find('.//a:xfrm/a:ext',ns)
      angle=int(k.find('.//a:xfrm',ns).get('rot','0'))/60000
      x,y=[int(offset.get(v))for v in 'xy'];w,h=[int(sz.get(v))for v in ['cx','cy']]
      if abs(angle)%180==90:x,y,w,h=x+(w-h)/2,y+(h-w)/2,h,w
      bounds.append((x,y,x+w,y+h))
     x1,y1,x2,y2=[round(fn(q[i]for q in bounds))for i,fn in enumerate([min,min,max,max])]
     xf=g.find('p:grpSpPr/a:xfrm',ns)
     for pre in ('','ch'):
      kid(xf,'a:'+('chOff' if pre else 'off'),x=str(x1),y=str(y1))
      kid(xf,'a:'+('chExt' if pre else 'ext'),cx=str(max(x2-x1,1)),cy=str(max(y2-y1,1)))
    print(n,'shapes',len(objects),'groups',len(r.findall('.//p:grpSp',ns)),'equations',len(r.findall('.//m:oMath',ns)))
    b=E.tostring(r,xml_declaration=True,encoding='UTF-8',standalone=True)
   if part.filename=='docProps/thumbnail.jpeg':continue
   if part.filename=='_rels/.rels':
    r=E.fromstring(b)
    for rel in list(r):
     if rel.get('Type','').endswith('/thumbnail'):r.remove(rel)
    b=E.tostring(r,xml_declaration=True,encoding='UTF-8',standalone=True)
   if part.filename=='docProps/app.xml':
    r=E.fromstring(b)
    for child in list(r):
     if E.QName(child).localname in ('TotalTime','Words','Paragraphs','HeadingPairs','TitlesOfParts','Company','Manager'):r.remove(child)
    b=E.tostring(r,xml_declaration=True,encoding='UTF-8',standalone=True)
   if part.filename=='docProps/core.xml':
    r=E.fromstring(b)
    for a in list(r):
     if E.QName(a).localname in ('creator','lastModifiedBy','description','revision','created','modified'):r.remove(a)
    b=E.tostring(r,xml_declaration=True,encoding='UTF-8',standalone=True)
   z.writestr(part.filename,b)
if __name__=='__main__'and sys.argv[1]=='bundle':bundle(sys.argv[2])
