from pathlib import Path
import ctypes as c,ctypes.wintypes as w,sys,struct,os,collections
import pypdfium2 as pdfium
import pypdfium2.raw as pdfraw
from engine import dest
gdi=c.WinDLL('gdi32',use_last_error=True)
def setproto(name,ret,*args):
 f=getattr(gdi,name);f.restype=ret;f.argtypes=list(args);return f
handle=c.c_void_p;number=c.c_int
start=setproto('CreateEnhMetaFileW',handle,handle,c.c_wchar_p,c.POINTER(w.RECT),c.c_wchar_p)
finish=setproto('CloseEnhMetaFile',handle,handle);release=setproto('DeleteEnhMetaFile',number,handle)
modes=setproto('SetMapMode',number,handle,number);view=setproto('SetViewportExtEx',number,handle,number,number,c.c_void_p);window=setproto('SetWindowExtEx',number,handle,number,number,c.c_void_p)
caps=setproto('GetDeviceCaps',number,handle,number)
def records(f):
 b=f.read_bytes();k=0;cnt=collections.Counter()
 while k+8<=len(b):
  op,size=struct.unpack_from('<II',b,k);assert 0<=op<200 and size>=8 and not size%4;cnt[op]+=1;k+=size
 assert cnt[1]==1 and cnt[14]==1
 return cnt
def normalize(f):



 b=f.read_bytes();out=bytearray();i=0;count=0
 def op(code,*args):return struct.pack('<II'+'i'*len(args),code,8+4*len(args),*args)
 while i<len(b):
  code,sz=struct.unpack_from('<II',b,i);data=b[i:i+sz]
  if code==11:xview,yview=struct.unpack_from('<2i',data,8)
  if code==76:
   x,y,X,Y,rop=struct.unpack_from('<4iI',data,24)
   if sz!=100 or rop!=0x00f00021 or any(data[84:]):raise ValueError('Bitmap record')
   data=(op(59)+op(27,x,y)+op(54,x+X,y)+op(54,x+X,y+Y)+op(54,x,y+Y)+op(61)+op(60)+op(62,*struct.unpack_from('<4i',data,8)))
   count+=7
  out.extend(data);count+=1;i+=sz
 frameX,frameY=struct.unpack_from('<2i',b,32)
 struct.pack_into('<II',out,48,len(out),count)
 struct.pack_into('<4i',out,72,xview*100,yview*100,frameX,frameY)
 struct.pack_into('<2i',out,100,frameX*1000,frameY*1000)
 f.write_bytes(out)
def emit(n,stem=None,factor=34,strict=True):
 if stem is None:stem=n
 doc=pdfium.PdfDocument(dest/(n+'.pdf'));pg=doc[0];W,H=pg.get_size()
 factor=min(factor,int(24500/max(W,H)))
 iw=round(W*factor);ih=round(H*factor)
 frame=w.RECT(0,0,round(W*2540/72),round(H*2540/72))
 f=dest/(stem+'.emf');dc=start(None,str(f),c.byref(frame),'Vector artwork\0Scientific figure\0\0')
 if not dc:raise c.WinError(c.get_last_error())
 try:
  modes(dc,8)
  k=min(caps(dc,88)/72,caps(dc,8)*.9/W,caps(dc,10)*.9/H)
  window(dc,iw,ih,None);view(dc,round(k*W),round(k*H),None)
  pdfraw.FPDF_SetPrintMode(0)
  pdfraw.FPDF_RenderPage(dc,pg,0,0,iw,ih,0,pdfraw.FPDF_PRINTING|pdfraw.FPDF_NO_NATIVETEXT)
 finally:
  mf=finish(dc);assert mf;release(mf);pg.close();doc.close()
 normalize(f)
 r=records(f);rasters={k:v for k,v in r.items() if k in [76,77,78,79,80,81,93,94,114,116]}
 print(stem,'EMF',f.stat().st_size,sum(r.values()),'raster',rasters,'text',r[83]+r[84],'paths',r[59])
 if strict:assert not rasters and r[59]>0
 return r
if __name__=='__main__':
 for n in sys.argv[1:]:emit(n,n.split('_')[0])
