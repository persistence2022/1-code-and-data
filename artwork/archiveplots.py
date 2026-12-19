from engine import *
from mechanisms import knee
from comparisons import factors
arch='results/archive/full/'
centers=[.25,.5,1,2,4];rhoA=[1.25,1.5,2,4,8]
dlc=['1.2','2.4A','2.4B','2.4C','3.1','4.1','6.4']
dc=[blue,orange,green,purple,rose,gold,slate]
mc=['o','s','^','d','v','h','x'];dl=[None,dash,dd,dot,long,[3,1.5,1,1.5],None]
ac=[purple,blue,green,orange,rose]
shades=['#F3F7FA','#CFE8F1','#9ACFE0','#5FA8C7','#337FA9','#1C5B88','#123658']
def color(v,lo,hi):
 p=min(1,max(0,(v-lo)/(hi-lo)))*(len(shades)-1)
 i=min(len(shades)-2,int(p))
 return blend(shades[i],shades[i+1],p-i)
def rgbcontrast(c):
 code=[int(c[i:i+2],16)/255. for i in (1,3,5)]
 lin=[v/12.92 if v<.04045 else ((v+.055)/1.055)**2.4 for v in code]
 lum=sum(v*w for v,w in zip(lin,[.2126,.7152,.0722]))
 return paper if lum<.18 else '#0B2235' if lum>.247 else '#08131F'
def cellmap(f,i,rows,Z,labels,scale,title,xt=rhoA,yt=centers,xname='Width multiplier '+ra,yname='Interval center '+a0,txt=9.8,barx=104):

 x,y=corner(i,rows);rh=rows[(i-1)//2+1]-y;f.panel(i,x,y,PW,rh)
 l=x+43;r=x+PW-7;h=rh-64;t=y+31;b=t+h
 dw=(r-l)/len(xt);dh=h/len(yt);Z=np.array(Z);labels=np.array(labels)
 assert Z.shape==labels.shape==(len(yt),len(xt))
 f.sect('cell')
 for m in range(len(yt)):
  sy=b-(m+1)*dh
  f.text(l-5,sy+dh/2,fmt(yt[m]),TS,ink,'right')
  for k in range(len(xt)):
   c=color(Z[m,k],scale[0],scale[-1]);xx=l+k*dw
   f.rect(xx+.34,sy+.34,dw-.68,dh-.68,c)
   f.text(xx+dw/2,sy+dh/2,labels[m,k],txt,rgbcontrast(c),f='b' if txt>=10 else 'r')
 for k,v in enumerate(xt):f.text(l+dw*(k+.5),b+8,fmt(v),TS)
 f.text((l+r)/2,b+22,xname,LS)
 f.text(x+9,t+h/2,yname,LS,rot=-90)
 f.sect('key');f.text(x+25,y+9,title,9.9,ink,'left')
 left=x+barx;right=r-4;W=right-left;steps=72
 for k in range(steps):
  f.rect(left+W*k/steps,y+5,W/steps+.12,6,color((k+.5)/steps,0,1))
 for vc in scale:
  xp=left+W*(vc-scale[0])/(scale[-1]-scale[0]);f.line(xp,y+11,xp,y+13.3,slate,.61);f.text(xp,y+19,fmt(vc),9.05)
 f.sect('data')
def mtab(t,val):return t.pivot(index='a0',columns='rho',values=val).reindex(index=centers,columns=rhoA).to_numpy()
def pctmap(f,i,rows,t,field,tt):
 v=100*mtab(t,field);text=[[f'{n:.1f}' for n in r]for r in v]
 cellmap(f,i,rows,v,text,[0,20,40,60,80],tt,barx=120,txt=10.35)
@lru_cache(None)
def results():
 q=csv(arch+'record_qc');d=csv(arch+'domain_summary');t=csv(arch+'overall_domain_summary')
 assert len(q)==342 and q.run_id.nunique()==342 and q.stratum_id.nunique()==62
 assert len(d)==25*342 and d.groupby(['a0','rho']).run_id.nunique().min()==342
 assert q.groupby('dlc').size().tolist()==[162,30,30,60,3,3,54]
 for col,raw in [('median_positive_payload_ratio','positive_payload_ratio'),('median_max_scalar3_relative_error','max_scalar3_relative_error'),('median_max_scalar5_relative_error','max_scalar5_relative_error')]:
  v=d.groupby(['a0','rho'])[raw].median().to_numpy();np.testing.assert_allclose(mtab(t,col).ravel(),v,rtol=1.e-12,atol=1.e-21)
 return q,d,t
def cum(a,v,c,m=None,style=None,pc=100,sp=0,weight=1.12):
 x=np.sort(np.array(v));n=len(v);y=np.arange(n+1)*pc/n
 assert x.min()>=a.xl[0] and x.max()<=a.xl[1],(x.min(),x.max(),a.xl)
 xx=np.r_[a.xl[0],np.repeat(x,2),a.xl[1]];yy=np.repeat(y,2)
 a.curve(xx,yy,c,weight,style)
 if m:
  idx=np.arange(0,n,max(1,round(n/4.)))+min(max(0,round(n/5.*sp)),max(0,n-1))
  idx=idx[idx<n];a.dots(x[idx],y[idx+1],c,m,1.75,paper,.9)
def F10():
 f=Fig('F10',523);rows=[0,177,346,523];q,d,t=results()
 f.source={'a':arch+'record_qc.csv','bd':arch+'overall_domain_summary.csv','cf':arch+'domain_summary.csv','e':arch+'query_results.csv'}
 a=panelaxis(f,1,rows,(.5,7.5),(0,183),offset=(38,22,7,33))
 a.frame(range(1,8),[0,40,80,120,160],'Design load case (DLC)','Simulated histories',xtl=dlc,yto=30,tx=9.3)
 for j,n in enumerate(q.groupby('dlc').size()):
  a.bar(j+1,n,dc[j],.7);a.label(j+1,n,str(n),10.1,ink,dy=-7,f='b')
 f.text(a.r-4,a.Y(139),'342 histories',10.6,ink,'right','b')
 f.text(a.r-4,a.Y(110),'62 strata',10.1,slate,'right')
 pctmap(f,2,rows,t,'median_positive_payload_ratio','Median storage (%)')
 a=panelaxis(f,3,rows,(0,52),(-2,104),offset=(42,22,8,35))
 a.frame(range(0,51,10),range(0,101,20),'Storage relative to full spectrum (%)','Cumulative share (%)',yto=33)
 v=d[(d.rho==2)&(d.a0==1)].sort_values('run_id')
 for j,col in enumerate(['positive_payload_ratio','direct_moment_payload_ratio']):
  x=v[col].to_numpy()*100;expected=xy('F10',3,2-j)[0];np.testing.assert_allclose(sorted(x),sorted(expected),atol=2.e-12)
  cum(a,x,[green,rose][j],['s','v'][j],[None,dash][j],100,.15+j*.47,1.28)
 hdr(a,[('Compressed',green,'s',None,paper),('Tail moments',rose,'v',dash,paper)],sz=9.9,gap=14)
 f.text(a.r-4,a.Y(50),a0+' = 1',10,ink,'right');f.text(a.r-4,a.Y(30),ra+' = 2',10,ink,'right')
 a=panelaxis(f,4,rows,(1.11,8.6),(1e-16,210),lx=True,ly=True,offset=(44,22,8,35))
 a.frame(rhoA,tk([-16,-12,-8,-4,0]),'Width multiplier '+ra,'Absolute relative error',yto=37,tx=9.2,minory=True)
 sub=t[t.a0==1].sort_values('rho')
 styles=[('Cubic',orange,'s',dash,paper),('Quintic',purple,'d',dd,paper),('Control',slate,'o',None,paper)]
 for k,y in enumerate([sub.median_max_scalar3_relative_error,sub.median_max_scalar5_relative_error,np.maximum(sub.max_pure3_relative_error,sub.max_pure5_relative_error)]):
  np.testing.assert_allclose(y,xy('F10',4,2-k)[1],rtol=1e-10)
  _,c,m,ds,bg=styles[k];a.curve(rhoA,np.array(y),c,1.27,ds,m,bg,2.22,sw=.99)
 hdr(a,styles,sz=9.8,gap=10)
 a=panelaxis(f,5,rows,(.115,8.7),(1.e-11,.0011),True,True,offset=(43,24,7,33))
 a.frame([.125,.25,.5,1,2,4,8],tk([-11,-9,-7,-5,-3]),'Normalized coefficient '+alpha,'Low-stress fraction '+fl,yto=36,minory=True)
 z=pd.read_csv(study/(arch+'query_results.csv'),usecols=['run_id','a0','rho','a','low_branch_damage_fraction'])
 items=[]
 for j,run in enumerate([1,223,289]):
  jdlc=dlc.index(q.loc[q.run_id==run,'dlc'].iat[0]);ss=z[(z.a0==1)&(z.rho==8)&(z.run_id==run)].sort_values('a')
  xx=ss.a.to_numpy();yy=ss.low_branch_damage_fraction.to_numpy()
  np.testing.assert_allclose([xx,yy],xy('F10',5,2-j),rtol=1.e-5,atol=2.e-16)
  a.curve(xx,yy,dc[jdlc],1.25,dl[jdlc],mc[jdlc],paper,2.0,np.arange(j,31,5),.91)
  items.append(('Run '+str(run),dc[jdlc],mc[jdlc],dl[jdlc],paper))
 hdr(a,items,sz=9.8,gap=10)
 a=panelaxis(f,6,rows,(.1,62.9),(0,55),offset=(40,36,7,33))
 which=v.groupby('stratum_id').dlc.first()
 a.frame([1,27,37,47,53,62],np.arange(0,51,10),'Stratum index','Relative storage (%)',yto=30)
 hdr(a,[('Median',ink,'o','point',paper),('Min–max',slate,None,'whisker'),keytext(a0+' = 1'),keytext(ra+' = 2')],sz=9.7,gap=12)
 hdr(a,[(s,dc[k],mc[k],'point',paper)for k,s in enumerate(dlc)],dy=21,sz=9.25,gap=4.7)
 for code in dlc:
  j=dlc.index(code);sub=v[v.dlc==code].groupby('stratum_id').positive_payload_ratio
  iv=sub.median().index.to_numpy()
  if j>0:a.vline(iv[0]-.5,grey,.56,dot)
  a.err(iv,sub.min()*100,sub.max()*100,dc[j],.91,.71)
  a.dots(iv,sub.median()*100,dc[j],mc[j],1.22,paper,.75)
 f.save()
def S02():
 f=Fig('S02',354);rows=[0,174,354];s=csv('results/core/spectra');dom=csv('results/core/domains');q=csv('results/core/uncertainty')
 f.source={'ab':'results/core/domains.csv, results/core/spectra.csv','cd':'results/core/uncertainty.csv, results/core/uncertainty_summary.csv'}
 for j,ch in enumerate(['My','Mz']):
  a=panelaxis(f,1+j,rows,(.5,6.5),(0,102),offset=(38,25,7,35))
  a.frame(range(1,7),range(0,101,20),'Width factor '+beta,'Share of ranges (%)',xtl=[fmt(x)for x in factors],yto=30)
  hdr(a,[keytext(channels[j],channel[j]),keypatch('Low tail',blue),keypatch('Interior',green),keypatch('High tail',orange)],sz=9.9,gap=11)
  v=s[s.Channel==ch].Range.to_numpy()
  for k,u in enumerate(dom[dom.SourceChannel==ch].itertuples()):
   l=np.sum(v<=knee/u.AUpper);h=np.sum(v>=knee/u.ALower)
   assert len(v)-l-h==u.InternalNodes
   base=0
   for n,c in zip([l,u.InternalNodes,h],support):
    end=base+100*n/len(v)
    if n>0:a.bar(k+1,end,c,.75,base)
    if c==green:a.label(k+1,(base+end)*.5,str(n),9.8,paper,f='b')
    base=end
  w=q[q.Channel==ch].groupby(['Radius','Factor']).AcceptedGuard
  zz=w.mean().unstack().to_numpy()*100;count=w.sum().unstack().to_numpy().astype(int).astype(str)
  cellmap(f,3+j,rows,zz,count,[0,25,50,75,100],channels[j]+'  accepted (%)',factors,[0,2,5,10],'Width factor '+beta,'Relative half-width ~δ~ (%)',txt=10.9,barx=112)
 f.save()
def S03():
 f=Fig('S03',537);rows=[0,174,353,537];q,d,t=results()
 f.source={'ab':arch+'record_qc.csv','cd':arch+'overall_domain_summary.csv','ef':arch+'domain_summary.csv'}
 for j in (0,1):
  a=panelaxis(f,1+j,rows,(0,1000)if not j else(.29,18),(-1.2,104),lx=bool(j),offset=(39,25,10,35))
  a.frame([0,200,400,600,800,1000]if not j else [.5,1,2,5,10,16],range(0,101,20),'Distinct ranges ~N~_{s}'if not j else 'Half-cycle share of total weight (%)','Cumulative share (%)',yto=30,minorx=bool(j))
  for k,key in enumerate(dlc):
   v=q[q.dlc==key]
   x=v.support_count if not j else v.half_cycle_rows*.5/v.cycle_count_sum*100
   expected=xy('S03',1+j,6-k)[0]
   np.testing.assert_allclose(np.sort(x),np.sort(expected)[1:],rtol=1e-11)
   cum(a,x,dc[k],mc[k],dl[k],100,(k+.4)/7,1.06)
  hdr(a,[(s,dc[k],mc[k],'point',paper)for k,s in enumerate(dlc)],gap=4.7,sz=9.25)
 v=mtab(t,'median_max_scalar3_relative_error')
 def sci(e):
  a,b=f'{e:.1e}'.split('e');return a+'×10^{'+fmt(int(b))+'}'
 printed=[[sci(x)for x in row]for row in v]
 cellmap(f,3,rows,np.log10(v),printed,[-10,-8,-6,-4,-2],'log_{10} median error',txt=9.25,barx=114)
 pctmap(f,4,rows,t,'p90_positive_payload_ratio','P90 storage (%)')
 for j in (0,1):
  a=panelaxis(f,5+j,rows,(0,101)if not j else(1e-9,1),(-1.2,104),lx=bool(j),offset=(39,27,10,33))
  a.frame(range(0,101,20)if not j else tk([-9,-7,-5,-3,-1]),range(0,101,20),'Storage relative to full spectrum (%)' if not j else 'Maximum absolute cubic error','Cumulative share (%)',yto=30,minorx=False)
  for k,num in enumerate(centers):
   v=d[(d.a0==num)&(d.rho==8)]
   x=v.positive_payload_ratio*100 if not j else v.max_scalar3_relative_error
   expected=xy('S03',5+j,5-k)[0]
   np.testing.assert_allclose(np.sort(x),np.sort(expected)[1:],rtol=1e-10)
   cum(a,x,ac[k],mc[k],dl[k],100,(k+.5)/5,1.15)
  hdr(a,[keytext(a0)]+[(fmt(s),ac[k],mc[k],dl[k],paper)for k,s in enumerate(centers)],gap=7.4,sz=9.8)
 f.save()
