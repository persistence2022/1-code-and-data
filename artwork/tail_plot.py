from engine import *
def S05():
 f=Fig('S05',370);rows=[0,187,370]
 f.source={'ab':'results/envelopes/tail_curves.csv and results/envelopes/tail_intervals.csv','cd':'results/envelopes/tail_intervals.csv'}
 e=csv('results/envelopes/tail_curves')
 t=csv('results/envelopes/tail_intervals')
 for idx,width in enumerate([3,1],1):
  s=e[e.Factor==width]; line=t[(t.Factor==width)&(t.Channel=='My')].iloc[0]
  x=s.EffectiveA.values*1e6;y=s.SignedError.values*100;g=s.Query.values==1
  lo,hi=line.ExactLower*1e6,line.ExactUpper*1e6
  if width==3:
   a=panelaxis(f,idx,rows,(min(x),max(x)),(-65,9),offset=(41,24,9,34))
   a.vspan(min(x),hi,paleG)
   a.frame([.2,.3,.4,.5,.6,.7,.8,.9],[-60,-45,-30,-15,0],ua,'Signed error (%)',yto=33)
   a.vline(hi,green,.96,dash)
   hdr(a,[keytext(channels[0]+', '+beta+' = 3',blue),('Error',blue),('Query',ink,'o','point',paper),keypatch('Exact',paleG,green)],sz=9.8,gap=11)
   a.curve(x,y,blue,1.38)
   a.dots(x[g],y[g],ink,'o',1.49,paper,.75)
   a.label(hi,-41,'0.45490',9.6,green,'right',dx=-5,f='b')
   a.label(.898,-47.7,'−60.21%',9.6,ink,'right',dx=-2,dy=0,f='b')
   f.line(a.X(x[g][-1]),a.Y(-51.8),a.X(x[g][-1]),a.Y(y[g][-1])-3.2,ink,.75)
   a.dots(x[g][[-1]],y[g][[-1]],ink,'o',2.5,paper,1.1)
  else:
   a=panelaxis(f,idx,rows,(min(x),max(x)),(-.55,.88),offset=(42,24,10,34))
   a.vspan(lo,max(x),paleG)
   a.frame([.14,.16,.18,.2,.22],[-.4,-.2,0,.2,.4,.6,.8],ua,'Signed error (%)',yto=35)
   a.vline(lo,green,.96,dash);a.hline(0,greyblue,.73,dot)
   hdr(a,[keytext(channels[0]+', '+beta+' = 1',blue),('Error',blue),('Isolated zero',purple,'d','point',paper),keypatch('Exact',paleG,green)],gap=9,sz=9.75)
   a.curve(x,y,blue,1.38)
   root=line.IsolatedEquality*1e6
   a.dots([root],[0],purple,'d',3.04,paper,1.36)
   a.label(root,.21,'0.17692',9.5,purple,'left',dx=3.6,f='b')
   a.label(lo,.56,'0.22368',9.5,green,'right',dx=-4,f='b')
   a.dots([x[y.argmin()]],[min(y)],blue,'o',2.05,paper,.94)
   a.label(.1805,-.445,'−0.4397%',9.5,blue,'right',f='b')
 z=t.groupby('Factor',sort=True).sum(numeric_only=True)
 N=z.Exact0.values;over=z.Above.values;under=z.Below.values
 assert all(N+over+under==144)
 a=panelaxis(f,3,rows,(-.55,5.55),(0,145),offset=(42,24,9,32))
 a.frame(range(6),[0,36,72,108,144],'Width factor '+beta,'Queries',xtl=list(map(fmt,z.index)),yto=33)
 hdr(a,[keypatch('Below',orange),keypatch('Within',green),keypatch('Above',blue)],sz=10.1,gap=16)
 for i in range(6):
  low=under[i];mid=N[i]
  for x1,x2,c in [(0,low,orange),(low,low+mid,green),(low+mid,144,blue)]:
   if x2<=x1:continue
   a.bar(i,x2,c,.79,x1)
   if x2-x1>=10:a.label(i,(x1+x2)/2,str(int(x2-x1)),9.15 if x2-x1<15 else 10,paper,f='b')
 a=panelaxis(f,4,rows,(-.5,5.5),(-.5,3.5),offset=(42,24,10,32))
 a.frame(range(6),range(4),'Width factor '+beta,'Half-width ~δ~ (%)',xtl=list(map(fmt,z.index)),ytl=['0','2','5','10'],tick=0,gy=False,base=False,yto=30)
 hdr(a,[keypatch('0',light,grey),keypatch('7',blend(light,'#006B60',.5)),keypatch('14','#006B60'),keytext('Additional requests')],sz=9.8,gap=12)
 for j,rad in enumerate([10,5,2,0]):
  add=(z['Exact'+str(rad)]-z['Accepted'+str(rad)]).values
  for i,val in enumerate(add):
   c=blend(light,'#006B60',val/14)
   f.rect(a.X(i-.5)+.61,a.Y(3.5-j)+.61,a.w/6-1.22,a.h/4-1.22,c)
   a.label(i,3-j,str(int(val)),10.6,paper if val>=11 else black,f='b')
 f.save()

