from engine import *

def F12():
 f=Fig('F12',314)
 rows=[0,157,314]
 q=pd.read_csv(here.parent/'spatial/results/profiles.csv',float_precision='round_trip')
 f.source={'abcd':'../spatial/results/profiles.csv'}
 for i,case in enumerate(['Record195','Equal','Rate','Transfer'],1):
  r=q[q.case==case].sort_values('angle_deg')
  assert len(r)==64 and np.allclose(r.angle_deg,np.arange(64)*360/64)
  x=r.angle_deg.values;y=100*r.damage.values/r.maximum.iloc[0]
  j=np.argmax(y)
  a=panelaxis(f,i,rows,(0,360),(0,107),offset=(39,22,10,32))
  a.frame(range(0,361,90),range(0,101,25),'Circumferential angle (°)','Relative damage (%)',yto=32)
  hdr(a,[('End '+str(int(r.element.iloc[0]))+'/1',blue),('Static angles',orange,None,dash),('Peak',blue,'o','point',paper)],gap=10)
  a.hline(100*r.pool.iloc[0]/r.maximum.iloc[0],orange,lw,dash)
  a.curve(np.r_[x,360],np.r_[y,y[0]],blue)
  a.dots(x[j],y[j],blue,'o',2.8,paper,1.3)
 f.save()

if __name__=='__main__':
 F12()
