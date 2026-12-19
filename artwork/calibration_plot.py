from engine import *
def placement(f,rows):
 n=csv('results/envelopes/calibration');n=n[n.Channel=='Mz']
 cuts=csv('results/envelopes/placements');cuts=cuts[(cuts.Channel=='Mz')&(cuts.Added==9)]
 cr=csv('results/envelopes/crossings')
 x=cr.Coefficient[cr.Channel=='Mz'].to_numpy()*1e6
 grp=['Crossings','Linear','Log']
 lbl=['Paired','Linear','Log']
 vals=[green,blue,purple];markers=['o','s','^'];lines=[None,dash,dd]
 keys=[(l,c,m,ds,paper)for l,c,m,ds in zip(lbl,vals,markers,lines)]
 a=panelaxis(f,5,rows,(.97,2.44),(-.48,3.43),offset=(46,23,8,35))
 a.vspan(float(x[0]),float(x[-1]),paleB)
 a.frame([1,1.25,1.5,1.75,2,2.25],[0,1,2,3],ua,'',ytl=['Log','Linear','Paired','Knees'],tick=2.5,gy=False)
 hdr(a,[keytext(channels[1],orange),('Knee',ink,'|','point',ink),('Added',green,'o','point',paper),('Fixed',ink,'d','point',ink)],gap=12,sz=9.9)
 for y0 in range(4):f.line(a.X(cuts.Coefficient.min()*1e6),a.Y(y0),a.X(cuts.Coefficient.max()*1e6),a.Y(y0),grey,.66)
 for xx in x:f.line(a.X(xx),a.Y(3)-4.2,a.X(xx),a.Y(3)+4.2,ink,.98)
 for j,scheme in enumerate(grp):
  c=cuts[cuts.Design==scheme].Coefficient.to_numpy()*1e6
  a.dots(c[[0,-1]],[2-j]*2,ink,'d',2.28,ink,1)
  a.dots(c[1:-1],[2-j]*9,vals[j],'o',1.85,paper,1.03)
 a=panelaxis(f,6,rows,(.5,10.5),(-.5,2.5),offset=(43,25,10,35))
 a.frame(range(1,11),[0,1,2],'Band in order of increasing ~a~','',ytl=['Log','Linear','Paired'],tick=0,gy=False,base=False)
 hdr(a,[keypatch('0',light,grey),keypatch('1–2',green),keypatch('3–6',orange),keytext('Crossings per band')],gap=10,sz=9.8)
 for j,scheme in enumerate(grp):
  counts=cuts[cuts.Design==scheme].CrossingsToNext.to_numpy()[:-1]
  assert counts.sum()==19 and len(counts)==10
  for m,h in enumerate(counts):
   q=int(h);col=light if q==0 else green if q<3 else orange
   f.rect(a.X(m+.5)+.64,a.Y(2.5-j)+.8,a.w/10-1.28,a.h/3-1.6,col)
   a.label(m+1,2-j,str(q),10.9,paper if q else ink,f='b' if q else 'r')
 a=panelaxis(f,7,rows,(-.39,9.40),(-1,18.6),offset=(38,22,9,34))
 a.frame(range(10),[0,4,8,12,16],'Added calibration points','Free dimensions',yto=27)
 hdr(a,keys,gap=16,sz=10.1)
 for j,scheme in enumerate(grp):
  v=n[n.Design==scheme];a.curve(v.Added.values+[-.19,0,.19][j],v.Unresolved,vals[j],1.22,lines[j])
 for j,scheme in enumerate(grp):
  v=n[n.Design==scheme]
  a.dots(v.Added.values+[-.19,0,.19][j],v.Unresolved.values,vals[j],markers[j],1.91,paper,.91)
 data=csv('results/envelopes/gap_patterns');d=data[data.Cuts==9]
 assert d.Patterns.sum()==48620 and d.Patterns.values[0]==10
 a=panelaxis(f,8,rows,(-.6,8.6),(1,1.1e5),ly=True,offset=(41,22,9,34))
 a.frame(range(9),tk([0,1,2,3,4,5]),'Free dimensions','Gap selections',yto=33)
 hdr(a,[keypatch('Interior fixed',green),keypatch('Interior varies',greyblue)],gap=14,sz=9.9)
 for j,row in enumerate(d.itertuples()):
  a.bar(j,row.Patterns,green if j==0 else greyblue,.73,1)
 for j in (0,4,8):a.label(j,d.Patterns.values[j],format(int(d.Patterns.values[j]),','),9.5,ink,dy=-7.1,f='b')

def S04():
 from mechanisms import controls
 rows=[0,165,340,514];f=Fig('S04',rows[-1])
 f.source={'ab':'checks/science/competing_explanations_information.csv, training_hull','c':'results/envelopes/calibration_curves.csv','d':'results/envelopes/calibration.csv','ef':'results/diagnostics/conditioning.csv'}
 controls(f,rows,False)
 n=csv('results/envelopes/calibration');n=n[n.Channel=='Mz']
 cuts=csv('results/envelopes/placements');cuts=cuts[(cuts.Channel=='Mz')&(cuts.Added==9)]
 cr=csv('results/envelopes/crossings')
 x=cr.Coefficient[cr.Channel=='Mz'].to_numpy()*1e6
 grp=['Crossings','Linear','Log']
 lbl=['Paired','Linear','Log']
 vals=[green,blue,purple];markers=['o','s','^'];lines=[None,dash,dd]
 keys=[(l,c,m,ds,paper)for l,c,m,ds in zip(lbl,vals,markers,lines)]
 t=csv('results/envelopes/calibration_curves');a=panelaxis(f,3,rows,(1.691,2.409),(-.0113,.0054),offset=(51,23,9,35))
 a.frame([1.7,1.8,1.9,2,2.1,2.2,2.3,2.4],[-.01,-.005,0,.005],ua,'Signed error (%)',yto=43)
 hdr(a,[(l,c,None,ds)for l,c,ds in zip(lbl,vals,lines)],gap=16,sz=10.1)
 for j in (0,1,2):
  v=t[(t.Design==grp[j])&(t.Coefficient*1e6>=1.691)]
  a.curve(v.Coefficient*1e6,v.SignedError*100,vals[j],1.32,lines[j])
 a=panelaxis(f,4,rows,(-.39,9.40),(-.003,.057),offset=(49,23,9,35))
 a.frame(range(10),[0,.01,.02,.03,.04,.05],'Added calibration points','Maximum error (%)',yto=39)
 hdr(a,keys,gap=16,sz=10.1)
 for j,scheme in enumerate(grp):
  v=n[n.Design==scheme];a.curve(v.Added.values+[-.19,0,.19][j],v.MaxError*100,vals[j],1.25,lines[j])
 for j,scheme in enumerate(grp):
  v=n[n.Design==scheme];a.dots(v.Added.values+[-.19,0,.19][j],v.MaxError.values*100,vals[j],markers[j],1.91,paper,.91)

 z=csv('results/diagnostics/conditioning');z=z[z.Channel=='Mz'];x=z.SingletonBand.values
 assert (x==np.arange(1,11)).all() and (z.Rank==22).all()
 a=panelaxis(f,5,rows,(.5,10.5),(0,5.05),offset=(38,23,9,34))
 a.frame(x,[0,1,2,3,4,5],'Band with one crossing','Singular value ratio (10^{5})',yto=28)
 hdr(a,[keytext(channels[1],orange),keytext('C3, rank 22'),keypatch('1–9',greyblue),keypatch('Paired',green)],gap=16,sz=10.0)
 np.testing.assert_allclose(z.SVRatio,xy('S04',5,0)[1])
 for j,v in zip(x,z.SVRatio):a.bar(j,v/1e5,green if j==10 else greyblue,.69)
 for j in (3,10):a.label(j,z.SVRatio.values[j-1]/1e5,'%.2f'%(z.SVRatio.values[j-1]/1e5),9.55,ink,dy=-7.4,f='b')
 a=panelaxis(f,6,rows,(.55,10.45),(.997,1.064),offset=(43,23,9,34))
 a.frame(x,[1,1.02,1.04,1.06],'Band with one crossing','Error amplification',yto=34)
 hdr(a,[('Perturbation',blue,'o','point',paper),('Bound ~Γ~',green,'s','point',paper)],sz=10.1,gap=17)
 y=z.DamageChange.to_numpy()/z.BranchResidual.to_numpy();u=z.GainBound.to_numpy()
 assert np.all(y<=u)
 np.testing.assert_allclose([y,u],[xy('S04',6,j)[1]for j in range(2)])
 for j,i,k in zip(x,y,u):a.stem(j,i,k,grey,.95)
 a.dots(x,y,blue,'o',2.55,paper,1.22);a.dots(x,u,green,'s',2.4,paper,1.10)
 f.save()
