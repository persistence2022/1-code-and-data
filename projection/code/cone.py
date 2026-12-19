from monotone import *
def cone():
 mm=run_manifest()
 K=read(OUT/'six_positions.csv')
 k0,k1=[K[K.stage==n].sort_values('PairID').iloc[:,2:].values for n in (1,2)]
 km=read(OUT/'mid_positions.csv').sort_values('PairID').iloc[:,1:7].values
 lo=np.minimum(k0,k1);hi=np.maximum(k0,k1);valid=((km>=lo)&(km<=hi)).all(1)
 L=np.zeros(48);H=np.full(48,np.inf)
 for i,p in enumerate(km):
  mask=p!=0
  lim=np.array([lo[i,mask]/p[mask],hi[i,mask]/p[mask]])
  L[i]=max(lim.min(axis=0).max(),0.);H[i]=lim.max(axis=0).min()
  assert np.all(lo[i,~mask]<=0) and np.all(hi[i,~mask]>=0)
 assert np.all(H>L)
 scale=np.where(valid,1.,L+.5*(H-L))
 test=km*scale[:,None]
 assert (test>=lo).all()and(test<=hi).all()
 write('cone_limits.csv',pd.DataFrame(dict(PairID=np.arange(1,49),Direct=valid,Low=L,High=H,Multiplier=scale,Cone=(H>L))))
 print('Direct',sum(valid),'positive cone',sum(H>L))
 # For already-covered locations the original rule checked all samples;
 # verify the additional cases on their own, including the complete group maximum.
 gg=read(OUT/'sample_groups.csv')
 pt=read(OUT/'sample_points.csv').set_index(['id','PairID'])
 out=[]
 for r in mm.itertuples():
  for index in np.flatnonzero(~valid):
   j=index//4
   ids=range(j*4,j*4+4);sl=slice(j*4,j*4+4)
   xx=sixsample(r);k=certify(np.diff(xx,axis=0),lo[sl],hi[sl]).any(1)
   v=xx@km[sl].T/1e6
   ref=[];pred=[];gaps=[]
   for l,i in enumerate(ids):
    # The scale is used for the box membership test only.
    dz,rg,q=response0(v[:,l]);dy,rr,w=response0(v[k,l])
    assert np.array_equal(rg,rr)and np.array_equal(q,w)
    ref.append(dz);pred.append(dy)
    gaps.append(abs(dz/pt.at[(r.run_id,i+1),'Truth']-1))
   assert max(gaps)<1e-10
   out.append([r.run_id,index+1,scale[index],k.sum(),len(k),max(ref),max(pred),abs(max(ref)/max(pred)-1),max(gaps)])
 d=pd.DataFrame(out,columns='id AddedPairID TestScale Rows RawLength Truth Projected PeakGap CrossGap'.split())
 assert len(d)==342 and d.PeakGap.max()<1e-10
 assert np.array_equal(gg[gg.Fallback].sort_values('id').Kept.values,d.Rows.values)
 write('cone_checks.csv',d)
 print('Worst peak gap',d.PeakGap.max(),d.CrossGap.max())
if __name__=='__main__':cone()
