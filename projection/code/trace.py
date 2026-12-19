from monotone import *
from itertools import product
def main():
 # First 20 time steps, first record, first predefined location.
 r=next(run_manifest().itertuples())
 x=sixsample(r);K=read(OUT/'six_positions.csv')
 k=K[K.PairID==1].sort_values('stage').iloc[:,2:].values
 lo=k.min(axis=0);hi=k.max(axis=0)
 mid=read(OUT/'mid_positions.csv').iloc[0,1:7].values
 assert np.all(mid>=lo)and np.all(mid<=hi)
 keep=certify(np.diff(x,axis=0),lo[None,:],hi[None,:]).ravel()
 delta=np.diff(x[:21],axis=0)
 lim=delta@np.array(list(product(*zip(lo,hi)))).T/1e6
 low=lim.min(1);high=lim.max(1)
 true=delta@mid/1e6
 assert np.all(true>=low)and np.all(true<=high)
 ref=np.where(high<0,-1,np.where(low>0,1,0))
 assert np.array_equal(keep[1:20],ref[:-1]*ref[1:]!=1)
 df=pd.DataFrame(dict(Record=r.run_id,PairID=1,Increment=np.arange(1,21),Seconds=np.arange(1,21)*.05,MinMPa=low,MaxMPa=high,MidMPa=true,Retain=keep[1:21]))
 write('increment_trace.csv',df);print('Retain: ',df.Increment[df.Retain].to_list())
if __name__=='__main__':main()
