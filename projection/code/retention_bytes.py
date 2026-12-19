"""Numerical payload for synchronised rows with original sample times."""
from monotone import certify, read, run_manifest, sixsample, OUT, write
import numpy as np
import pandas as pd

def encode(x, keep, scheme):
    """Record length, starting time and spacing are common to all layouts."""
    assert x.shape == (len(keep),6) and len(keep)<2**32
    if scheme == 'mask':
        positions = np.packbits(keep, bitorder='little').tobytes()
    elif scheme == 'indices':
        positions = np.flatnonzero(keep).astype('<u4').tobytes()
    else:
        raise ValueError(scheme)
    return positions + np.asarray(x[keep], dtype='<f8', order='C').tobytes()

def decode(payload, n, scheme):
    if scheme=='mask':
        k=(n+7)//8
        bits=np.frombuffer(payload,dtype='u1',count=k)
        loc=np.flatnonzero(np.unpackbits(bits,bitorder='little',count=n))
    elif scheme=='indices':
        assert len(payload)%52==0
        k=4*(len(payload)//52)
        loc=np.frombuffer(payload,dtype='<u4',count=k//4)
    else:
        raise ValueError(scheme)
    rows=np.frombuffer(payload,dtype='<f8',offset=k).reshape(-1,6)
    assert len(rows)==len(loc) and np.all(loc<n) and np.all(loc[1:]>loc[:-1])
    return loc,rows

def roundtrip(x,keep):
    sizes=[]
    for scheme in ['mask','indices']:
        data=encode(x,keep,scheme)
        loc,rows=decode(data,len(keep),scheme)
        assert np.array_equal(loc,np.flatnonzero(keep))
        assert rows.tobytes()==x[loc].tobytes()
        sizes.append(len(data))
    m=int(keep.sum())
    assert sizes==[48*m+(len(keep)+7)//8,52*m]
    return [len(keep),m,x.nbytes,*sizes]

def run(pilot=False):
    for n in [1,2,7,8,9,15,16,17,12001]:
        a=np.arange(n*6,dtype='<f8').reshape(n,6)
        for k in [np.zeros(n,dtype=bool),np.ones(n,dtype=bool),np.arange(n)%3==0]:
            roundtrip(a,k)
    pts=read(OUT/'paired_positions.csv').sort_values('PairID')
    assert np.array_equal(pts.PairID.to_numpy(),np.arange(1,49))
    f=read(OUT/'six_positions.csv')
    a,b=[f[f.stage==i].sort_values('PairID').iloc[:,2:].to_numpy() for i in (1,2)]
    lo=np.minimum(a,b)
    hi=np.maximum(a,b)
    g=read(OUT/'sample_groups.csv').set_index(['id','Geometry'])
    h=read(OUT/'sample_records.csv').set_index('id')
    obs=run_manifest()
    if pilot:obs=obs.iloc[[0,214,341]]
    rec=[]
    for r in obs.itertuples():
        x=sixsample(r)
        cert=certify(np.diff(x,axis=0),lo,hi)
        for i in range(0,48,4):
            key=pts.Geometry.iloc[i]
            assert pts.Geometry.iloc[i:i+4].nunique()==1
            sel=cert[:,i:i+4].any(axis=1)
            assert sel.sum()==g.at[(r.run_id,key),'Kept']
            rec.append([r.run_id,key,4,*roundtrip(x,sel)])
        sel=cert.any(axis=1)
        assert sel.sum()==h.at[r.run_id,'Shared48']
        rec.append([r.run_id,'All',48,*roundtrip(x,sel)])
    z=pd.DataFrame(rec,columns='id Geometry Locations Rows Kept FullBytes MaskBytes IndexBytes'.split())
    assert len(z)==len(obs)*13
    if not pilot:write('retention_bytes.csv',z)
    print(z.groupby('Locations')[['FullBytes','MaskBytes','IndexBytes']].sum())

if __name__=='__main__':run()

