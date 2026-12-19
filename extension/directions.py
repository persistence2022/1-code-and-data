"""Finite directions and a coefficient box. Retention is the union over four sites.
Usage: python directions.py --data-root "Data and Code" --output fresh_folder
"""
from pathlib import Path
import argparse, os, hashlib, io, zipfile
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import pandas as pd

def turns(y):
    """First point of each interior plateau, and both record endpoints."""
    diff=np.diff(y,axis=0)
    keep=np.ones(y.shape,dtype=bool)
    keep[1:-1]=(diff[:-1]*diff[1:]<0)
    for j in np.flatnonzero((diff==0).any(axis=0)):
        ix=np.flatnonzero(np.r_[True,diff[:,j]!=0])
        g=np.diff(y[ix,j])
        keep[1:-1,j]=False
        keep[ix[1:-1][g[:-1]*g[1:]<0],j]=True
    return keep

def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    rd=lambda f:pd.read_csv(root/'projection'/'results'/(f+'.csv'),float_precision='round_trip')
    coeff=rd('six_positions')
    fields='Fx Fy Fz Mx My Mz'.split()
    b0,b1=[coeff[coeff.stage==i].sort_values('PairID')[fields].values for i in (1,2)]
    bm=rd('mid_positions').sort_values('PairID')[fields].values
    # Mix the three force coefficients of the first design and the moments of the other.
    mix=np.column_stack((b0[:,:3],b1[:,3:]))
    names=rd('paired_positions').sort_values('PairID').Geometry.to_numpy(dtype=str).reshape(12,4)
    assert (names==names[:,0,None]).all()
    c=.5*(b0+b1)
    rad=.5*abs(b0-b1)+64*np.finfo(float).eps*np.maximum(abs(b0),abs(b1))
    mu=rd('cone_limits').sort_values('PairID').Multiplier.values[:,None]
    assert (abs(bm*mu-c)<=rad).all()
    grp=lambda keep:keep.reshape(len(keep),12,4).any(axis=2)
    rows=[]
    for r in pd.read_csv(root/'raw/original_file_manifest.csv').itertuples():
        with zipfile.ZipFile(root/'raw/histories'/r.volume) as z:
            buf=z.read(r.archive_member)
        assert hashlib.sha256(buf).hexdigest()==r.sha256
        x=np.loadtxt(io.BytesIO(buf),skiprows=4,usecols=(52,53,54,49,50,51))
        n=len(x)
        actual=turns(x@bm.T)
        corner=turns(x@mix.T)
        delta=np.diff(x,axis=0)
        mid=delta@c.T
        bound=abs(delta)@rad.T
        sign=(mid>bound).astype('int8')-(mid< -bound).astype('int8')
        cert=np.ones_like(actual)
        cert[1:-1]=(sign[:-1]*sign[1:]!=1)
        box=grp(cert)
        assert not ((actual|corner)&~cert).any()
        mask=np.zeros_like(box)
        for size,grid in [('2',[0.,1.]),('3',[.5]),('5',[.25,.75]),('9',[.125,.375,.625,.875]),('Box',[])]:
            for f in grid:
                mask|=grp(turns(x@((1-f)*b0+f*b1).T))
            selected=box if size=='Box' else mask
            a=(actual&~np.repeat(selected,4,axis=1)).sum(axis=0).reshape(12,4)
            h=(corner&~np.repeat(selected,4,axis=1)).sum(axis=0).reshape(12,4)
            for i in range(12):
                rows.append([r.run_id,names[i,0],size,n,selected[:,i].sum(),(a[i]>0).sum(),a[i].sum(),(h[i]>0).sum(),h[i].sum()])
    t=pd.DataFrame(rows,columns='id Geometry rule rows kept midpoint_sites midpoint_times mixed_sites mixed_times'.split())
    for key,col in [('2','EndKept'),('Box','Kept')]:
        ours=t[t.rule==key].set_index(['id','Geometry']).kept
        base=rd('sample_groups').set_index(['id','Geometry'])[col]
        assert (ours==base.reindex(ours.index)).all()
    v=t.groupby('rule',sort=False).sum(numeric_only=True).drop(columns='id')
    v['percent']=v.kept*100/v.rows
    print(v.to_string())
    t.to_csv(out/'direction_records.csv',index=False)
    v.to_csv(out/'direction_summary.csv')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    opts=parser.parse_args()
    main(opts.data_root,opts.output)
