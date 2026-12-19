from pathlib import Path
import argparse,json,hashlib,time
import numpy as np
import pandas as pd
def rainfall(y):
    u=y[np.r_[True,y[1:]!=y[:-1]]]
    if len(u)<2:return np.array([]),np.array([])
    sign=np.sign(np.diff(u));v=u[np.r_[True,sign[1:]!=sign[:-1],True]]
    stack=[];rr=[];nn=[]
    for value in v:
        stack.append(value)
        while len(stack)>=3:
            a=abs(stack[-2]-stack[-3]);b=abs(stack[-1]-stack[-2])
            if a>b:break
            rr.append(a)
            if len(stack)==3:
                nn.append(.5);stack.pop(0)
            else:
                nn.append(1.);stack[-3:-1]=[]
    for j in range(len(stack)-1):rr.append(abs(stack[j+1]-stack[j]));nn.append(.5)
    rr=np.asarray(rr);nn=np.asarray(nn);keep=rr>0;rr=rr[keep];nn=nn[keep]
    r,inv=np.unique(rr,return_inverse=True);n=np.bincount(inv,weights=nn);return r,n
def pair(z,n,p):
    if len(z)<2:return z,n
    scale=z[-1];matrix=np.array([[1.,1.],[(z[0]/scale)**p,1.]])
    weights=np.linalg.solve(matrix,np.array([n.sum(),np.dot(n,(z/scale)**p)]))
    assert weights.min()>-1e-10*n.sum()
    return z[[0,-1]],weights
def damage(z,n,a):
    q=a[:,None]*z[None,:]
    return np.where(q<=1,q**5,q**3)@n
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--stage-root',type=Path,default=Path(__file__).resolve().parents[2]);a=ap.parse_args()
    stage=a.stage_root;folder=stage/'results'/'archive'/'full';inputs=stage/'inputs'/'archive'
    cfg=json.loads((stage/'code'/'archive'/'archive_config.json').read_text())
    manifest=pd.read_csv(inputs/'archive_manifest.csv');queries=pd.read_csv(folder/'query_results.csv');nodes=pd.read_csv(folder/'spectrum_nodes.csv')
    expected=json.loads((stage/'checks'/'archive_input_extraction.json').read_text())['output_binary_sha256']
    h=hashlib.sha256((inputs/'archive_my_timehistories.f64le').read_bytes()).hexdigest();assert h==expected
    maxima={};record_rows=[];start=time.perf_counter();count=0
    def compare(label,got,expected):
        rel=np.max(np.abs(got-expected)/np.maximum(np.abs(expected),np.finfo(float).tiny))
        maxima[label]=max(maxima.get(label,0.),float(rel));assert rel<1e-10,(label,rel)
    for row in manifest.itertuples():
        v=np.fromfile(inputs/'archive_my_timehistories.f64le',dtype='<f8',count=2*row.data_rows,offset=row.offset_bytes).reshape(-1,2)
        r,n=rainfall(v[:,1]);source=nodes[nodes.run_id==row.run_id];assert len(source)==len(r)
        compare('rainflow_range',r,source.range_Nm.to_numpy());assert np.array_equal(n,source.cycle_weight.to_numpy())
        scale=np.sqrt(r[0])*np.sqrt(r[-1]);z=r/scale;compare('normalized_support',z,source.z.to_numpy())
        qrecord=queries[queries.run_id==row.run_id]
        assert len(qrecord)==775
        for domain,g in qrecord.groupby('domain_id',sort=True):
            a0=float(g.a0.iloc[0]);rho=float(g.rho.iloc[0]);aL=a0/rho;aU=a0*rho
            av=np.exp(np.linspace(np.log(aL),np.log(aU),31));compare('query_grid',av,g.a.to_numpy())
            low=z<=1/aU;high=z>=1/aL;mid=~(low|high)
            zl,wl=pair(z[low],n[low],5);zh,wh=pair(z[high],n[high],3)
            zp=np.r_[z[mid],zl,zh];wp=np.r_[n[mid],wl,wh]
            ref=damage(z,n,av);pos=damage(zp,wp,av)
            direct=av**5*np.dot(n[low],z[low]**5)+av**3*np.dot(n[high],z[high]**3)+damage(z[mid],n[mid],av)
            d0=damage(z,n,np.array([a0]))[0]
            p3,w3=pair(z,n,3);p5,w5=pair(z,n,5)
            metrics={'full_dimensionless_damage':ref,'positive_dimensionless_damage':pos,'direct_moment_dimensionless_damage':direct,
              'scalar3_dimensionless_damage':d0*(av/a0)**3,'scalar5_dimensionless_damage':d0*(av/a0)**5,
              'pure3_reference':av**3*np.dot(n,z**3),'pure3_reconstructed':av**3*np.dot(w3,p3**3),
              'pure5_reference':av**5*np.dot(n,z**5),'pure5_reconstructed':av**5*np.dot(w5,p5**5)}
            for label,x in metrics.items():compare(label,x,g[label].to_numpy())
            compare('identity_positive',pos,ref);compare('identity_direct',direct,ref)
            count+=len(g)*len(metrics)
        record_rows.append({'run_id':int(row.run_id),'status':'PASS','support_nodes':len(r),'queries':len(qrecord),'checks':len(qrecord)*9})
        if row.run_id%50==0:print(f'independent archive verification {row.run_id}/342',flush=True)
    pd.DataFrame(record_rows).to_csv(stage/'checks'/'archive_python_record_checks.csv',index=False)
    report={'status':'PASS','records':342,'queries':len(queries),'independently_compared_damage_values':count,
            'rainflow_all_342_records':'independently rebuilt from time-series subset; counts exact, range tolerance 1e-10',
            'positive_payload_implementation':'2x2 linear-system solve, distinct from MATLAB weighted-fraction expression',
            'tolerance':1e-10,'maximum_relative_discrepancy_by_metric':maxima,'seconds':time.perf_counter()-start,
            'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':h,
            'independent_verification':True,'numeric_results_modified':False}
    (stage/'checks'/'archive_python_independent_validation.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print(json.dumps(report,indent=2),flush=True)
if __name__=='__main__':main()
