from pathlib import Path
import argparse,json,hashlib,time
import numpy as np
import pandas as pd
from verify_archive_python import rainfall,pair,damage
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--stage-root',type=Path,default=Path(__file__).resolve().parents[2]);arg=ap.parse_args()
    root=arg.stage_root;inputdir=root/'inputs'/'archive';cfg=json.loads((root/'code'/'archive'/'archive_config.json').read_text())
    manifest=pd.read_csv(inputdir/'archive_manifest.csv');rows=[];start=time.perf_counter()
    for row in manifest.itertuples():
        v=np.fromfile(inputdir/'archive_my_timehistories.f64le',dtype='<f8',count=2*row.data_rows,offset=row.offset_bytes).reshape(-1,2)
        r,n=rainfall(v[:,1]);z=r/(np.sqrt(r[0])*np.sqrt(r[-1]));did=0
        for a0 in cfg['centers']:
            for rho in cfg['domain_multipliers']:
                did+=1;aL=a0/rho;aU=a0*rho;low=z<=1/aU;high=z>=1/aL;mid=~(low|high)
                events=1/z;events=events[(events>=aL)&(events<=aU)]
                base=np.unique(np.r_[aL,events,aU]);a=np.unique(np.r_[np.nextafter(base,0),base,np.nextafter(base,np.inf)])
                a=a[(a>=aL)&(a<=aU)]
                zl,wl=pair(z[low],n[low],5);zh,wh=pair(z[high],n[high],3);zp=np.r_[z[mid],zl,zh];wp=np.r_[n[mid],wl,wh]
                ref=damage(z,n,a);pos=damage(zp,wp,a)
                direct=a**5*np.dot(n[low],z[low]**5)+a**3*np.dot(n[high],z[high]**3)+damage(z[mid],n[mid],a)
                ep=float(np.max(np.abs(pos/ref-1)));ed=float(np.max(np.abs(direct/ref-1)))
                assert max(ep,ed)<1e-10
                rows.append({'run_id':row.run_id,'domain_id':did,'a0':a0,'rho':rho,'swept_knee_events':len(events),
                    'event_and_adjacent_probes':len(a),'max_positive_relative_error':ep,'max_direct_moment_relative_error':ed,'status':'PASS'})
        if row.run_id%50==0:print(f'knee verification {row.run_id}/342',flush=True)
    table=pd.DataFrame(rows);table.to_csv(root/'checks'/'archive_knee_event_checks.csv',index=False)
    report={'status':'PASS','records':342,'domains':len(table),'swept_knee_events':int(table.swept_knee_events.sum()),
        'event_and_adjacent_probes':int(table.event_and_adjacent_probes.sum()),
        'max_positive_relative_error':float(table.max_positive_relative_error.max()),
        'max_direct_moment_relative_error':float(table.max_direct_moment_relative_error.max()),
        'seconds':time.perf_counter()-start,'tolerance':1e-10,'numeric_results_modified':False,
        'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'scope':'All in-domain reciprocal-range knees, domain endpoints, and adjacent float64 values that remain inside the domain'}
    (root/'checks'/'archive_knee_event_validation.json').write_text(json.dumps(report,indent=2),encoding='utf8');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
