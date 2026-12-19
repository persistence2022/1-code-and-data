from pathlib import Path
import argparse, hashlib, io, json, shutil, zipfile
import numpy as np
import pandas as pd
def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(2**20),b''): h.update(b)
    return h.hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument('--stage-root',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--raw-root',type=Path,required=True);a=p.parse_args()
    stage=a.stage_root.resolve(); project=stage.parent
    source=a.raw_root.resolve(); target=stage/'inputs'/'archive'; target.mkdir(parents=True,exist_ok=True)
    validation=stage/'checks'; validation.mkdir(exist_ok=True)
    manifest=pd.read_csv(source/'original_file_manifest.csv'); rows=manifest[manifest.kind=='original_simulated_load_history'].copy()
    catalog=pd.read_csv(source/'load_analysis_manifest.csv'); catalog.insert(0,'run_id',np.arange(1,len(catalog)+1))
    assert len(rows)==342 and len(catalog)==342
    report={'analysis':'Simulated loading archive; normalized spectrum-shape analysis',
            'coordinate':'My at elevation 11.5 m, original column 9, Nm; t column 1, seconds',
            
            'manifest_sha256':sha256(source/'original_file_manifest.csv'),
            'extractor_sha256':sha256(Path(__file__)),'records':[]}
    offsets=[];offset=0
    with open(target/'archive_my_timehistories.f64le','wb') as subset:
        for k,r in rows.iterrows():
            idx=int(r.run_id)-1
            with zipfile.ZipFile(source/'histories'/r.volume) as archive:
                raw=archive.read(r.archive_member)
            got=hashlib.sha256(raw).hexdigest()
            assert hashlib.sha256(raw.split(b'\n',1)[1]).hexdigest()==r.content_sha256
            header=raw.split(b'\n',4)
            assert b'Tower My' in header[2].split(b'\t')[8] and b'11.5m' in header[2].split(b'\t')[8] and header[3].split(b'\t')[8]==b'Nm'
            assert got==r.sha256==catalog.iloc[idx].sha256 and len(raw)==int(r.bytes)
            v=np.loadtxt(io.BytesIO(raw),skiprows=4,usecols=(0,8))
            t=v[:,0]; my=v[:,1]; dt=np.diff(t)
            assert len(t)==int(catalog.iloc[idx].data_rows) and np.isfinite(v).all() and np.all(dt>0)
            assert abs((t[-1]-t[0])-float(catalog.iloc[idx].duration))<1e-8 and np.max(np.abs(dt-.05))<1e-8
            offsets.append(offset); encoded=v.astype('<f8').tobytes(order='C');subset.write(encoded);offset+=len(encoded)
            report['records'].append({'run_id':idx+1,'file':r.archive_member,'raw_sha256':got,'samples':len(t),
                                      'duration_s':float(t[-1]-t[0]),'minimum_dt_s':float(dt.min()),'maximum_dt_s':float(dt.max()),
                                      'finite':True,'monotonic_time':True,'uniform_dt_005':True,
                                      'extracted_time_my_little_endian_double_sha256':hashlib.sha256(v.astype('<f8').tobytes()).hexdigest()})
            if (idx+1)%25==0: print(f'extracted {idx+1}/342',flush=True)
    catalog['offset_bytes']=offsets
    catalog['stratum_id']=catalog.groupby(['dlc','yaw','wind'],sort=True).ngroup()+1
    catalog.to_csv(target/'archive_manifest.csv',index=False)
    shutil.copy2(source/'original_file_manifest.csv',target/'original_file_manifest.csv')
    report.update({'status':'PASS','record_count':342,'dlc_count':int(catalog.dlc.nunique()),'stratum_count':int(catalog.stratum_id.nunique()),
                   'total_samples':int(catalog.data_rows.sum()),'output_binary_sha256':sha256(target/'archive_my_timehistories.f64le'),
                   'binary_layout':'IEEE754 little-endian float64 interleaved Time_s,My_Nm; per-record offset_bytes and data_rows in archive_manifest.csv'})
    (validation/'archive_input_extraction.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k!='records'},indent=2),flush=True)
if __name__=='__main__':main()
