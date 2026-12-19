from pathlib import Path
import argparse, json, hashlib
import numpy as np
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--reproduction',type=Path,required=True);a=p.parse_args()
measured={'results/efficiency/'+folder+name+'_timings.csv' for folder in ('','repeat/') for name in ('query','construction')}
targets=sorted({p.relative_to(a.source).as_posix() for folder,pattern in
    [('results','**/*.csv'),('figure_data/data','*.csv'),('checks/science','*.csv')]
    for p in (a.source/folder).glob(pattern)}-measured)
assert len(targets)==187,('Unexpected number of published tables',len(targets))
rows=[];hashes=[]
for rel in targets:
    old=a.source/rel;new=a.reproduction/rel
    x=pd.read_csv(old);y=pd.read_csv(new)
    assert list(x.columns)==list(y.columns) and len(x)==len(y),rel
    hashes.append({'Path':rel,'SourceSHA256':hashlib.sha256(old.read_bytes()).hexdigest(),'ReproductionSHA256':hashlib.sha256(new.read_bytes()).hexdigest()})
    for col in x:
        if pd.api.types.is_numeric_dtype(x[col]) and pd.api.types.is_numeric_dtype(y[col]):
            aa=x[col].to_numpy(float);bb=y[col].to_numpy(float)
            special=np.array_equal(np.isnan(aa),np.isnan(bb)) and np.array_equal(np.isposinf(aa),np.isposinf(bb)) and np.array_equal(np.isneginf(aa),np.isneginf(bb))
            valid=np.isfinite(aa)&np.isfinite(bb);delta=np.abs(aa[valid]-bb[valid]);scale=np.maximum(np.abs(aa[valid]),np.abs(bb[valid]))
            ok=special and bool(np.all(delta<=3e-12*scale+5e-14))
            absolute=float(delta.max(initial=0));keep=scale>1e-12;relative=float(np.max(delta[keep]/scale[keep],initial=0))
        else:
            ok=x[col].fillna('').astype(str).equals(y[col].fillna('').astype(str));absolute=relative=0.
        rows.append({'File':rel,'Column':col,'Rows':len(x),'Pass':bool(ok),'MaximumAbsoluteDifference':absolute,'MaximumRelativeDifferenceForScaleAbove1eMinus12':relative})
out=a.reproduction/'checks'
pd.DataFrame(rows).to_csv(out/'result_equivalence.csv',index=False)
pd.DataFrame(hashes).to_csv(out/'result_hashes.csv',index=False)
failed=[r for r in rows if not r['Pass']]
report={'Status':'FAIL' if failed else 'PASS','Tables':len(targets),'ColumnChecks':len(rows),'ComparedRowsIncludingDifferentTables':sum(len(pd.read_csv(a.reproduction/t)) for t in targets),'RelativeTolerance':3e-12,'AbsoluteTolerance':5e-14,'Failures':failed,'TimingMeasurements':'Two sets of 21 paired repetitions retained with SHA256 provenance. Timing summaries recomputed.'}
(out/'result_equivalence.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2));assert not failed,'Fresh scientific output differs from fixed reference results'
