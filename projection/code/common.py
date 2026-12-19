from pathlib import Path
import os,sys,hashlib,csv,json,math,time
from zipfile import ZipFile
from contextlib import ExitStack
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'evidence'; TMP=ROOT/'work'
if not __debug__:raise RuntimeError('Run Python with assertions enabled.')
OUT.mkdir(exist_ok=True);TMP.mkdir(exist_ok=True)
U=Path(os.environ['FATIGUE_PACKAGE']).resolve()
S=Path(os.environ['FATIGUE_STUDY']).resolve()
R=S/'results'
def read(path):return pd.read_csv(path,float_precision='round_trip',low_memory=False,dtype={'dlc':str,'DLC':str})
def write(file,df):df.to_csv(OUT/file,index=False,float_format='%.17g',encoding='utf-8-sig')
def summary(name,data):
 (OUT/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False,default=lambda x:x.item()),encoding='utf-8')
def sha(p):
 with p.open('rb')as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def run_manifest():
 q=read(S/'inputs/archive/archive_manifest.csv')
 assert len(q)==len(q.file.unique())==342 and q.stratum_id.nunique()==62 and q.data_rows.sum()==2976342
 assert q.run_id.to_list()==list(range(1,343))
 return q
def sample(r):
 return np.memmap(TMP/'interface.f64',mode='r',dtype='<f8',shape=(int(r.data_rows),4),offset=int(r.offset_bytes)*2)
def version():
 cfg=json.loads((R/'core/sn_config.json').read_text('utf-8-sig'))
 assert (cfg['FAT'],cfg['ReferenceCycles'],cfg['KneeCycles'],cfg['LowSlope'],cfg['HighSlope'])==(45,2e6,1e7,5,3)
 return cfg['FAT']*(cfg['ReferenceCycles']/cfg['KneeCycles'])**(1/3)
KNEE=version()
