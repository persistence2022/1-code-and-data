from common import *
def extract():
 s=run_manifest()
 p=read(U/'raw/original_file_manifest.csv')
 assert np.array_equal(p.sha256,s.sha256)
 out=TMP/'interface.f64';tmp=TMP/'interface_in_progress.f64'
 source=S/'inputs/archive/archive_my_timehistories.f64le'
 stats=[]
 with ExitStack() as stack, tmp.open('wb')as handle:
  zips={f:stack.enter_context(ZipFile(U/'raw/histories'/f))for f in p.volume.unique()}
  assert len(zips)==35
  for i,r in enumerate(s.itertuples()):
   item=p.iloc[i];blob=zips[item.volume].read(r.file)
   assert r.run_id==item.run_id and len(blob)==item.bytes and hashlib.sha256(blob).hexdigest()==r.sha256
   names=blob.split(b'\n',4)
   labels=names[2].decode('ascii').strip().replace("'","").split('\t')
   units=names[3].decode('ascii').strip().split('\t')
   assert labels[8]=='Tower My, Tower station height= 11.5m'
   assert labels[49:52]==['Tower M'+v+', Tower station height= 87.5m' for v in 'xyz']
   assert units[49:52]==['Nm']*3 and units[0]=='s'
   import io
   v=np.loadtxt(io.BytesIO(names[4]),usecols=(0,8,49,50,51))
   assert np.isfinite(v).all() and v.shape==(int(r.data_rows),5)
   old=np.fromfile(source,dtype='<f8',count=2*r.data_rows,offset=r.offset_bytes).reshape(-1,2)
   assert np.array_equal(v[:,:2],old) and np.max(np.abs(np.diff(v[:,0])-.05))<1e-7
   assert handle.tell()==r.offset_bytes*2
   v[:,[0,2,3,4]].astype('<f8').tofile(handle)
   stats.append(dict(run_id=r.run_id,record=r.file,dlc=r.dlc,stratum_id=r.stratum_id,rows=len(v),source_sha256=r.sha256,time_match=True,My11_5_match=True,My87_5_span_Nm=float(np.ptp(v[:,3])),Mz87_5_span_Nm=float(np.ptp(v[:,4]))))
   if r.run_id%60==0:print('Checked records',r.run_id)
 assert tmp.stat().st_size==2976342*4*8
 os.replace(tmp,out)
 write('record_check.csv',pd.DataFrame(stats))
if __name__=='__main__':extract()
