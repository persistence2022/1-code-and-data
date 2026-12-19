from common import *
import io
def sixsample(r):
 return np.memmap(TMP/'actions.f64',mode='r',dtype='<f8',shape=(int(r.data_rows),6),offset=int(r.offset_bytes)*3)
def build(pilot=False):
 s=run_manifest()
 p=read(U/'raw/original_file_manifest.csv')
 assert np.array_equal(p.sha256,s.sha256)
 if pilot:s=s.iloc[:4]
 out=TMP/('actions.f64' if not pilot else 'sample6.f64')
 tmp=TMP/'interim6.f64'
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
   assert labels[43:55]==['Tower '+c+v+', Tower station height= '+h+'m'for h in ('80.5','87.5') for c in 'MF' for v in 'xyz']
   assert units[43:55]==(['Nm']*3+['N']*3)*2
   v=np.loadtxt(io.BytesIO(names[4]),usecols=range(43,55))
   assert np.isfinite(v).all() and v.shape==(int(r.data_rows),12)
   a=np.asarray(v[:,[9,10,11,6,7,8]],dtype='<f8',order='C')
   assert np.array_equal(a[:,3:6],sample(r)[:,1:4])
   assert handle.tell()==r.offset_bytes*3
   a.tofile(handle)
   for key,k,g,sign in [('My_Fx',1,3,1),('Mx_Fy',0,4,-1)]:
    y=v[:,k]-v[:,6+k];x=sign*3.5*(v[:,g]+v[:,6+g])
    slope=x@y/(x@x)
    stats.append((r.run_id,r.dlc,r.stratum_id,key,len(x),slope,np.corrcoef(x,y)[0,1],np.linalg.norm(y-x)/np.linalg.norm(y),np.linalg.norm(y+x)/np.linalg.norm(y)))
   if r.run_id%60==0:print('Six loads',r.run_id)
 assert tmp.stat().st_size==s.data_rows.sum()*6*8
 os.replace(tmp,out)
 df=pd.DataFrame(stats,columns='id dlc stratum action rows slope corr positive_error negative_error'.split())
 print(df.groupby('action')[['slope','corr','positive_error','negative_error']].median().to_string())
 if not pilot:
  write('actions_check.csv',df)
  summary('actions.json',dict(records=len(s),cache=sha(out),header='Fx Fy Fz [N] Mx My Mz [Nm] 87.5 m',format='little-endian doubles by row',offset='three times offset_bytes'))
if __name__=='__main__':build('--pilot' in sys.argv)
