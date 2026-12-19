from pathlib import Path
import argparse,hashlib,json,shutil,subprocess,sys,time
p=argparse.ArgumentParser();p.add_argument('--package-root',type=Path,required=True);p.add_argument('--work-root',type=Path,required=True);a=p.parse_args()
package=a.package_root.resolve();work=a.work_root.resolve()
assert not work.is_relative_to(package),'Choose a work directory outside the supplied package'
assert not work.exists(),'Choose a new work directory for each complete execution'
work.mkdir(parents=True)
shutil.copytree(package/'study',work/'study')
shutil.copytree(package/'tools',work/'tools')
def sha(f):
    with f.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
started=time.perf_counter();raw=work/'raw_rebuild'
subprocess.run([sys.executable,'-X','utf8',str(work/'study/code/archive/extract_archive_my.py'),'--stage-root',str(raw),'--raw-root',str(package/'raw')],check=True)
checks=[]
for name in ['archive_my_timehistories.f64le','archive_manifest.csv','original_file_manifest.csv']:
    original=package/'study/inputs/archive'/name;fresh=raw/'inputs/archive'/name
    checks.append({'file':name,'source_sha256':sha(original),'fresh_sha256':sha(fresh),'equal':sha(original)==sha(fresh)})
assert all(x['equal'] for x in checks)
shutil.copy2(raw/'checks/archive_input_extraction.json',work/'study/checks/archive_input_extraction.json')
subprocess.run([sys.executable,'-X','utf8',str(work/'study/code/build_dependency_manifest.py')],check=True)
report={'status':'PASS','elapsed_seconds':time.perf_counter()-started,'source_manifest_sha256':sha(package/'raw/original_file_manifest.csv'),'checks':checks}
(work/'raw_rebuild_check.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
