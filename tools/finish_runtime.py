from pathlib import Path
import argparse,json,subprocess,sys,platform
p=argparse.ArgumentParser();p.add_argument('--work-root',type=Path,required=True);a=p.parse_args()
work=a.work_root.resolve();study=work/'study'
core=json.loads((study/'checks/execution/latest_execution_summary.json').read_text())
fresh=study/core['ReproductionDirectory']
assert core['Status']=='PASS' and core['Steps']==20 and core['FigureTablesRegenerated'] and core['ArchiveCacheRecords']==0
subprocess.run([sys.executable,'-X','utf8',str(work/'tools/aggregate_supplement.py'),'--source',str(fresh)],check=True)
subprocess.run([sys.executable,'-X','utf8',str(work/'tools/check_science.py'),'--source',str(fresh),'--output',str(work/'science_checks')],check=True)
supp=json.loads((work/'supplement/checks/supplement_comparison_validation.json').read_text())
target=json.loads((work/'science_checks/science_targeted_checks.json').read_text())
diagnostics=json.loads((fresh/'checks/diagnostic_verification.json').read_text())
assert diagnostics['status']=='PASS' and diagnostics['archive']['records']==342
pp=work/'projection/evidence'
pr=json.loads((pp/'verification.json').read_text())
assert pr['status']=='PASS' and pr['tables']==28
report={'projection':pr,'projection_directory':str(pp),'diagnostics':diagnostics,'status':'PASS','actual_execution':True,'core_steps':core['Steps'],'fresh_geometry_structures':core['FreshGeometryStructures'],'fresh_formal_rhs':core['FreshFormalRHS'],'fresh_archive_records':core['FreshArchiveRecords'],'archive_cache_records':0,'primary_queries':core['PrimaryQueries'],'counterfactual_controls':core['CounterfactualControls'],'core_elapsed_seconds':core['ElapsedSeconds'],'raw_archive_rebuilt':True,'supplement_check_count':supp['check_count'],'targeted_status':target.get('status',target.get('Status')),'timing_measurements_regenerated':core['BenchmarksRerun'],'figure_tables_regenerated':core['FigureTablesRegenerated'],'figure_exports_regenerated':core['FigureExportsRegenerated'],'environment':{'matlab':core['MATLAB'],'python':platform.python_version()},'reproduction_directory':str(fresh)}
(work/'execution_report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
