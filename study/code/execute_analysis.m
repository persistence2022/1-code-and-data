function report=execute_analysis(source,python)
originalPath=path;restorePath=onCleanup(@()path(originalPath));
addpath(fullfile(source,'code'));
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
execution=fullfile(source,'checks','execution');if ~isfolder(execution),mkdir(execution);end
work=fullfile(execution,['reproduction_' stamp]);assert(~isfolder(work));mkdir(work);
logfile=fullfile(execution,['RUN_ANALYSIS_' stamp '.log']);diary(logfile);closeDiary=onCleanup(@()diary('off'));
fprintf('ANALYSIS_FRESH_START %s\nMATLAB %s\n',stamp,version);
runStart=tic;ledger={};
try
 verify_dependencies_manifest(source);
 if isempty(python),python='python';end
 [st,pv]=system([q(python) ' --version']);assert(st==0,'Analysis:PythonUnavailable','Set PythonExecutable to an available Python interpreter.');
 fprintf('Python %s\n',strtrim(pv));
 dependencies=analysis_dependencies(source);writejson(fullfile(work,'source_dependency_manifest.json'),dependencies);
 mkdir(fullfile(work,'config'));mkdir(fullfile(work,'results','core'));mkdir(fullfile(work,'checks'));
 copyfile(fullfile(source,'inputs'),fullfile(work,'inputs'));
 copyfile(fullfile(source,'code'),fullfile(work,'code'));
 for name=["config.json","evaluation_protocol.txt"],copyfile(fullfile(source,'config',name),fullfile(work,'config',name));end
 copyfile(fullfile(source,'checks','archive_input_extraction.json'),fullfile(work,'checks','archive_input_extraction.json'));
 science=fullfile(work,'checks','science');mkdir(science);
 copyfile(fullfile(source,'checks','science','inputs'),fullfile(science,'inputs'));
 for name=["audit_competing_explanations.py","run_competing_explanations.m"],copyfile(fullfile(source,'checks','science',name),fullfile(science,name));end
 addpath(fullfile(work,'code'),fullfile(work,'code','geometry'),fullfile(work,'code','archive'),fullfile(work,'code','efficiency'),fullfile(work,'code','validation'),science);
 names={'prepare_spectra','evaluate_spectra','run_geometry','run_archive_analysis','run_efficiency','run_competing_explanations','run_diagnostics','two_knot_bound'};
 for j=1:numel(names),resolved=which(names{j});assert(startsWith(resolved,work),'Analysis:Resolution','Wrong function copy: %s',resolved);fprintf('RESOLVED %s %s\n',names{j},resolved);end
 t=tic;py(fullfile(work,'code','geometry','check_geometry_inputs.py'),{});finish('geometry_input_independent',toc(t),'fresh Python section, stiffness, mass and units audit');
 t=tic;geometry_preflight(work);finish('geometry_preflight',toc(t),'fresh analytical beam, spring and observed calibration replay; 9 verification RHS');
 t=tic;prepare_spectra(work);compare_prepared(source,work);finish('prepare_and_source_equivalence',toc(t),'fresh pooling and all representations; recursive S/R/c comparison');
 t=tic;py(fullfile(work,'code','build_dependency_manifest.py'),{});verify_dependencies_manifest(work);finish('isolated_numerical_generation',toc(t),'new reproduction manifest; reference source unchanged');
 t=tic;py(fullfile(work,'code','validation','independent_analysis_check.py'),{'--self-test','--output',fullfile(work,'checks')});run_analytical_fixtures(work);finish('analytical_fixtures',toc(t),'fresh independent generalized-slope fixtures and actual MATLAB kernels');
 t=tic;rain=test_archive_rainflow(fullfile(work,'checks','archive_rainflow'));assert(isempty(rain.failures));finish('rainflow_regression',toc(t),'fresh base-MATLAB implementation and available toolbox oracle');
 t=tic;protocol=fullfile(work,'config','evaluation_protocol.txt');assert(~isfolder(fullfile(work,'results','geometry','N_G01')));run_geometry(work,protocol,fatigue.sha(protocol));finish('geometry_36_rhs',toc(t),'fresh 12 section variants, 36 RHS, 144 primary queries; no checkpoint copied');
 t=tic;py(fullfile(work,'code','geometry','check_geometry_outputs.py'),{});finish('geometry_output_independent',toc(t),'fresh independent stress reconstruction and force/moment balance');
 t=tic;assert(~isfolder(fullfile(work,'results','archive')));run_archive_analysis(work,'full');L=readtable(fullfile(work,'results','archive','full','record_execution_log.csv'),'TextType','string');assert(height(L)==342&&all(L.status=="computed"));finish('archive_342_histories',toc(t),'all 342 records computed from binary histories; zero cached records');
 t=tic;evaluate_spectra(work);finish('formal_core_144_queries',toc(t),'fresh 4608 method-query records plus uncertainty and mechanism grids');
 t=tic;test_envelopes();run_envelopes(work);tail_extension(work);calibration_design(work);py(fullfile(work,'code','validation','calibration_exact.py'),{work});py(fullfile(work,'code','validation','envelopes.py'),{work});finish('continuous_extrema',toc(t),'signed error extrema and independent multiprecision checks');
 t=tic;test_two_knot_bound();run_diagnostics(work);py(fullfile(work,'code','validation','diagnostics.py'),{work});finish('interval_and_scale_diagnostics',toc(t),'crossing bounds, finite calibration errors, local intervals and spectrum scaling');
 t=tic;py(fullfile(work,'code','validation','independent_analysis_check.py'),{'--root',work});finish('formal_core_independent',toc(t),'fresh Python reconstruction from original positive bins');
 t=tic;py(fullfile(work,'code','archive','verify_archive_python.py'),{'--stage-root',work});py(fullfile(work,'code','archive','verify_archive_knee_events.py'),{'--stage-root',work});finish('archive_independent_and_knees',toc(t),'fresh Python rainflow, damage and all swept knee/adjacent float probes');
 for name=["spectra.csv","domains.csv","nodes.csv","queries.csv","sn_config.json"]
  copyfile(fullfile(work,'results','core',name),fullfile(work,'inputs','efficiency',name));
 end
 t=tic;run_efficiency('validate',work);diary(logfile);
 py(fullfile(work,'code','efficiency','independent_efficiency_check.py'),{});
 finish('domain_index_validation',toc(t),'seven methods, scalar reference, knees, zero, extremes and invalid inputs');
 for name=["spectra.csv","source_qc.csv"]
  copyfile(fullfile(work,'results','core',name),fullfile(science,'inputs',name));
 end
 copyfile(fullfile(work,'inputs','core','development_queries.csv'),fullfile(science,'inputs','development_queries.csv'));
 t=tic;py(fullfile(science,'audit_competing_explanations.py'),{});run_competing_explanations(work);finish('competing_explanations',toc(t),'six fresh constructed nonnegative controls; independent Python and MATLAB');
 t=tic;test_cache_integrity(work);finish('cache_integrity',toc(t),'isolated actual payload corruption and stale dependency tests; 12 geometry MAT/CSV hashes');
 t=tic;comparison_tables(work);
 py(fullfile(work,'code','validation','analytical_curves.py'),{});
 py(fullfile(work,'code','geometry','structural_tables.py'),{});
 py(fullfile(work,'code','summarize_core.py'),{});
 py(fullfile(work,'code','archive','summarize_archive.py'),{'--stage-root',work});
 mkdir(fullfile(work,'results','efficiency','repeat'));
 for folder=["","repeat"]
  for name=["query_timings.csv","construction_timings.csv"]
   copyfile(fullfile(source,'results','efficiency',folder,name),fullfile(work,'results','efficiency',folder,name));
  end
 end
 py(fullfile(work,'code','efficiency','summarize_efficiency.py'),{});
 py(fullfile(work,'code','efficiency','summarize_efficiency.py'),{'--repeat'});
 finish('figure_data',toc(t),'recompute plot tables and aggregate the paired timing observations');
 t=tic;py(fullfile(source,'code','compare_outputs.py'),{'--source',source,'--reproduction',work});finish('published_results_comparison',toc(t),'column-wise comparison to scientific outputs including summaries of the paired timing data');
 verify_dependencies(source,dependencies);
 timingPaths={'results/efficiency/query_timings.csv','results/efficiency/construction_timings.csv','results/efficiency/repeat/query_timings.csv','results/efficiency/repeat/construction_timings.csv'};timings=struct('Path',{},'SHA256',{});
 for j=1:numel(timingPaths),timings(j)=struct('Path',timingPaths{j},'SHA256',fatigue.sha(fullfile(source,timingPaths{j})));end
 finish('source_integrity_and_timing_provenance',0,'source numerical dependencies unchanged; published paired 21-repeat measurements retained, not rerun');
 report=struct('Status','PASS','MATLAB',version,'Python',strtrim(pv),'PythonExecutable',python,'Threads',maxNumCompThreads,'ReproductionDirectory',strrep(erase(work,[source filesep]),filesep,'/'),'StartedLocal',stamp,'ElapsedSeconds',toc(runStart),'FreshGeometryStructures',12,'FreshFormalRHS',36,'FreshArchiveRecords',342,'ArchiveCacheRecords',0,'PrimaryQueries',144,'CounterfactualControls',6,'BenchmarksRerun',false,'BenchmarkProvenance','Two timing sessions with 21 paired repetitions each','RetainedTimingFiles',timings,'FigureTablesRegenerated',true,'FigureExportsRegenerated',false,'SourceScientificDependenciesUnchanged',true,'Steps',size(ledger,1));
 writejson(fullfile(work,'execution_summary.json'),report);writejson(fullfile(execution,'latest_execution_summary.json'),report);
 fprintf('ANALYSIS_FRESH_PASS %d steps %.1f s\n',size(ledger,1),report.ElapsedSeconds);
catch err
 report=struct('Status','FAIL','MATLAB',version,'ReproductionDirectory',strrep(erase(work,[source filesep]),filesep,'/'),'ElapsedSeconds',toc(runStart),'ErrorIdentifier',err.identifier,'Error',getReport(err,'extended','hyperlinks','off'));
 writejson(fullfile(work,'execution_summary.json'),report);writejson(fullfile(execution,'latest_execution_summary.json'),report);fprintf('ANALYSIS_FAIL %s\n%s\n',err.identifier,report.Error);rethrow(err)
end
 function py(script,args)
  command=[q(python) ' -X utf8 ' q(script)];for k=1:numel(args),command=[command ' ' q(char(args{k}))];end
  [status,output]=system(command);fprintf('%s\n',output);assert(status==0,'Analysis:PythonFailure','Python failed (%d): %s',status,script);
 end
 function finish(name,seconds,detail)
  ledger(end+1,:)={name,'PASS',seconds,detail};writetable(cell2table(ledger,'VariableNames',{'Step','Status','Seconds','ExecutionMeaning'}),fullfile(work,'execution_ledger.csv'));fprintf('STEP_PASS %s %.2fs\n',name,seconds);
 end
end
function out=q(s)
assert(~contains(s,'"'),'Analysis:ShellQuote','Quotes in paths are unsupported');out=['"' s '"'];
end
function writejson(file,value)
f=fopen(file,'w','n','UTF-8');assert(f>0);cleanup=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(value,PrettyPrint=true));
end
function deps=analysis_dependencies(root)
p=jsondecode(fileread(fullfile(root,'config','numerical_dependencies.json')));deps=p.files;
extra=[dir(fullfile(root,'code','efficiency','*.m'));dir(fullfile(root,'code','execute_analysis.m'));dir(fullfile(root,'code','compare_*'));dir(fullfile(root,'code','RUN_ANALYSIS.m'));dir(fullfile(root,'checks','archive_input_extraction.json'));dir(fullfile(root,'checks','science','inputs','*'));dir(fullfile(root,'checks','science','audit_competing_explanations.py'));dir(fullfile(root,'checks','science','run_competing_explanations.m'));dir(fullfile(root,'results','efficiency','**','*timings.csv'))];
for j=1:numel(extra)
 if ~extra(j).isdir
  file=fullfile(extra(j).folder,extra(j).name);rel=strrep(erase(file,[root filesep]),filesep,'/');deps(end+1)=struct('path',rel,'sha256',fatigue.sha(file));
 end
end
end
function verify_dependencies(root,deps)
for j=1:numel(deps),file=fullfile(root,deps(j).path);assert(isfile(file)&&strcmp(fatigue.sha(file),deps(j).sha256),'Analysis:SourceChanged','Source dependency changed during execution: %s',deps(j).path);end
end
