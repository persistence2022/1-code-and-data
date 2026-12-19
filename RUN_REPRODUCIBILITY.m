function report=RUN_REPRODUCIBILITY(action,varargin)
if nargin<1,action='all';end
assert(strcmpi(action,'all'),'Use action all.');
p=inputParser;addParameter(p,'PythonExecutable','python',@(x)ischar(x)||isstring(x));addParameter(p,'WorkRoot','',@(x)ischar(x)||isstring(x));parse(p,varargin{:});
root=fileparts(mfilename('fullpath'));python=char(p.Results.PythonExecutable);work=char(p.Results.WorkRoot);
if isempty(work),work=fullfile(tempdir,['fatigue_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);end
runpy('prepare_runtime.py',true);
study=fullfile(work,'study');oldpath=path;restore=onCleanup(@()path(oldpath));addpath(fullfile(study,'code'));
assert(startsWith(which('RUN_ANALYSIS'),study),'Entry resolved outside execution directory');
core=RUN_ANALYSIS('all','PythonExecutable',python);assert(strcmp(core.Status,'PASS'));
addpath(fullfile(work,'tools'),'-begin');
meta=jsondecode(fileread(fullfile(study,'checks','execution','latest_execution_summary.json')));
fresh=fullfile(study,meta.ReproductionDirectory);
assert(isfolder(fresh),'Fresh study output was not found.');
projection=run_projection(root,fresh,work,python);
runpy('finish_runtime.py',false);
report=jsondecode(fileread(fullfile(work,'execution_report.json')));assert(strcmp(report.status,'PASS'));
fprintf('REPRODUCIBILITY_PASS %s\n',work);
 function runpy(script,withPackage)
  command=[q(python) ' -X utf8 ' q(fullfile(root,'tools',script)) ' --work-root ' q(work)];
  if withPackage,command=[command ' --package-root ' q(root)];end
  [status,output]=system(command);fprintf('%s\n',output);assert(status==0,'Python execution failed: %s',script);
 end
end
function out=q(s)
assert(~contains(s,'"'),'Quotes in paths are unsupported');out=['"' s '"'];
end
