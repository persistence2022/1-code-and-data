function report = RUN_ANALYSIS(action,varargin)
if nargin<1,action='all';end
assert(strcmpi(action,'all'),'Analysis:Action','Use action all.');
p=inputParser;addParameter(p,'PythonExecutable','',@(x)ischar(x)||isstring(x));parse(p,varargin{:});
source=fileparts(fileparts(mfilename('fullpath')));
report=execute_analysis(source,char(p.Results.PythonExecutable));
end
