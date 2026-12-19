function root=geometry_setup(stageRoot)
if nargin==0||strlength(string(stageRoot))==0
 root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
else
 root=char(stageRoot);
end
assert(isfolder(fullfile(root,'inputs','geometry')));
p=fileparts(mfilename('fullpath'));addpath(p,fullfile(p,'kernel'));
maxNumCompThreads(2);
end
