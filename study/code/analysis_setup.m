function [root,c]=analysis_setup(root)
if nargin==0,root=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(root,'code'));c=jsondecode(fileread(fullfile(root,'config','config.json')));
c.KneeStress=c.FAT*(c.ReferenceCycles/c.KneeCycles)^(1/c.HighSlope);
maxNumCompThreads(c.Threads);rng(c.Seed,'twister');
end
