function report=run_efficiency(action,stageRoot)
if nargin<1,action='validate';end
if nargin<2,stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
here=fileparts(mfilename('fullpath'));addpath(here);maxNumCompThreads(2);
input=fullfile(stageRoot,'inputs','efficiency');out=fullfile(stageRoot,'results','efficiency');
check=fullfile(stageRoot,'checks','efficiency');if ~isfolder(out),mkdir(out);end;if ~isfolder(check),mkdir(check);end
diary(fullfile(check,['run_' char(action) '_' char(datetime('now','Format','yyyyMMdd_HHmmss')) '.log']));cl=onCleanup(@()diary('off'));
c=jsondecode(fileread(fullfile(input,'sn_config.json')));c.KneeStress=c.FAT*(c.ReferenceCycles/c.KneeCycles)^(1/c.HighSlope);
spec=readtable(fullfile(input,'spectra.csv'),'TextType','string');dom=readtable(fullfile(input,'domains.csv'),'TextType','string');
nodes=readtable(fullfile(input,'nodes.csv'),'TextType','string');Q=readtable(fullfile(input,'queries.csv'),'TextType','string');
assert(height(Q)==144&&numel(unique(Q.QueryID))==144&&all(isfinite(Q.EffectiveA)&Q.EffectiveA>0));
methods=["PooledDense","FullPrefix","DomainDensePooled","DomainMomentDensePooled","DomainIndexPooled","DomainDensePrefix","DomainIndexPrefix"];
protocol=struct('RelativeTolerance',1e-10,'Threads',2,'Seed',20261009,...
 'Repetitions',21,'QueryCounts',[1,16,128,1024],'InnerRepeats',[200,100,20,5],'OutsideFractions',[0,.25,.5,1],...
 'BuildInnerRepeats',20,'Methods',methods,'KnownFormalQueries',144,...
 'ValidationLogHalfwidthMultiplier',8,'ValidationGridPoints',129,'ExtremeMultipliers',[1e-30,1e-15,1e15,1e30],...
 'Scope','144 structural queries and deterministic numerical stress tests.');
writejson(fullfile(check,'prespecified_efficiency_protocol.json'),protocol);
files=[dir(fullfile(here,'*.m'));dir(fullfile(input,'*.csv'));dir(fullfile(input,'*.json'))];hashes={};
for j=1:numel(files),p=fullfile(files(j).folder,files(j).name);hashes(end+1,:)={strrep(p,[stageRoot filesep],''),index_sha(p),files(j).bytes};end
hashes(end+1,:)={'checks/efficiency/prespecified_efficiency_protocol.json',index_sha(fullfile(check,'prespecified_efficiency_protocol.json')),NaN};
H=cell2table(hashes,'VariableNames',{'RelativePath','SHA256','Bytes'});writetable(H,fullfile(check,'input_code_manifest.csv'));
cacheKey=index_sha(fullfile(check,'input_code_manifest.csv'));
payload={};validation={};invalid={};speed={};build={};rng(protocol.Seed,'twister');
for ch=["My","Mz"]
 t=spec(spec.Channel==ch,:);s=struct('r',t.Range,'n',t.Count);d=dom(dom.SourceChannel==ch&dom.Factor==3,:);assert(height(d)==1);
 b=[d.ALower,d.AUpper];objs=cell(size(methods));
 for mi=1:numel(methods)
  objs{mi}=build_index(methods(mi),s,b,c);o=objs{mi};resident=numbytes(o);core=resident;if isfield(o,'backup'),core=resident-numbytes(o.backup);end
  payload(end+1,:)={ch,methods(mi),numel(s.r),d.InternalNodes,d.CoreNodes,core,resident};
 end
 nd=nodes(nodes.RepID==d.RepID,:);o=objs{3};assert(isequal(o.r,nd.Range)&&max(abs(o.n-nd.Count))<=1e-10*max(nd.Count));
 assert(numbytes(objs{5})-numbytes(objs{5}.backup)==24*d.InternalNodes+40);
 assert(numbytes(objs{2})==24*numel(s.r)+24);
 for bad={-1,Inf,NaN}
  for mi=1:numel(methods)
   rejected=false;try,evaluate_index(objs{mi},bad{1},c);catch err,rejected=strcmp(err.identifier,'Index:InvalidQuery');end
   assert(rejected);invalid(end+1,:)={ch,methods(mi),string(bad{1}),rejected};
  end
 end
 known=Q(Q.Channel==ch,:);center=mean(log(b));hw=diff(log(b))/2;knee=c.KneeStress./s.r;
 ak=[knee-eps(knee),knee,knee+eps(knee)];grid=exp(linspace(center-8*hw,center+8*hw,129))';
 a=[known.EffectiveA;ak(:);grid;0;exp(center)*protocol.ExtremeMultipliers(:);b(:)];
 ids=[known.QueryID;"knee-"+(1:numel(knee))';"knee="+(1:numel(knee))';"knee+"+(1:numel(knee))';"loggrid"+(1:numel(grid))';"zero";"extreme"+(1:4)';"domain_lower";"domain_upper"];
 ref=index_kernel(s.r,s.n,a,c);assert(all(isfinite(ref)));
 for mi=1:numel(methods)
  [v,outside]=evaluate_index(objs{mi},a,c);rel=zeros(size(a));positive=ref>0;rel(positive)=abs(v(positive)./ref(positive)-1);rel(~positive)=abs(v(~positive));
  assert(all(isfinite(v))&&max(rel)<=protocol.RelativeTolerance,'Index:ValidationFailure','Numerical equality failed.');
  for j=1:numel(a),validation(end+1,:)={ch,methods(mi),ids(j),a(j),ref(j),v(j),rel(j),outside(j)};end
 end
 if strcmpi(action,'benchmark')||strcmpi(action,'all')
  for mi=1:numel(methods),build_index(methods(mi),s,b,c);end
  for rep=1:protocol.Repetitions
   for mi=randperm(numel(methods))
    tt=tic;for ii=1:protocol.BuildInnerRepeats,obj=build_index(methods(mi),s,b,c);end;elapsed=toc(tt)/protocol.BuildInnerRepeats;assert(~isempty(obj));
    build(end+1,:)={ch,methods(mi),rep,elapsed};
   end
  end
  for qi=1:numel(protocol.QueryCounts)
   nq=protocol.QueryCounts(qi);inner=protocol.InnerRepeats(qi);
   for frac=protocol.OutsideFractions
    nout=round(nq*frac);nin=nq-nout;ni=floor(nout/2);
    ai=exp(linspace(log(b(1)*1.0001),log(b(2)/1.0001),nin))';
    al=exp(linspace(log(b(1)/3),log(b(1)/1.1),ni))';ah=exp(linspace(log(b(2)*1.1),log(b(2)*3),nout-ni))';
    aq=[ai;al;ah];aq=aq(randperm(numel(aq)));refq=index_kernel(s.r,s.n,aq,c);
    speed=[speed;timing(objs,methods,ch,'synthetic',aq,refq,frac,inner,c,protocol)];
   end
  end
  aq=known.EffectiveA;refq=index_kernel(s.r,s.n,aq,c);
  speed=[speed;timing(objs,methods,ch,'known_geometry',aq,refq,mean(aq<b(1)|aq>b(2)),20,c,protocol)];
 end
end
writetable(cell2table(payload,'VariableNames',{'Channel','Method','SourceNodes','InternalNodes','PositiveNodes','CoreBytes','ResidentBytes'}),fullfile(out,'payload.csv'));
writetable(cell2table(validation,'VariableNames',{'Channel','Method','QueryID','EffectiveA','ReferenceDamage','Damage','RelError','FallbackUsed'}),fullfile(out,'numerical_consistency.csv'));
writetable(cell2table(invalid,'VariableNames',{'Channel','Method','Input','Rejected'}),fullfile(check,'invalid_input_checks.csv'));
if ~isempty(speed)
 writetable(cell2table(speed,'VariableNames',{'Channel','Workload','Method','QueryCount','OutsideFraction','Repetition','InnerRepeats','Seconds','MaxRelError'}),fullfile(out,'query_timings.csv'));
 writetable(cell2table(build,'VariableNames',{'Channel','Method','Repetition','Seconds'}),fullfile(out,'construction_timings.csv'));
end
report=struct('Status','PASS','MATLAB',version,'Computer',computer,'Threads',2,'Repetitions',21,'CacheKey',cacheKey,...
 'CachedNumericalObjectsReused',false,'ConsistencyRecords',size(validation,1),'MaxRelError',max(cell2mat(validation(:,7))),...
 'QueryTimingRecords',size(speed,1),'ConstructionTimingRecords',size(build,1),'InvalidInputChecks',size(invalid,1));
writejson(fullfile(check,['efficiency_' char(action) '_summary.json']),report);disp(report)
end
function rows=timing(objs,methods,ch,workload,a,ref,frac,inner,c,p)
rows={};for mi=1:numel(methods),evaluate_index(objs{mi},a,c);end
for rep=1:p.Repetitions
 for mi=randperm(numel(methods))
  tt=tic;for j=1:inner,d=evaluate_index(objs{mi},a,c);end;dt=toc(tt)/inner;
  rows(end+1,:)={ch,string(workload),methods(mi),numel(a),frac,rep,inner,dt,max(abs(d./ref-1))};
 end
end
end
function bytes=numbytes(o)
bytes=0;fields=fieldnames(o);
for i=1:numel(fields)
 x=o.(fields{i});if isnumeric(x),v=whos('x');bytes=bytes+v.bytes;elseif isstruct(x),bytes=bytes+numbytes(x);end
end
end
function writejson(path,z)
fid=fopen(path,'w');assert(fid>0);cleanup=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(z,PrettyPrint=true));
end
