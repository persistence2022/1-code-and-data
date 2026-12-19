function run_geometry(stageRoot,protocolPath,protocolSHA256)
root=geometry_setup(stageRoot);
assert(nargin==3&&strlength(string(protocolSHA256))==64,'Analysis:FreezeRequired','Supply fixed protocol path and SHA256');
assert(strcmpi(geo_sha256(protocolPath),protocolSHA256),'Analysis:ProtocolMismatch','Fixed protocol hash mismatch');
pre=jsondecode(fileread(fullfile(root,'checks','geometry_preflight.json')));assert(strcmp(pre.Status,'PASS'));
ind=jsondecode(fileread(fullfile(root,'checks','geometry_input_independent_audit.json')));assert(strcmp(ind.status,'PASS'));
inp=fullfile(root,'inputs','geometry');cat=jsondecode(fileread(fullfile(inp,'section_variant_catalog.json')));assert(numel(cat)==12);
manifest=readtable(fullfile(inp,'input_manifest.csv'),'TextType','string');
codeFolder=fileparts(mfilename('fullpath'));codeFiles=dir(fullfile(codeFolder,'**','*.m'));codeEntries=struct('Name',{},'SHA256',{});
for j=1:numel(codeFiles)
 codePath=fullfile(codeFiles(j).folder,codeFiles(j).name);
 codeEntries(j)=struct('Name',strrep(erase(codePath,[codeFolder filesep]),filesep,'/'),'SHA256',geo_sha256(codePath));
end
codeHash=shaText(jsonencode(codeEntries));catalogHash=geo_sha256(fullfile(inp,'section_variant_catalog.json'));
for j=1:height(manifest)
 assert(strcmp(geo_sha256(fullfile(inp,manifest.Geometry(j),'model.json')),manifest.ModelSHA256(j)));
end
out=fullfile(root,'results','geometry');if ~isfolder(out),mkdir(out);end
startPath=fullfile(root,'checks','geometry_execution_start.json');
if isfile(startPath)
 start=jsondecode(fileread(startPath));assert(strcmp(start.ProtocolSHA256,protocolSHA256),'Analysis:ResumeProtocolMismatch');
 assert(strcmp(start.CodeSHA256,codeHash)&&strcmp(start.CatalogSHA256,catalogHash),'Analysis:ResumeCodeMismatch');
else
 geo_json(startPath,struct('UTC',char(datetime('now','TimeZone','UTC')),'ProtocolSHA256',protocolSHA256,'RegisteredStructures',12,'RightHandSides',36,...
  'InputManifestSHA256',geo_sha256(fullfile(inp,'input_manifest.csv')),'CodeSHA256',codeHash,'CodeFiles',codeEntries,'CatalogSHA256',catalogHash,'MATLAB',version,'Threads',maxNumCompThreads,...
  'Scope','Prespecified structural-section response holdout within shared N/X3 family; no fatigue query or spectrum processing in this module.'));
end
rows={};summaries={};coefficients={};geometry={};timerAll=tic;
for j=1:numel(cat)
 id=string(cat(j).ID);folder=fullfile(out,id);auditPath=fullfile(folder,'audit.json');source=fullfile(inp,id,'model.json');
 [model,adapt]=geo_load_model(source);model=geo_unit_cases(model);
 if isfile(auditPath)
  aud=jsondecode(fileread(auditPath));assert(strcmp(aud.Status,'PASS')&&strcmp(aud.ProtocolSHA256,protocolSHA256)&&strcmp(aud.ModelSHA256,adapt.SourceSHA256)&&strcmp(aud.CodeSHA256,codeHash));
  for f=1:numel(aud.OutputFiles)
   assert(strcmp(geo_sha256(fullfile(folder,aud.OutputFiles(f).Name)),aud.OutputFiles(f).SHA256),'Analysis:CacheChanged');
  end
  S=readtable(fullfile(folder,'group_peak_transfer.csv'),'TextType','string');T=readtable(fullfile(folder,'signed_material_point_influence.csv'),'TextType','string');G=readtable(fullfile(folder,'geometry_elements.csv'),'TextType','string');
  check=aud.Balance;elapsed=aud.Elapsed_s;fprintf('GEOMETRY_CACHE_PASS %s\n',id);
 else
  if ~isfolder(folder),mkdir(folder);end
  timer=tic;result=solve_structure(model,"",0);elapsed=toc(timer);check=geo_verify_unit_balance(model,result);assert(check.Passed);
  [T,S]=geo_extract(model,result,id);T.Topology=repmat(string(cat(j).Topology),height(T),1);S.Topology=repmat(string(cat(j).Topology),height(S),1);
  S.SourceGeometry=repmat(string(cat(j).SourceID),height(S),1);
  writetable(T,fullfile(folder,'signed_material_point_influence.csv'));writetable(S,fullfile(folder,'group_peak_transfer.csv'));
  writetable(result.EndActions,fullfile(folder,'unit_end_actions.csv'));writetable(result.Balance,fullfile(folder,'unit_global_balance.csv'));
  writetable(result.Energy,fullfile(folder,'unit_energy.csv'));writetable(result.Reactions,fullfile(folder,'unit_reactions.csv'));
  writetable(result.Displacements,fullfile(folder,'unit_displacements.csv'));writetable(result.JointActions,fullfile(folder,'unit_joint_actions.csv'));
  if isfield(result,'SystemCache'),result=rmfield(result,'SystemCache');end
  save(fullfile(folder,'unit_result.mat'),'result','-v7.3');
  erows=cell(numel(model.elements),1);
  for k=1:numel(model.elements)
   e=model.elements(k);a=model.nodes(e.n1,:);b=model.nodes(e.n2,:);
   erows{k}=table(id,k,e.parent_id,string(e.group),e.panel,a(1),a(2),a(3),b(1),b(2),b(3),e.outer_diameter_m,e.thickness_m,...
    'VariableNames',{'Geometry','Element','Parent','Group','Panel','x1_m','y1_m','z1_m','x2_m','y2_m','z2_m','D_m','t_m'});
  end
  G=vertcat(erows{:});writetable(G,fullfile(folder,'geometry_elements.csv'));
  files=[dir(fullfile(folder,'*.csv'));dir(fullfile(folder,'unit_result.mat'))];hs=struct('Name',{},'SHA256',{});
  for k=1:numel(files),hs(k)=struct('Name',files(k).name,'SHA256',geo_sha256(fullfile(folder,files(k).name)));end
  geo_json(auditPath,struct('Status','PASS','Geometry',id,'SourceGeometry',cat(j).SourceID,'Topology',cat(j).Topology,...
   'ProtocolSHA256',protocolSHA256,'ModelSHA256',adapt.SourceSHA256,'CodeSHA256',codeHash,'Elapsed_s',elapsed,'Balance',check,'Solver',result.Audit,'OutputFiles',hs));
  fprintf('GEOMETRY_FORMAL_PASS %s RHS 3 elapsed %.3fs\n',id,elapsed);
 end
 for c=1:3
  rows{end+1}=table(id,string(cat(j).Topology),string(model.cases(c).id),adapt.Nodes,adapt.Elements,elapsed/3,check.MaxForceClosure_N,check.MaxMomentClosure_Nm,check.MaxActualRelativeEnergyClosure,string('PASS'),...
   'VariableNames',{'Geometry','Topology','Case','Nodes','Elements','SharedSolveSecondsDividedByThree','MaximumForceClosure_N','MaximumMomentClosure_Nm','MaximumRelativeEnergyClosure','Status'});
 end
 summaries{j}=S;coefficients{j}=T;geometry{j}=G;
end
ledger=vertcat(rows{:});summary=vertcat(summaries{:});assert(height(ledger)==36&&height(summary)==108);
writetable(ledger,fullfile(out,'formal_36_case_ledger.csv'));writetable(summary,fullfile(out,'all_group_peak_transfer.csv'));
writetable(vertcat(coefficients{:}),fullfile(out,'all_signed_material_point_influence.csv'));writetable(vertcat(geometry{:}),fullfile(out,'all_geometry_elements.csv'));
queryRows={};diagnosticRows={};
for j=1:height(summary)
 one=summary(j,:);channel="My";if one.Case=="FAT_MZ",channel="Mz";end
 for gamma=[1,1.3]
  queryID=one.Geometry+"_"+one.Group+"_"+one.Case+"_G"+string(round(100*gamma));
  row=table(queryID,one.Geometry,one.Geometry,one.Topology,channel,one.Group,one.Case,gamma,one.k_peak_Pa_per_Nm*1e-6,abs(one.k_peak_Pa_per_Nm*1e-6)*gamma,one.Element,one.End,one.Node,one.theta_rad,...
   'VariableNames',{'QueryID','ModelID','Geometry','Topology','Channel','Group','Case','GammaM','MPa_per_Nm','EffectiveA','Element','End','Node','Theta_rad'});
  if one.Group=="lattice_leg",diagnosticRows{end+1}=row;else,queryRows{end+1}=row;end
 end
end
queries=vertcat(queryRows{:});diagnostics=vertcat(diagnosticRows{:});assert(height(queries)==144&&height(diagnostics)==72);
writetable(queries,fullfile(out,'new_queries.csv'));writetable(diagnostics,fullfile(out,'leg_diagnostic_queries.csv'));
geo_json(fullfile(root,'checks','geometry_formal_audit.json'),struct('Status','PASS','NewSectionVariants',12,'N',6,'X3',6,'FormalUnitCases',36,...
 'PrimaryGroupCasePeaks',72,'LegDiagnosticPeaks',36,'ElapsedTotal_s',toc(timerAll),'ProtocolSHA256',protocolSHA256,...
 'MaxForceClosure_N',max(ledger.MaximumForceClosure_N),'MaxMomentClosure_Nm',max(ledger.MaximumMomentClosure_Nm),'MaxEnergyRelativeError',max(ledger.MaximumRelativeEnergyClosure),...
 'Independence','New section parameters within one structural model family. Unit loads and member groups are nested within variants.'));
end
function h=shaText(t)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(t,'UTF-8'));
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
