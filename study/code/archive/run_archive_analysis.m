function report = run_archive_analysis(stageRoot, mode)
if nargin<1 || strlength(string(stageRoot))==0
    stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
if nargin<2,mode='smoke';end
here=fileparts(mfilename('fullpath'));addpath(here);
cfgFile=fullfile(here,'archive_config.json');cfg=jsondecode(fileread(cfgFile));
inputs=fullfile(stageRoot,'inputs','archive');
out=fullfile(stageRoot,'results','archive',char(mode));if ~isfolder(out),mkdir(out);end
check=fullfile(stageRoot,'checks');
cache=fullfile(out,'cache');if ~isfolder(cache),mkdir(cache);end
opts=detectImportOptions(fullfile(inputs,'archive_manifest.csv'),'TextType','string','VariableNamingRule','preserve');
opts=setvartype(opts,{'path','file','dlc','sha256','canonical_total_key'},'string');
T=readtable(fullfile(inputs,'archive_manifest.csv'),opts);
if strcmp(mode,'smoke')
    ds=unique(T.dlc);chosen=ds([1,ceil(numel(ds)/2),numel(ds)]);ids=zeros(1,3);
    for j=1:3,ids(j)=find(T.dlc==chosen(j),1);end
elseif strcmp(mode,'full'),ids=1:height(T);
else,error('archive:Mode','mode must be smoke or full');end
codeFiles=dir(fullfile(here,'**','*.m'));
codeFiles=codeFiles(~startsWith({codeFiles.name},'plot_')); keytxt=fileread(cfgFile);
for j=1:numel(codeFiles),keytxt=[keytxt fileread(fullfile(codeFiles(j).folder,codeFiles(j).name))];end
codeHash=hashText(keytxt);inputHash=fileHash(fullfile(inputs,'archive_my_timehistories.f64le'));
key=hashText([codeHash inputHash fileHash(fullfile(inputs,'archive_manifest.csv'))]);
logRows=cell(numel(ids),6);allQC=cell(numel(ids),1);allDomain=cell(numel(ids),1);allQuery=cell(numel(ids),1);allNodes=cell(numel(ids),1);
sourceSpectra=cell(numel(ids),1);timer=tic;
for ii=1:numel(ids)
    run=ids(ii);t0=tic;filename=fullfile(cache,sprintf('run_%03d.mat',run));status="computed";
    try
        valid=false;sidecar=[filename '.sha256'];
        if isfile(filename)&&isfile(sidecar)
            try
                if strcmp(strtrim(fileread(sidecar)),fileHash(filename))
                    z=load(filename,'cacheKey');valid=isfield(z,'cacheKey')&&strcmp(z.cacheKey,key);
                end
            catch,valid=false;end
        end
        if valid
            z=load(filename);qc=z.qc;domains=z.domains;queries=z.queries;nodes=z.nodes;spectrum=z.spectrum;status="cache";
        else
            fid=fopen(fullfile(inputs,'archive_my_timehistories.f64le'),'r','ieee-le');assert(fid>0);
            cleanup=onCleanup(@()fclose(fid));fseek(fid,T.offset_bytes(run),'bof');v=fread(fid,[2,T.data_rows(run)],'double=>double')';clear cleanup
            [qc,domains,queries,nodes,spectrum]=analyzeRecord(T(run,:),v,cfg);
            cacheKey=key;save(filename,'cacheKey','qc','domains','queries','nodes','spectrum','-v7');
            fid=fopen(sidecar,'w');assert(fid>0);fprintf(fid,'%s',fileHash(filename));fclose(fid);
        end
        allQC{ii}=qc;allDomain{ii}=domains;allQuery{ii}=queries;allNodes{ii}=nodes;sourceSpectra{ii}=spectrum;
        logRows(ii,:)={run,string(T.file(run)),status,toc(t0),key,""};
    catch err
        logRows(ii,:)={run,string(T.file(run)),"FAILED",toc(t0),key,string(getReport(err,'extended','hyperlinks','off'))};
    end
    writetable(cell2table(logRows(1:ii,:),'VariableNames',{'run_id','file','status','seconds','cache_key','error'}),fullfile(out,'record_execution_log.csv'));
    if mod(ii,25)==0||ii==numel(ids),fprintf('archive %s %d/%d records\n',mode,ii,numel(ids));end
end
failed=cellfun(@(x)isempty(x),allQC);assert(~any(failed),'archive:FailedRecords','Some records failed; see record_execution_log.csv');
QC=vertcat(allQC{:});D=vertcat(allDomain{:});Q=vertcat(allQuery{:});N=vertcat(allNodes{:});
writetable(QC,fullfile(out,'record_qc.csv'));writetable(D,fullfile(out,'domain_summary.csv'));
writetable(Q,fullfile(out,'query_results.csv'));writetable(N,fullfile(out,'spectrum_nodes.csv'));
save(fullfile(out,'source_spectra.mat'),'sourceSpectra','ids','cfg','key','-v7');
report=struct('status','PASS','mode',mode,'records',numel(ids),'domains',height(D),'queries',height(Q), ...
    'code_and_config_sha256',codeHash,'input_binary_sha256',inputHash,'cache_key',key,'elapsed_seconds',toc(timer), ...
    'max_positive_relative_error',max(D.max_positive_relative_error),'max_direct_moment_relative_error',max(D.max_direct_moment_relative_error), ...
    'max_pure3_relative_error',max(D.max_pure3_relative_error),'max_pure5_relative_error',max(D.max_pure5_relative_error), ...
    'max_count_relative_error',max(D.count_relative_error),'matlab_version',version,'failed_records',0);
assert(max([report.max_positive_relative_error,report.max_direct_moment_relative_error,report.max_pure3_relative_error,report.max_pure5_relative_error,report.max_count_relative_error])<cfg.relative_error_tolerance);
writejson(fullfile(check,['archive_' char(mode) '_validation.json']),report);disp(report)
end
function [qc,domains,queries,nodes,spectrum]=analyzeRecord(meta,v,cfg)
t=v(:,1);my=v(:,2);dt=diff(t);assert(all(isfinite(v),'all')&&all(dt>0)&&max(abs(dt-.05))<1e-8);
cycles=archivecore.rainflow_astm(my);positive=cycles(:,2)>0;cycles=cycles(positive,:);
[r,~,g]=unique(cycles(:,2));n=accumarray(g,cycles(:,1));assert(all(r>0)&&all(n>0));
r0=sqrt(min(r))*sqrt(max(r));z=r/r0;K=numel(r);run=meta.run_id;stratum=meta.stratum_id;
[rev,~]=archivecore.turning_points(my);
qc=table(run,meta.dlc,stratum,meta.sha256,height(meta),numel(t),t(end)-t(1),min(dt),max(dt),numel(rev),size(cycles,1),sum(cycles(:,1)==1),sum(cycles(:,1)==.5),sum(cycles(:,1)),K,min(r),max(r),r0, ...
 'VariableNames',{'run_id','dlc','stratum_id','raw_sha256','manifest_row_count','samples','duration_s','minimum_dt_s','maximum_dt_s','reversal_count','cycle_rows','closed_cycle_rows','half_cycle_rows','cycle_count_sum','support_count','min_range_Nm','max_range_Nm','geometric_range_Nm'});
nodes=table(repmat(run,K,1),r,n,z,'VariableNames',{'run_id','range_Nm','cycle_weight','z'});
spectrum=struct('run_id',run,'cycles_Count_Range_Mean_Start_End',cycles,'range_Nm',r,'weight',n,'z',z,'geometric_range_Nm',r0);
dr=cell(0,30);qr=cell(0,20);domain=0;
for a0=reshape(cfg.centers,1,[])
 for rho=reshape(cfg.domain_multipliers,1,[])
  domain=domain+1;aL=a0/rho;aU=a0*rho;
  low=z<=1/aU;high=z>=1/aL;mid=~low&~high;
  [zp,np]=positivePayload(z,n,low,mid,high);
  a=exp(linspace(log(aL),log(aU),cfg.query_count_per_domain))';
  full=damage(z,n,a);pos=damage(zp,np,a);
  direct=a.^5*sum(n(low).*z(low).^5)+a.^3*sum(n(high).*z(high).^3)+damage(z(mid),n(mid),a);
  D0=damage(z,n,a0);scalar3=D0*(a/a0).^3;scalar5=D0*(a/a0).^5;
  [p3,w3]=tailPayload(z,n,3);[p5,w5]=tailPayload(z,n,5);
  pure3=a.^3*sum(n.*z.^3);pure3hat=a.^3*sum(w3.*p3.^3);
  pure5=a.^5*sum(n.*z.^5);pure5hat=a.^5*sum(w5.*p5.^5);
  q=a*z';highq=q>=1;hd=(q.^3.*highq)*n;fraction=hd./full;
  fractionLow=((q.^5.*(q<1))*n)./full;
  assert(max(abs(fraction+fractionLow-1))<1e-12,'archive:BranchPartition');
  epos=pos./full-1;edir=direct./full-1;e3=scalar3./full-1;e5=scalar5./full-1;
  ep3=pure3hat./pure3-1;ep5=pure5hat./pure5-1;
  countErr=abs(sum(np)/sum(n)-1);P=numel(zp);I=sum(mid);
  dr(end+1,:)={run,meta.dlc,stratum,domain,a0,rho,aL,aU,K,I,sum(low),sum(high),P,16*K,16*P+16,16*I+32,(16*P+16)/(16*K),(16*I+32)/(16*K),max(abs(epos)),max(abs(edir)),max(abs(ep3)),max(abs(ep5)),countErr,max(abs(e3)),max(abs(e5)),min(fraction),max(fraction),sum(n(mid))/sum(n),sum(np<0),min(np)};
  for j=1:numel(a)
   qr(end+1,:)={run,domain,a0,rho,a(j),full(j),pos(j),direct(j),scalar3(j),scalar5(j),epos(j),edir(j),e3(j),e5(j),fraction(j),pure3(j),pure3hat(j),pure5(j),pure5hat(j),fractionLow(j)};
  end
 end
end
domains=cell2table(dr,'VariableNames',{'run_id','dlc','stratum_id','domain_id','a0','rho','a_lower','a_upper','source_nodes','interior_nodes','low_tail_nodes','high_tail_nodes','positive_nodes','full_numeric_bytes','positive_numeric_bytes','direct_moment_numeric_bytes','positive_payload_ratio','direct_moment_payload_ratio','max_positive_relative_error','max_direct_moment_relative_error','max_pure3_relative_error','max_pure5_relative_error','count_relative_error','max_scalar3_relative_error','max_scalar5_relative_error','min_high_damage_fraction','max_high_damage_fraction','interior_cycle_count_fraction','negative_payload_weights','minimum_payload_weight'});
queries=cell2table(qr,'VariableNames',{'run_id','domain_id','a0','rho','a','full_dimensionless_damage','positive_dimensionless_damage','direct_moment_dimensionless_damage','scalar3_dimensionless_damage','scalar5_dimensionless_damage','positive_relative_error','direct_moment_relative_error','scalar3_relative_error','scalar5_relative_error','high_branch_damage_fraction','pure3_reference','pure3_reconstructed','pure5_reference','pure5_reconstructed','low_branch_damage_fraction'});
end
function d=damage(z,n,a)
if isempty(z),d=zeros(numel(a),1);return;end
q=a(:)*z(:)';v=q.^3;low=q<1;v(low)=q(low).^5;d=v*n(:);
end
function [r,w]=positivePayload(z,n,low,mid,high)
r=z(mid);w=n(mid);[rl,wl]=tailPayload(z(low),n(low),5);[rh,wh]=tailPayload(z(high),n(high),3);
r=[r;rl;rh];w=[w;wl;wh];[r,idx]=sort(r);w=w(idx);
end
function [r,w]=tailPayload(z,n,p)
if numel(z)<2,r=z;w=n;return;end
C=sum(n);scaled=(z/z(end)).^p;theta=(sum(n.*scaled)/C-scaled(1))/(scaled(end)-scaled(1));
assert(theta>=-1e-14&&theta<=1+1e-14);theta=min(1,max(0,theta));r=z([1,end]);w=C*[1-theta;theta];keep=w>0;r=r(keep);w=w(keep);
end
function out=fileHash(path)
fid=fopen(path,'r');assert(fid>0);c=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),b=fread(fid,1048576,'*uint8');md.update(b);end
out=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function out=hashText(s)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(s,'UTF-8'));out=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function writejson(path,value)
fid=fopen(path,'w','n','UTF-8');assert(fid>0);c=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(value,'PrettyPrint',true));
end
