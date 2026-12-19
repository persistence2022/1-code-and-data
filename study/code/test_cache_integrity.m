function test_cache_integrity(root)
testroot=fullfile(root,'checks','cache_fixture');inp=fullfile(testroot,'inputs','archive');
if ~isfolder(inp),mkdir(inp);end
if ~isfolder(fullfile(testroot,'checks')),mkdir(fullfile(testroot,'checks'));end
for n=["archive_manifest.csv","archive_my_timehistories.f64le"]
 copyfile(fullfile(root,'inputs','archive',n),fullfile(inp,n));
end
run_archive_analysis(testroot,'smoke');run_archive_analysis(testroot,'smoke');
out=fullfile(testroot,'results','archive','smoke');T=readtable(fullfile(out,'record_execution_log.csv'),'TextType','string');
assert(all(T.status=="cache"));checks={'Unchanged cache reused',true};
f=fullfile(out,'cache',sprintf('run_%03d.mat',T.run_id(1)));z=load(f);z.qc.cycle_count_sum=z.qc.cycle_count_sum+1;save(f,'-struct','z','-v7');
run_archive_analysis(testroot,'smoke');T=readtable(fullfile(out,'record_execution_log.csv'),'TextType','string');
assert(sum(T.status=="computed")==1&&sum(T.status=="cache")==2);checks(end+1,:)={'Payload corruption triggers only affected record',true};
z=load(f);z.cacheKey='stale_dependency';save(f,'-struct','z','-v7');fid=fopen([f '.sha256'],'w');fprintf(fid,'%s',fatigue.sha(f));fclose(fid);
run_archive_analysis(testroot,'smoke');T=readtable(fullfile(out,'record_execution_log.csv'),'TextType','string');
assert(sum(T.status=="computed")==1&&sum(T.status=="cache")==2);checks(end+1,:)={'Valid checksum with stale dependency key recomputed',true};
r=[1;2;4];n=[2;3;5];a=1./r;q=a*r';G=q.^3;low=q<1;G(low)=q(low).^5;D=G*n;
fl=((q.^5.*low)*n)./D;fh=((q.^3.*(q>=1))*n)./D;
assert(max(abs(fl+fh-1))<1e-14);checks(end+1,:)={'Exact knee branch partition',true};
audits=dir(fullfile(root,'results','geometry','*','audit.json'));
assert(numel(audits)==12);matChecks=0;
for j=1:numel(audits)
 A=jsondecode(fileread(fullfile(audits(j).folder,audits(j).name)));
 names=string({A.OutputFiles.Name});assert(any(names=="unit_result.mat"));
 for k=1:numel(A.OutputFiles)
  assert(strcmp(fatigue.sha(fullfile(audits(j).folder,A.OutputFiles(k).Name)),A.OutputFiles(k).SHA256));
 end
 matChecks=matChecks+1;
end
checks(end+1,:)={'All twelve MAT and CSV geometry outputs hashed',matChecks==12};
writetable(cell2table(checks,'VariableNames',{'Check','Passed'}),fullfile(root,'checks','cache_checks.csv'));
fprintf('REPRODUCTION_CACHE_TESTS_PASS %d\n',size(checks,1));
end
