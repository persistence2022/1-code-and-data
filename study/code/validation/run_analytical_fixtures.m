function report=run_analytical_fixtures(root)
if nargin<1,root=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
addpath(fullfile(root,'code'));
T=readtable(fullfile(root,'checks','analytical_fixtures.csv'),'Delimiter',',','TextType','string','VariableNamingRule','preserve');
checks={};
for j=1:height(T)
 r=sscanf(replace(T.Ranges(j),';',' '),'%f');n=sscanf(replace(T.Counts(j),';',' '),'%f');
 c=struct('KneeStress',T.Knee(j),'KneeCycles',T.KneeCycles(j),'LowSlope',T.LowSlope(j),'HighSlope',T.HighSlope(j),'CountTolerance',1e-10);
 G=fatigue.kernel(r,T.EffectiveA(j),c);D=G*n;
 err=abs(D/T.Damage(j)-1);checks(end+1,:)={"kernel_fixture_"+j,err,err<=2e-12};
 lo=T.EffectiveA(j)*r<c.KneeStress;fl=G(lo)*n(lo)/D;
 err=abs(fl-T.LowFraction(j));checks(end+1,:)={"branch_fraction_fixture_"+j,err,err<=2e-12};
 o=fatigue.prefix(r,n,c);dp=fatigue.prefix_eval(o,T.EffectiveA(j),c);
 err=abs(dp/T.Damage(j)-1);checks(end+1,:)={"prefix_fixture_"+j,err,err<=2e-12};
 o=fatigue.domain(r,n,[.5,2],c);
 a=unique([.5;1;2;exp(linspace(log(.5),log(2),131)).']);
 d0=fatigue.kernel(r,a,c)*n;d1=fatigue.kernel(o.r,a,c)*o.n;
 err=max(abs(d1./d0-1));checks(end+1,:)={"domain_fixture_"+j,err,err<=2e-12};
end
c=struct('KneeStress',1,'KneeCycles',1,'LowSlope',5,'HighSlope',3,'CountTolerance',1e-10);
r=[.125;.25;.5;1;2;4;8];n=(1:7).';p=fatigue.prefix(r,n,c);
a=[0;1e-30;1e-10;1./r;1e10];ref=fatigue.kernel(r,a,c)*n;got=fatigue.prefix_eval(p,a,c);
for j=1:numel(a)
 if ref(j)==0,err=abs(got(j));else,err=abs(got(j)/ref(j)-1);end
 checks(end+1,:)={"zero_small_knee_large_"+j,err,isfinite(err)&&err<=2e-12};
end
T=cell2table(checks,'VariableNames',{'Test','Error','Pass'});
fatigue.write(T,fullfile(root,'checks','matlab_analytical_fixture_checks.csv'));
report=struct('Status','PASS','Checks',height(T),'Failures',sum(~T.Pass),'MaxError',max(T.Error),...
 'Scope','Actual MATLAB fatigue kernels checked against independently generated Python analytical fixtures; no geometry evaluation');
if any(~T.Pass),report.Status='FAIL';end
fid=fopen(fullfile(root,'checks','matlab_analytical_fixture_report.json'),'w');fprintf(fid,'%s',jsonencode(report,PrettyPrint=true));fclose(fid);
assert(all(T.Pass),'Independent analytical fixtures failed.');disp(report);
end
