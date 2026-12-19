function six_structure(mode)
% Six simultaneous cut actions. Output coefficients Pa/N and Pa/(N m).
if nargin==0,mode='all';end
here=fileparts(fileparts(mfilename('fullpath')));
work=fullfile(here,'work');out=fullfile(here,'evidence');
stage=getenv('FATIGUE_STUDY');assert(isfolder(stage));
inp=fullfile(stage,'inputs','geometry');
addpath(fullfile(stage,'code','geometry'))
geometry_setup(stage);
rd=@(path) readtable(path,'TextType','string','VariableNamingRule','preserve');
mf=rd(fullfile(inp,'input_manifest.csv'));
P=rd(fullfile(out,'paired_positions.csv'));assert(isequal(P.PairID,(1:48)'))
B=rd(fullfile(stage,'inputs','core','prior_screen_queries.csv'));
B=B(B.GammaM==1&B.Role=="primary"&B.Case=="FAT_MY_045",:);
Q=rd(fullfile(stage,'results','geometry','all_group_peak_transfer.csv'));
Q=Q(Q.Role=="primary"&Q.Case=="FAT_MY_045",:);
if strcmp(mode,'pilot'),ids=[1,7];out=work;else,ids=1:12;end
cases=["Fx","Fy","Fz","Mx","My","Mz","Combined","Bend45"];
scale=[0.01 0.01 0.01 1 1 1];combo=[.004 -.003 .005 -.6 .9 .5];
vec=[diag(scale);combo;0 0 0 -1/sqrt(2) 1/sqrt(2) 0];
checks={};pts={};tic
for i=ids
 gid=mf.Geometry(i);b=mf.SourceGeometry(i);assert("BASE_"+gid==b)
 paths=[fullfile(inp,'source',b,'model.json'),fullfile(inp,gid,'model.json')];
 hashes=[mf.SourceSHA256(i),mf.ModelSHA256(i)];
 rows=P(P.Geometry==gid,:);assert(height(rows)==4)
 for j=1:2
  [m,rec]=geo_load_model(char(paths(j)));assert(strcmpi(rec.SourceSHA256,hashes(j)))
  m=geo_unit_cases(m);
  m.cases=repmat(m.cases(1),numel(cases),1);
  for sub=1:numel(cases)
   m.cases(sub).id=char(cases(sub));
   m.cases(sub).nodal=[m.key_nodes.cut vec(sub,:)];
  end
  result=solve_structure(m,"",0);
  R=result.Balance;E=result.Energy;assert(height(R)==8);
  assert(max(abs(R.AppliedForceNorm_N-vecnorm(vec(:,1:3),2,2)))<1e-10)
  assert(max(abs(R.AppliedMomentNorm_Nm-vecnorm(vec(:,4:6)+cross(repmat(m.nodes(m.key_nodes.cut,:),8,1),vec(:,1:3),2),2,2)))<1e-10)
  energy=max(abs(E.SumElement_J-E.ExternalWork_J)./max(abs(E.ExternalWork_J),realmin));
  corr=[max(R.ForceClosure_N) max(R.MomentClosure_Nm) energy result.Audit.max_static_relative_residual];
  assert(max(corr)<1e-6)
  % For any unit action geo_extract returns a signed stress per applied load.
  % Its Pa_per_Nm labels are divided here by the actual N or N m scale.
  [T,peak]=geo_extract(m,result,gid);
  if j==1,ref=B(B.Geometry==b,:);else,ref=Q(Q.Geometry==gid,:);end
  assert(height(ref)==2)
  err45=0;
  for c=1:2
   pk=peak(peak.Group==ref.Group(c)&peak.Case=="Bend45",:);assert(height(pk)==1)
   err45=max(err45,abs(pk.k_peak_Pa_per_Nm/ref.k_peak_Pa_per_Nm(c)-1));
  end
  gaps=zeros(4,3);
  for p=1:4
   pt=rows(p,:);g=T(T.Element==pt.Element&T.End==pt.End&T.Node==pt.Node&T.Group==pt.Group,:);
   [ok,h]=ismember(cases,g.Case);assert(all(ok)&&height(g)==8)
   g=g(h,:);a=pt.theta_rad;
   stress=(g.a_Pa_per_Nm+g.b_Pa_per_Nm*cos(a)+g.c_Pa_per_Nm*sin(a))';
   coeff=stress(1:6)./scale;
   if j==1,orig=[pt.y0 pt.z0];else,orig=[pt.y1 pt.z1];end
   gaps(p,1)=max(abs(orig-coeff(5:6)))/max(abs(orig));
   gaps(p,2)=abs(dot(coeff,combo)-stress(7))/sum(abs(coeff.*combo));
   gaps(p,3)=abs((coeff(5)-coeff(4))/sqrt(2)-stress(8))/max(abs(coeff(4:5)));
   pts{end+1}=[pt.PairID j coeff];
  end
  test=[i j corr err45 max(gaps,[],1)];
  if strcmp(mode,'pilot'),disp(test);end
  assert(max(test(7:end))<5e-7)
  checks{end+1}=test;
 end
 fprintf('%s, 16 cut actions checked at %.1f s\n',gid,toc)
end
p=array2table(vertcat(pts{:}),'VariableNames',{'PairID','stage','Fx','Fy','Fz','Mx','My','Mz'});
e=array2table(vertcat(checks{:}),'VariableNames',{'geometry_index','stage','force_N','moment_Nm','relative_energy','static_residual','peak45','gap_two','gap_combo','gap45'});
writetable(p,fullfile(out,'six_positions.csv'));writetable(e,fullfile(out,'six_models.csv'));
disp(max(e{:,3:end},[],1))
fprintf('PASS %s. %d pairs, %d cases, %d points.\n',version,numel(ids),numel(ids)*16,height(p)/2);
end
