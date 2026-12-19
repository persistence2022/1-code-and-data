function hybrid_models(mode)
% Component-wise factorial comparison at the original discrete thicknesses.
if nargin==0,mode='all';end
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'evidence');
stage=getenv('FATIGUE_STUDY');assert(isfolder(stage));
inp=fullfile(stage,'inputs','geometry');
addpath(fullfile(stage,'code','geometry'));geometry_setup(stage);
rd=@(p)readtable(p,'VariableNamingRule','preserve','TextType','string');
mf=rd(fullfile(inp,'input_manifest.csv'));P=rd(fullfile(out,'paired_positions.csv'));
if strcmp(mode,'pilot'),ids=[1 7];out=fullfile(root,'work');else,ids=1:12;end
cases=["Fx","Fy","Fz","Mx","My","Mz","MixA","MixB"];
sc=[.01 .01 .01 1 1 1];A=[.006 .007 -.005 .45 -.52 .91;-.008 -.009 .006 -.76 .81 .34];
vec=[diag(sc);A];pts=[];checks=[];tk=tic;
for v=1:2
for i=ids
 key=mf.Geometry(i);
 [b,t0]=geo_load_model(char(fullfile(inp,'source',mf.SourceGeometry(i),'model.json')));
 [m,t1]=geo_load_model(char(fullfile(inp,key,'model.json')));
 assert(strcmpi(t0.SourceSHA256,mf.SourceSHA256(i))&&strcmpi(t1.SourceSHA256,mf.ModelSHA256(i)));
 assert(isequaln(b.nodes,m.nodes)&&isequaln(b.rigid_links,m.rigid_links)&&isequaln(b.fixed_nodes,m.fixed_nodes)&&isequaln(b.point_masses,m.point_masses))
 assert(isequaln(rmfield(m.elements,'thickness_m'),rmfield(b.elements,'thickness_m')))
 groups=string({m.elements.group});
 changed=([b.elements.thickness_m]~=[m.elements.thickness_m]);
 assert(isequal(sort(unique(groups(changed))),["lattice_brace","lattice_crossbar"]))
 take=groups=="lattice_brace";
 if v==2,take=groups=="lattice_crossbar";end
 t=[b.elements.thickness_m];orig=[m.elements.thickness_m];t(take)=orig(take);
 assert(any(t~=[b.elements.thickness_m]) && any(t~=orig))
 for h=1:numel(t),m.elements(h).thickness_m=t(h);end
 assert(max(abs([m.elements.thickness_m]-t))==0)
 m=geo_unit_cases(m);m.cases=repmat(m.cases(1),8,1);
 for j=1:8,m.cases(j).id=char(cases(j));m.cases(j).nodal=[m.key_nodes.cut vec(j,:)];end
 assert(all(arrayfun(@(c) isempty(c.element_loads_global_N_m)&&norm(c.gravity_m_s2)==0,m.cases)))
 R=solve_structure(m,"",0);B=R.Balance;E=R.Energy;
 assert(max(abs(B.AppliedForceNorm_N-vecnorm(vec(:,1:3),2,2)))<1e-10)
 assert(max(abs(B.AppliedMomentNorm_Nm-vecnorm(vec(:,4:6)+cross(repmat(m.nodes(m.key_nodes.cut,:),8,1),vec(:,1:3),2),2,2)))<1e-10)
 gap=[max(B.ForceClosure_N),max(B.MomentClosure_Nm),max(abs(E.SumElement_J-E.ExternalWork_J)./max(abs(E.ExternalWork_J),realmin)),R.Audit.max_static_relative_residual];
 assert(max(gap)<1e-6)
 [T,~]=geo_extract(m,R,key);target=P(P.Geometry==key,:);assert(height(target)==4);err=0;
 for j=1:4
  pt=target(j,:);p=T(T.Element==pt.Element&T.End==pt.End&T.Group==pt.Group&T.Node==pt.Node,:);
  assert(height(p)==8);[ok,k]=ismember(cases,p.Case);assert(all(ok));p=p(k,:);
  local=(pt.Group=="lattice_brace" && v==1)||(pt.Group=="lattice_crossbar" && v==2);
  assert(max(abs(p.t_m-(pt.t0*(~local)+pt.t1*local)))<1e-13)
  a=pt.theta_rad;z=p.a_Pa_per_Nm+p.b_Pa_per_Nm*cos(a)+p.c_Pa_per_Nm*sin(a);
  kk=z(1:6)'./sc;
  err=max(err,max(abs(A*kk'-z(7:8))./(abs(A)*abs(kk'))));
  pts=[pts;v pt.PairID kk p.t_m(1)];
 end
 assert(err<1e-8);checks=[checks;v i height(B) gap err];
 fprintf('Hybrid %d model %d of 12. %.1f s.\n',v,i,toc(tk))
end
end
writetable(array2table(pts,'VariableNames',{'Hybrid','PairID','Fx','Fy','Fz','Mx','My','Mz','thickness_m'}),fullfile(out,'hybrid_positions.csv'))
writetable(array2table(checks,'VariableNames',{'Hybrid','geometry_index','cases','force_N','moment_Nm','relative_energy','residual','combo_gap'}),fullfile(out,'hybrid_checks.csv'))
disp(max(checks,[],1))
end
