function paired_structure(mode)
if nargin==0,mode='all';end
here=fileparts(fileparts(mfilename('fullpath')));
work=fullfile(here,'work');out=fullfile(here,'evidence');
stage=getenv('FATIGUE_STUDY');assert(isfolder(stage));
inp=fullfile(stage,'inputs','geometry');
addpath(fullfile(stage,'code','geometry'))
geometry_setup(stage);
mf=readtable(fullfile(inp,'input_manifest.csv'),'TextType','string','VariableNamingRule','preserve');
P=readtable(fullfile(stage,'inputs','core','prior_screen_queries.csv'),'TextType','string','VariableNamingRule','preserve');
Q=readtable(fullfile(stage,'results','geometry','all_group_peak_transfer.csv'),'TextType','string','VariableNamingRule','preserve');
P=P(P.GammaM==1 & P.Role=="primary",:);
Q=Q(Q.Role=="primary",:);
assert(height(P)==height(Q) && height(P)==72);
pilot=strcmp(mode,'pilot');
if pilot,ids=[1,7];out=work;else,ids=1:12;end
points={};checks={};tic
for i=ids
 gid=mf.Geometry(i);b=mf.SourceGeometry(i);assert("BASE_"+gid==b)
 paths=[fullfile(inp,'source',b,'model.json'),fullfile(inp,gid,'model.json')];
 hashes=[mf.SourceSHA256(i),mf.ModelSHA256(i)]; pts=cell(2,1);peaks=cell(2,1);
 for j=1:2
  [m,rec]=geo_load_model(char(paths(j)));assert(strcmpi(rec.SourceSHA256,hashes(j)))
  m=geo_unit_cases(m);
  if j==1
   bm=m;target=P(P.Geometry==b,:);
  else
   assert(isequaln(bm.nodes,m.nodes)&&isequaln(bm.fixed_nodes,m.fixed_nodes)&&isequaln(bm.rigid_links,m.rigid_links));
   assert(isequaln(bm.point_masses,m.point_masses))
   u=rmfield(bm.elements,'thickness_m');v=rmfield(m.elements,'thickness_m');
   assert(isequaln(u,v),'Different non-thickness fields found')
   assert(any([bm.elements.thickness_m]~=[m.elements.thickness_m]))
   target=Q(Q.Geometry==gid,:);
  end
  result=solve_structure(m,"",0);
  check=geo_verify_unit_balance(m,result);assert(check.Passed);
  [T,B]=geo_extract(m,result,gid);
  part=B(B.Role=="primary",:);assert(height(part)==6 && height(target)==6)
  diff=zeros(6,1);
  for y=1:6
    mmx=part.Case==target.Case(y)&part.Group==target.Group(y);assert(nnz(mmx)==1);
    diff(y)=abs(part.k_peak_Pa_per_Nm(mmx)/target.k_peak_Pa_per_Nm(y)-1);
  end
  assert(max(diff)<1e-8)
  checks{end+1}=table(gid,j,rec.Nodes,rec.Elements,check.MaxForceClosure_N,check.MaxMomentClosure_Nm,check.MaxActualRelativeEnergyClosure,check.StaticRelativeResidual,max(diff),string(hashes(j)),...
    'VariableNames',{'Geometry','Stage','Nodes','Elements','force_N','moment_Nm','relative_energy','static_residual','peak_relative_gap','source_hash'});
  pts{j}=T;peaks{j}=B;
 end
 base=P(P.Geometry==b & P.Case~="FAT_MY_045",:);
 assert(height(base)==4)
 for h=1:4
  loc=base(h,:);theta=loc.theta_rad; kk=zeros(2,2);thickness=zeros(1,2);
  for j=1:2
   T=pts{j};
   mask=T.Element==loc.Element & T.End==loc.End & T.Node==loc.Node & T.Group==loc.Group;
   cases=["FAT_MY_000","FAT_MZ"];
   for v=1:2
    row=mask & T.Case==cases(v);assert(nnz(row)==1)
    assert(all(abs([T.x_m(row)-loc.x_m,T.y_m(row)-loc.y_m,T.z_m(row)-loc.z_m])<1e-9))
    kk(j,v)=T.a_Pa_per_Nm(row)+T.b_Pa_per_Nm(row)*cos(theta)+T.c_Pa_per_Nm(row)*sin(theta);
    thickness(j)=T.t_m(row);
   end
  end
  main=1+(loc.Case=="FAT_MZ");
  assert(abs(kk(1,main)/loc.signed_at_peak_Pa_per_Nm-1)<1e-8)
  points{end+1}=table(gid,mf.Topology(i),loc.Channel,loc.Group,loc.Element,loc.End,loc.Node,loc.x_m,loc.y_m,loc.z_m,theta,thickness(1),thickness(2),kk(1,1),kk(1,2),kk(2,1),kk(2,2),...
   'VariableNames',{'Geometry','Topology','Channel','Group','Element','End','Node','x_m','y_m','z_m','theta_rad','t0','t1','y0','z0','y1','z1'});
 end
 fprintf('%s, reference and variant compared, %.2f s\n',gid,toc)
end
p=vertcat(points{:});p.PairID=(1:height(p))';
writetable(p,fullfile(out,'paired_positions.csv'));
writetable(vertcat(checks{:}),fullfile(out,'paired_models.csv'));
fprintf('PASS %s. %d pairs, %d solves, %d material points.\n',version,numel(ids),6*numel(ids),height(p));
end
