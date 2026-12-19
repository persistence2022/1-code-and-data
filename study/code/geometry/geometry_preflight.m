function geometry_preflight(stageRoot)
root=geometry_setup(stageRoot);folder=fullfile(root,'results','geometry','verification');if ~isfolder(folder),mkdir(folder);end
E=206e9;nu=.3;D=.2;t=.01;L=8;I=pi*(D^4-(D-2*t)^4)/64;G=E/(2*(1+nu));
el=struct('n1',1,'n2',2,'outer_diameter_m',D,'thickness_m',t,'young_pa',E,'shear_pa',G,'density_kg_m3',7850,'mass_factor',1,'gravity_mass_factor',1,'local_y',[0 1 0],'release_i_ry',false,'release_j_ry',false,'parent_id',1,'group','lattice_brace','panel',1);
m=struct('nodes',[0 0 0;0 0 L],'elements',el,'fixed_nodes',1,'rigid_links',struct('master',{},'slave',{}),'point_masses',struct('node',{},'mass_kg',{},'inertia_kg_m2',{},'group',{}));
for j=1:3
 v=zeros(1,6);v(3+j)=1;m.cases(j)=struct('id',sprintf('ANALYTIC_M%d',j),'nodal',[2 v],'gravity_m_s2',[0 0 0],'gravity_groups',{{}},'element_loads_global_N_m',zeros(0,4));
end
r=solve_structure(m,"",0);truth=[0,-L^2/(2*E*I),0,L/(E*I),0,0;L^2/(2*E*I),0,0,0,L/(E*I),0;0,0,0,0,0,L/(G*2*I)]';
err=norm(r.U(7:12,:)-truth,'fro')/norm(truth,'fro');assert(err<1e-10);
balance=geo_verify_unit_balance(m,r);assert(balance.Passed);
EA=r.EndActions;area=pi*(D^2-(D-2*t)^2)/4;angle=.371;independent=zeros(height(EA),1);formula=independent;
for j=1:height(EA)
 sg=2*EA.End(j)-3;independent(j)=sg*EA.Fx_N(j)/area-sg*EA.Mz_Nm(j)*(D/2*cos(angle))/I+sg*EA.My_Nm(j)*(D/2*sin(angle))/I;
 aa=sg*EA.Fx_N(j)/area;bb=-sg*EA.Mz_Nm(j)*D/2/I;cc=sg*EA.My_Nm(j)*D/2/I;formula(j)=aa+bb*cos(angle)+cc*sin(angle);
end
stressErr=max(abs(independent-formula));assert(stressErr<1e-12*max(1,max(abs(independent))));
spring=m;spring.elements.joint=struct('alpha_i',[Inf .3 Inf],'alpha_j',[Inf Inf Inf],'reference_length_m',L);
sr=solve_structure(spring,"",0);ks=.3*E*I/L;st=truth;st(1,2)=st(1,2)+L/ks;st(5,2)=st(5,2)+1/ks;
springErr=norm(sr.U(7:12,:)-st,'fro')/norm(st,'fro');assert(springErr<1e-10);
analytic=struct('Status','PASS','DisplacementRelativeError',err,'SignedStressMaxAbsoluteError_Pa',stressErr,'FiniteSpringRelativeError',springErr,'Balance',balance);
geo_json(fullfile(folder,'analytic_cantilever.json'),analytic);writetable(r.EndActions,fullfile(folder,'analytic_end_actions.csv'));
p=fullfile(root,'inputs','geometry','source','CALIBRATION','model.json');[m,adapt]=geo_load_model(p);m=geo_unit_cases(m);r=solve_structure(m,"",0);
old=readtable(fullfile(root,'inputs','geometry','source','CALIBRATION','element_end_actions.csv'),'TextType','string');old=old(startsWith(old.Case,'FAT_'),:);
new=sortrows(r.EndActions,{'Case','Element','End'});old=sortrows(old,{'Case','Element','End'});assert(isequal(old.Case,new.Case)&&isequal(old.Element,new.Element)&&isequal(old.End,new.End));
fields={'Fx_N','Fy_N','Fz_N','Mx_Nm','My_Nm','Mz_Nm'};relative=zeros(6,1);maxAbsolute=relative;
for j=1:6,a=old.(fields{j});b=new.(fields{j});relative(j)=norm(a-b)/max(norm(a),realmin);maxAbsolute(j)=max(abs(a-b));end
assert(all(relative<1e-7));[T,S]=geo_extract(m,r,'CALIBRATION');phys=geo_verify_unit_balance(m,r);assert(phys.Passed);
writetable(T,fullfile(folder,'calibration_signed_material_point_influence.csv'));writetable(S,fullfile(folder,'calibration_group_peak_transfer.csv'));
writetable(table(string(fields(:)),relative,maxAbsolute,'VariableNames',{'Component','RelativeL2Error','MaxAbsoluteDifference'}),fullfile(folder,'calibration_replay_comparison.csv'));
geo_json(fullfile(folder,'calibration_replay_audit.json'),struct('Status','PASS','Cases',3,'RowsCompared',height(new),'Adapter',adapt,'RelativeErrors',relative,'Balance',phys,'Solver',r.Audit,'Scope','Previously observed development replay only'));
geo_json(fullfile(root,'checks','geometry_preflight.json'),struct('Status','PASS','Analytic',analytic,'CalibrationReplayPassed',true,'VariantResponsesCalculated',false,'VerificationRightHandSides',9,'MATLAB',version,'Computer',computer));
fprintf('ANALYSIS_GEOMETRY_PREFLIGHT_PASS analytic %.3g spring %.3g calibration max %.3g\n',err,springErr,max(relative));
end
