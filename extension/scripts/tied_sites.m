function tied_sites(dataRoot, outDir)
% Evaluate every nearly tied end on the revised structure.
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1, dataRoot=fileparts(root); end
if nargin<2, outDir=fullfile(root,'rebuilt'); end
if ~isfolder(outDir), mkdir(outDir); end
stage=fullfile(dataRoot,'study');
inp=fullfile(stage,'inputs','geometry');
oldpath=path; nt=maxNumCompThreads;
cleaner=onCleanup(@() restore(oldpath,nt));
addpath(fullfile(stage,'code','geometry')); geometry_setup(stage);
P=readtable(fullfile(dataRoot,'projection','results','paired_positions.csv'),'TextType','string','VariableNamingRule','preserve');
S=readtable(fullfile(dataRoot,'extension','results','sites.csv'),'TextType','string','VariableNamingRule','preserve');
scale=[.01 .01 .01 1 1 1];
loads=[diag(scale);0 0 0 -1/sqrt(2) 1/sqrt(2) 0];
names=["Fx","Fy","Fz","Mx","My","Mz","Bend45"];
R=cell(0,1);
for gid=unique(P.Geometry,'stable')'
    models=[fullfile(inp,'source',"BASE_"+gid,'model.json'),fullfile(inp,gid,'model.json')];
    T=cell(1,2);
    for j=1:2
        m=geo_unit_cases(geo_load_model(models(j)));
        m.cases=repmat(m.cases(1),7,1);
        for k=1:7
            m.cases(k).id=char(names(k));
            m.cases(k).nodal=[m.key_nodes.cut loads(k,:)];
        end
        sol=solve_structure(m,"",0);
        assert(sol.Audit.max_static_relative_residual<1e-6)
        T{j}=geo_extract(m,sol,gid);
    end
    A=P(P.Geometry==gid,:);
    assert(height(A)==4)
    for k=1:4
        gp=A.Group(k); nm=A.Channel(k);
        s=S(S.Geometry==gid & S.rule==gp+"_"+nm,:);
        assert(height(s)==1)
        for j=1:2
            V=T{j};
            G=V(V.Case==nm & V.Group==gp,:);
            pk=max(G.k_peak_Pa_per_Nm);
            eligible=G.k_peak_Pa_per_Nm>=pk*(1-1e-9);
            assert(issortedrows([G.Element G.End]))
            if j==1
                row=G.Element==A.Element(k) & G.End==A.End(k);
                assert(nnz(row)==1 && eligible(row))
                assert(abs(sin((G.theta_rad(row)-A.theta_rad(k))/2))<1e-6)
            else
                first=find(eligible,1);
                assert(G.Element(first)==s.element && G.End(first)==s.endID)
                assert(abs(sin((G.theta_rad(first)-s.theta)/2))<1e-6)
            end
            for i=find(eligible)' 
                e=G.Element(i); en=G.End(i); theta=G.theta_rad(i); node=G.Node(i);
                V2=T{2};
                Z=V2(V2.Element==e & V2.End==en & V2.Node==node & V2.Group==gp,:);
                [ok,ids]=ismember(names,Z.Case); assert(all(ok))
                Z=Z(ids,:);
                u=Z.a_Pa_per_Nm+Z.b_Pa_per_Nm*cos(theta)+Z.c_Pa_per_Nm*sin(theta);
                b=u(1:6)'./scale;
                assert(abs((b(5)-b(4))/sqrt(2)-u(7))<1e-6*max(abs(b(4:5))))
                R{end+1,1}=table(gid,k,s.rule,j,e,en,theta,b(1),b(2),b(3),b(4),b(5),b(6),...
                  'VariableNames',{'Geometry','ID','rule','selectionStage','element','endID','theta','Fx','Fy','Fz','Mx','My','Mz'});
            end
        end
    end
    fprintf('%s complete\n',gid);
end
writetable(vertcat(R{:}),fullfile(outDir,'tied_sites.csv'));
end

function restore(p,n)
path(p);
maxNumCompThreads(n);
end
