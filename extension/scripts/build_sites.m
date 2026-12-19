function build_sites(dataRoot, outDir)
% BUILD_SITES: registered points and revised-design static response candidates.
% Supply a fresh output directory, or use the default extension/rebuilt.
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
S=readtable(fullfile(dataRoot,'projection','results','six_positions.csv'),'TextType','string','VariableNamingRule','preserve');
S=S(S.stage==2,:);
scale=[.01 .01 .01 1 1 1];
loads=[diag(scale);0 0 0 -1/sqrt(2) 1/sqrt(2) 0];
names=["Fx","Fy","Fz","Mx","My","Mz","Bend45"];
R=cell(0,1); maxgap=0; summary=cell(0,1);
for gid=unique(P.Geometry,'stable')'
    m=geo_unit_cases(geo_load_model(fullfile(inp,gid,'model.json')));
    m.cases=repmat(m.cases(1),7,1);
    for j=1:7
        m.cases(j).id=char(names(j));
        m.cases(j).nodal=[m.key_nodes.cut loads(j,:)];
    end
    sol=solve_structure(m,"",0);
    assert(sol.Audit.max_static_relative_residual<1e-6)
    T=geo_extract(m,sol,gid);
    % geo_extract sorts by case, element and end. This order resolves ties.
    A=P(P.Geometry==gid,:);
    assert(height(A)==4)
    e=A.Element; en=A.End; theta=A.theta_rad; tag="original"+string(A.PairID);
    for gp=["lattice_brace","lattice_crossbar"]
        for nm=names
            G=T(T.Case==nm & T.Group==gp,:);
            i=find(G.k_peak_Pa_per_Nm>=max(G.k_peak_Pa_per_Nm)*(1-1e-9),1);
            e(end+1)=G.Element(i); en(end+1)=G.End(i);
            theta(end+1)=G.theta_rad(i); tag(end+1)=gp+"_"+nm;
        end
    end
    localgap=0; mixedgap=0;
    for l=1:18
        Z=T(T.Element==e(l) & T.End==en(l),:);
        [ok,ids]=ismember(names,Z.Case); assert(all(ok))
        Z=Z(ids,:);
        a=theta(l);
        u=Z.a_Pa_per_Nm+Z.b_Pa_per_Nm*cos(a)+Z.c_Pa_per_Nm*sin(a);
        b=u(1:6)'./scale;
        if l<=4
            check=S{S.PairID==A.PairID(l),3:8};
            localgap=max(localgap,max(abs(check-b))/max(abs(check)));
        end
        mixedgap=max(mixedgap,abs((b(5)-b(4))/sqrt(2)-u(7))/max(abs(b(4:5))));
        R{end+1,1}=table(gid,l,tag(l),e(l),en(l),a,b(1),b(2),b(3),b(4),b(5),b(6),...
           'VariableNames',{'Geometry','ID','rule','element','endID','theta','Fx','Fy','Fz','Mx','My','Mz'});
    end
    maxgap=max(maxgap,localgap);
    assert(mixedgap<1e-6)
    summary{end+1,1}=table(gid,sol.Audit.max_static_relative_residual,localgap,mixedgap,...
        'VariableNames',{'Geometry','static_residual','original_gap','bend45_gap'});
    if gid=="X3_G04"
        Y=T(T.Group=="lattice_brace" | T.Group=="lattice_crossbar",:);
        Z=Y(Y.Case=="Fx",:);
        L=Z(:,{'Geometry','Group','Element','End','Node','x_m','y_m','z_m'});
        assert(height(L)==1728)
        for j=1:6
            U=Y(Y.Case==names(j),:);
            assert(isequal(U.Element,L.Element)&&isequal(U.End,L.End))
            L.("a_"+names(j))=U.a_Pa_per_Nm/scale(j);
            L.("b_"+names(j))=U.b_Pa_per_Nm/scale(j);
            L.("c_"+names(j))=U.c_Pa_per_Nm/scale(j);
        end
        writetable(L,fullfile(outDir,'x3_end_coefficients.csv'));
    end
    fprintf('%s complete\n',gid);
end
assert(maxgap<1e-7)
fprintf('Max scaled gap at original sites: %.12g\n',maxgap)
writetable(vertcat(R{:}),fullfile(outDir,'sites.csv'));
writetable(vertcat(summary{:}),fullfile(outDir,'structural_checks.csv'));
end

function restore(p,n)
path(p);
maxNumCompThreads(n);
end

