function grid_models(dataRoot, outDir)
ext = fileparts(fileparts(mfilename('fullpath')));
if nargin<1, dataRoot=fileparts(ext); end
if nargin<2, outDir=fullfile(ext,'rebuilt'); end
if ~isfolder(outDir), mkdir(outDir); end
stage=fullfile(dataRoot,'study');
oldpath=path; nt=maxNumCompThreads;
cleaner=onCleanup(@() restore(oldpath,nt));
addpath(fullfile(stage,'code','geometry'));
geometry_setup(stage);
names=["Fx","Fy","Fz","Mx","My","Mz"];
scale=[.01 .01 .01 1 1 1];
loads=diag(scale);
parts=cell(3,1);
geometries=["N_G04","X3_G03","N_G03"];
for idx=1:3
    gid=geometries(idx);
    filename=fullfile(stage,'inputs','geometry',gid,'model.json');
    m=geo_unit_cases(geo_load_model(filename));
    m.cases=repmat(m.cases(1),6,1);
    for j=1:6
        m.cases(j).id=char(names(j));
        m.cases(j).nodal=[m.key_nodes.cut loads(j,:)];
    end
    sol=solve_structure(m,"",0);
    assert(sol.Audit.max_static_relative_residual<1e-6)
    T=geo_extract(m,sol,gid);
    T=T(T.Group=="lattice_brace" | T.Group=="lattice_crossbar",:);
    L=T(T.Case=="Fx",{'Geometry','Group','Element','End','Node','x_m','y_m','z_m'});
    for j=1:6
        U=T(T.Case==names(j),:);
        assert(isequal(U.Element,L.Element) && isequal(U.End,L.End))
        L.("a_"+names(j))=U.a_Pa_per_Nm/scale(j);
        L.("b_"+names(j))=U.b_Pa_per_Nm/scale(j);
        L.("c_"+names(j))=U.c_Pa_per_Nm/scale(j);
    end
    parts{idx}=L;
    fprintf('%s: %d member ends\n',gid,height(L));
end
writetable(vertcat(parts{:}),fullfile(outDir,'grid_models.csv'));
end

function restore(p,n)
path(p);
maxNumCompThreads(n);
end
