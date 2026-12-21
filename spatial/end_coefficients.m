function end_coefficients(dataRoot, outDir)
here = fileparts(mfilename('fullpath'));
if nargin < 1, dataRoot = fileparts(here); end
if nargin < 2, outDir = fullfile(here,'rebuilt'); end
if ~isfolder(outDir), mkdir(outDir); end
stage = fullfile(dataRoot,'study');
oldpath = path; nt = maxNumCompThreads;
cleanup = onCleanup(@() restore(oldpath,nt));
addpath(fullfile(stage,'code','geometry'));
geometry_setup(stage);
source = fullfile(dataRoot,'extension','results');
S = readtable(fullfile(source,'seven_sites.csv'),'TextType','string');
H = readtable(fullfile(source,'sites.csv'),'TextType','string');
cols = {'Geometry','element','endID'};
ends = unique([S(:,cols); H(H.ID<=4,cols)]);
assert(height(ends)==374)
names = ["Fx","Fy","Fz","Mx","My","Mz"];
scale = [.01 .01 .01 1 1 1];
loads = diag(scale);
pieces = cell(0,1);
inp = fullfile(stage,'inputs','geometry');
for gid = unique(ends.Geometry)'
    selected = ends(ends.Geometry==gid,:);
    models = [fullfile(inp,'source',"BASE_"+gid,'model.json'), ...
              fullfile(inp,gid,'model.json')];
    for phase = 1:2
        m = geo_unit_cases(geo_load_model(models(phase)));
        m.cases = repmat(m.cases(1),6,1);
        for j = 1:6
            m.cases(j).id = char(names(j));
            m.cases(j).nodal = [m.key_nodes.cut loads(j,:)];
        end
        sol = solve_structure(m,"",0);
        assert(sol.Audit.max_static_relative_residual<1e-6)
        T = geo_extract(m,sol,gid);
        T = T(T.Group=="lattice_brace" | T.Group=="lattice_crossbar",:);
        F = T(T.Case=="Fx",{'Geometry','Group','Element','End','Node','x_m','y_m','z_m'});
        [found,idx] = ismember([selected.element selected.endID],[F.Element F.End],'rows');
        assert(all(found))
        R = F(idx,:);
        R.phase = repmat(phase,height(R),1);
        for j = 1:6
            U = T(T.Case==names(j),:);
            assert(isequal(U.Element,F.Element) && isequal(U.End,F.End))
            R.("a_"+names(j)) = U.a_Pa_per_Nm(idx)/scale(j);
            R.("b_"+names(j)) = U.b_Pa_per_Nm(idx)/scale(j);
            R.("c_"+names(j)) = U.c_Pa_per_Nm(idx)/scale(j);
        end
        pieces{end+1,1} = R;
    end
end
writetable(vertcat(pieces{:}),fullfile(outDir,'end_coefficients.csv'));
end

function restore(p,n)
path(p);
maxNumCompThreads(n);
end
