function out=run_projection(package,study,work,python)
% Project synchronized interface loads in an isolated analysis directory.
home=fullfile(work,'projection');
assert(~isfolder(home),'Choose a fresh work folder.');
mkdir(home);code=fullfile(home,'code');copyfile(fullfile(package,'projection','code'),code);
names={'FATIGUE_PACKAGE','FATIGUE_STUDY','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','PYTHONDONTWRITEBYTECODE'};
orig=cellfun(@getenv,names,'UniformOutput',false);oldpath=path;
restore=onCleanup(@()restore_env(names,orig,oldpath));
setenv(names{1},package);setenv(names{2},study);
for i=3:5,setenv(names{i},'1');end
addpath(code,'-begin');
assert(startsWith(which('six_structure'),code));
assert(license('test','Signal_Toolbox'),'Signal Processing Toolbox is required for the reference counts.')
runpy({'prepare','prepare_six','response','paired_effect','inversion','order_test'});
verify_order('all');paired_structure('all');six_structure('all');mid_model('all');hybrid_models('all');
runpy({'six_effect','ranking','decomposition','monotone','cone','trace','joint'});
verify_six('all');verify_ranking('all');residuals('all');verify_monotone('all');factorial_count('all');
runpy({'summary_sample','factorial_test','decision_check','retention_bytes','compare'});
out=jsondecode(fileread(fullfile(home,'evidence','verification.json')));
assert(strcmp(out.status,'PASS'));out.directory=fullfile(home,'evidence');
    function runpy(modules)
        for k=1:numel(modules)
            file=fullfile(code,[modules{k} '.py']);
            fprintf('Running %s\n',modules{k});
            status=system(['"' python '" -B -u -X utf8 "' file '"']);
            assert(status==0,'Failed to complete %s.',modules{k});
        end
    end
end
function restore_env(n,v,p)
path(p);
for i=1:numel(n),setenv(n{i},v{i});end
end
