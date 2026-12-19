function verify_dependencies_manifest(root)
P=jsondecode(fileread(fullfile(root,'config','numerical_dependencies.json')));
for i=1:numel(P.files)
 p=fullfile(root,strrep(P.files(i).path,'/',filesep));
 assert(isfile(p)&&strcmp(fatigue.sha(p),P.files(i).sha256),'Reproduction:ChangedDependency','Changed numerical dependency: %s',p);
end
end
