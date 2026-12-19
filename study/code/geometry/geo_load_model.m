function [model,audit]=geo_load_model(path)
model=jsondecode(fileread(path));n=0;
for i=1:numel(model.elements)
 for name=["alpha_i","alpha_j"]
  v=model.elements(i).joint.(name);n=n+sum(isnan(v));v(isnan(v))=Inf;
  assert(numel(v)==3&&all(v>=0));model.elements(i).joint.(name)=reshape(v,1,3);
 end
end
assert(all(isfinite(model.nodes),'all'));
audit=struct('SourceSHA256',geo_sha256(path),'RigidAlphaNullsRestoredToInf',n,'Nodes',size(model.nodes,1),'Elements',numel(model.elements));
end
