function model=geo_unit_cases(model)
n=model.key_nodes.cut;assert(abs(model.nodes(n,3)-87.5)<1e-9);
ids={'FAT_MY_000','FAT_MY_045','FAT_MZ'};
v=[0 0 0 0 1 0;0 0 0 -1/sqrt(2) 1/sqrt(2) 0;0 0 0 0 0 1];
q=repmat(struct('id','','nodal',zeros(0,7),'gravity_m_s2',[0 0 0],'gravity_groups',{{}},'element_loads_global_N_m',zeros(0,4)),3,1);
for j=1:3,q(j).id=ids{j};q(j).nodal=[n v(j,:)];end
model.cases=q;model.n_modes=0;
end
