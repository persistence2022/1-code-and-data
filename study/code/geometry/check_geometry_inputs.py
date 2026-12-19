from pathlib import Path
import csv, json, hashlib, math
ROOT=Path(__file__).resolve().parents[2]
INP=ROOT/'inputs'/'geometry'
def load(p): return json.loads(p.read_text('utf-8-sig'))
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def sec(d,t):
    assert 0<2*t<d
    a=math.pi/4*(d*d-(d-2*t)**2);i=math.pi/64*(d**4-(d-2*t)**4)
    return a,i,2*i
def close(a,b,rel=1e-12):
    assert abs(a-b)<=rel*max(abs(a),abs(b),1e-300),(a,b)
def main():
    checks=[];manifest={r['Geometry']:r for r in rows(INP/'input_manifest.csv')}
    for c in load(INP/'section_variant_catalog.json'):
        gid=c['ID'];p=INP/gid/'model.json';m=load(p);old=load(INP/'source'/c['SourceID']/'model.json')
        assert sha(p)==manifest[gid]['ModelSHA256']
        for k in ['nodes','fixed_nodes','rigid_links','point_masses','key_nodes']:
            assert m[k]==old[k],(gid,k)
        ledger=rows(INP/gid/'section_dependency_ledger.csv');bare=dynamic=gravity=0.;groups={};changed=0
        for j,(e,e0,r) in enumerate(zip(m['elements'],old['elements'],ledger)):
            expected=c['Brace_t_m'] if e['group']=='lattice_brace' else c['Cross_t_m'] if e['group']=='lattice_crossbar' else e0['thickness_m']
            assert e['thickness_m']==expected
            assert {k:v for k,v in e.items() if k!='thickness_m'}=={k:v for k,v in e0.items() if k!='thickness_m'}
            a,i,jj=sec(e['outer_diameter_m'],e['thickness_m']);a0,i0,_=sec(e0['outer_diameter_m'],e0['thickness_m'])
            length=math.dist(m['nodes'][e['n1']-1],m['nodes'][e['n2']-1]);mass=e['density_kg_m3']*a*length
            values={'Length_m':length,'A_m2':a,'I_m4':i,'J_m4':jj,'Source_A_m2':a0,'Source_I_m4':i0,'BareMass_kg':mass,'DynamicMass_kg':mass*e['mass_factor'],'GravityMass_kg':mass*e['gravity_mass_factor']}
            for k,v in values.items(): close(v,float(r[k]))
            for end in ['i','j']:
                alpha=e['joint']['alpha_'+end][1]
                actual=float(r['K_'+end+'_ry_Nm_per_rad'])
                if alpha is None: assert math.isinf(actual)
                else: close(alpha*e['young_pa']*i/e['joint']['reference_length_m'],actual)
            dynamic+=values['DynamicMass_kg'];gravity+=values['GravityMass_kg'];groups[e['group']]=groups.get(e['group'],0)+values['DynamicMass_kg']
            if e['group'].startswith('lattice_'): bare+=mass
            if e['thickness_m']!=e0['thickness_m']: changed+=1
        for member in m['members']:
            for ie in member['element_ids']:
                close(member['thickness_m'],m['elements'][ie-1]['thickness_m'])
        for e in m['point_masses']: groups[e['group']]=groups.get(e['group'],0)+e['mass_kg']
        pm=sum(e['mass_kg'] for e in m['point_masses']);md=m['metadata']
        for name,v in [('lattice_steel_mass_kg',bare),('beam_dynamic_mass_kg',dynamic),('beam_gravity_mass_kg',gravity),('point_mass_kg',pm),('total_dynamic_mass_kg',dynamic+pm),('total_gravity_mass_kg',gravity+pm)]: close(v,md[name])
        for name,v in groups.items(): close(v,md['mass_by_group_kg'][name])
        assert changed>0 and len(m['cases'])==3
        checks.append({'geometry':gid,'elements':len(m['elements']),'changed_elements':changed,'model_sha256':sha(p),'status':'PASS'})
    result={'status':'PASS','new_models':12,'new_responses_computed':False,'checks':checks,'checked_dependencies':['nodes_and_connectivity_unchanged','point_masses_unchanged','element_and_member_wall_thickness','section_A_I_J','element_mass','aggregate_mass','dimensionless_alpha_retained','dimensional_joint_stiffness_recomputed','input_sha256'],
      'scope':'Independent Python evaluation of section geometry and finite-element parameter consistency for all 12 generated inputs.'}
    (ROOT/'checks'/'geometry_input_independent_audit.json').write_text(json.dumps(result,indent=2)+'\n','utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='checks'}))
if __name__=='__main__': main()
