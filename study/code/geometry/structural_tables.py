from pathlib import Path
import json,csv
ROOT=Path(__file__).resolve().parents[2]
DATA=ROOT/'figure_data'/'data'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rr):
    with (DATA/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
def main():
    DATA.mkdir(parents=True,exist_ok=True)
    out=ROOT/'results'/'geometry'
    screen=rows(ROOT/'inputs'/'core'/'prior_screen_queries.csv')
    keep=list(screen[0])[:list(screen[0]).index('ModelID')]
    ref=[{k:x[k] for k in keep}for x in screen if float(x['GammaM'])==1 and x['Role']=='primary']
    old={(r['Geometry'],r['Group'],r['Case']):r for r in ref}
    assert len(ref)==len(old)==72
    write('F05_source_group_peak_transfer.csv',ref)
    query=rows(out/'new_queries.csv')
    for r in query:
        src='BASE_'+r['Geometry'];p=old[src,r['Group'],r['Case']]
        r['SourceGeometry']=src;r['SourceEffectiveA']=float(p['k_peak_Pa_per_Nm'])*1e-6*float(r['GammaM']);r['ResponseChangePct']=100*(float(r['EffectiveA'])/r['SourceEffectiveA']-1)
    write('F05_queries.csv',query)
    controls=[]
    for r in rows(out/'all_group_peak_transfer.csv'):
        if r['Group']=='lattice_leg':continue
        p=old['BASE_'+r['Geometry'],r['Group'],r['Case']]
        controls.append({'Geometry':r['Geometry'],'Topology':r['Topology'],'Group':r['Group'],'Case':r['Case'],'Source_z_m':p['z_m'],'New_z_m':r['z_m'],'SourceNode':p['Node'],'NewNode':r['Node'],'SourceElement':p['Element'],'NewElement':r['Element'],'SourceTheta_rad':p['theta_rad'],'NewTheta_rad':r['theta_rad']})
    write('F05_controls.csv',controls)
    models=[]
    for gid in ['N_G03','X3_G03']:
        model=json.loads((ROOT/'inputs'/'geometry'/gid/'model.json').read_text('utf-8'))
        for member in model['members']:
            if not member['group'].startswith('lattice_'):continue
            a=model['nodes'][member['n1']-1];b=model['nodes'][member['n2']-1]
            models.append(dict(Geometry=gid,Topology=model['metadata']['topology'],Parent=member['parent_id'],Group=member['group'],x1_m=a[0],y1_m=a[1],z1_m=a[2],x2_m=b[0],y2_m=b[1],z2_m=b[2],D_m=member['bottom_diameter_m'],t_m=member['thickness_m']))
    write('F05_models.csv',models)
    design=[]
    brace={1000*float(c['t_m'])for c in ref if c['Group']=='lattice_brace'}
    cross={1000*float(c['t_m'])for c in ref if c['Group']=='lattice_crossbar'}
    assert len(brace)==len(cross)==1
    for c in json.loads((ROOT/'inputs'/'geometry'/'section_variant_catalog.json').read_text('utf-8')):
        if c['Topology']=='N':design.append(dict(Variant=int(c['ID'][-2:]),Brace_t_mm=c['Brace_t_m']*1000,Cross_t_mm=c['Cross_t_m']*1000,SourceBrace_t_mm=next(iter(brace)),SourceCross_t_mm=next(iter(cross))))
    write('F05_section_design.csv',design)
    independent=json.loads((ROOT/'checks'/'geometry_independent_python_audit.json').read_text('utf-8'))
    verification=[]
    for c in independent['checks']:
        audit=json.loads((out/c['geometry']/'audit.json').read_text('utf-8'))
        verification.append(dict(Geometry=c['geometry'],ForceClosure_over_1N=c['independent_force_closure_N'],MomentClosure_over_1Nm=c['independent_moment_closure_Nm'],EnergyRelativeClosure=audit['Balance']['MaxActualRelativeEnergyClosure'],StressCoefficientScaledError=c['scaled_coefficient_error_max'],
              Nodes=audit['Solver']['nodes'],Elements=audit['Solver']['elements'],
              FreeDOFs=audit['Solver']['dofs_after_constraints'],StaticRelativeResidual=audit['Balance']['StaticRelativeResidual']))
    write('F05_verification.csv',verification)
    assert (len(query),len(controls),len(models),len(design),len(verification))==(144,72,352,6,12)
    assert sum(abs(float(q['Source_z_m'])-float(q['New_z_m']))>1e-6 for q in controls)==2
    print('Structural response and reference sections:',len(query),'paired queries')
if __name__=='__main__':main()
