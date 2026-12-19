import csv,json,math,pathlib,hashlib,datetime
ROOT=pathlib.Path(__file__).resolve().parents[2]
BASE=ROOT/'results/geometry'
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def vecnorm(v):return math.sqrt(sum(x*x for x in v))
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
catalog=json.loads((ROOT/'inputs/geometry/section_variant_catalog.json').read_text(encoding='utf-8-sig'))
assert len(catalog)==12
checks=[];source_hashes={}
for cfg in catalog:
 gid=cfg['ID'];folder=BASE/gid
 model=json.loads((ROOT/'inputs/geometry'/gid/'model.json').read_text(encoding='utf-8-sig'))
 acts=rows(folder/'unit_end_actions.csv');acts={(r['Case'],int(r['Element']),int(r['End'])):r for r in acts}
 coeff=rows(folder/'signed_material_point_influence.csv');summary=rows(folder/'group_peak_transfer.csv')
 maxscaled=0.;n=0
 for r in coeff:
  e=model['elements'][int(r['Element'])-1];q=acts[r['Case'],int(r['Element']),int(r['End'])]
  D=e['outer_diameter_m'];t=e['thickness_m'];A=math.pi*(D**2-(D-2*t)**2)/4;I=math.pi*(D**4-(D-2*t)**4)/64;s=2*int(r['End'])-3
  a=s*float(q['Fx_N'])/A;b=-s*float(q['Mz_Nm'])*D/(2*I);c=s*float(q['My_Nm'])*D/(2*I);k=abs(a)+math.hypot(b,c)
  vals={'a_Pa_per_Nm':a,'b_Pa_per_Nm':b,'c_Pa_per_Nm':c,'k_peak_Pa_per_Nm':k,'tau_Pa_per_Nm':s*float(q['Mx_Nm'])*D/(4*I)}
  scale=max(k,abs(vals['tau_Pa_per_Nm']),1e-20)
  for name,v in vals.items():maxscaled=max(maxscaled,abs(float(r[name])-v)/scale)
  for theta in [-1.73,0.0,.371,2.69]:
   direct=s*float(q['Fx_N'])/A-s*float(q['Mz_Nm'])*(D/2*math.cos(theta))/I+s*float(q['My_Nm'])*(D/2*math.sin(theta))/I
   rebuilt=float(r['a_Pa_per_Nm'])+float(r['b_Pa_per_Nm'])*math.cos(theta)+float(r['c_Pa_per_Nm'])*math.sin(theta)
   maxscaled=max(maxscaled,abs(direct-rebuilt)/scale)
   assert abs(direct)<=k+1e-12*scale
  n+=1
 assert maxscaled<1e-11,(gid,maxscaled)
 assert len(summary)==9
 for r in summary:
  selected=[x for x in coeff if x['Group']==r['Group'] and x['Case']==r['Case']]
  kmax=max(float(x['k_peak_Pa_per_Nm']) for x in selected)
  assert abs(float(r['k_peak_Pa_per_Nm'])-kmax)<=1e-12*kmax
 reactions=rows(folder/'unit_reactions.csv');maxf=0.;maxm=0.
 for case,applied in [('FAT_MY_000',[0,1,0]),('FAT_MY_045',[-1/math.sqrt(2),1/math.sqrt(2),0]),('FAT_MZ',[0,0,1])]:
  F=[0.,0.,0.];M=applied.copy()
  for r in [r for r in reactions if r['Case']==case]:
   f=[float(r[x]) for x in ['RFx_N','RFy_N','RFz_N']];mom=[float(r[x]) for x in ['RMx_Nm','RMy_Nm','RMz_Nm']];pos=model['nodes'][int(r['Node'])-1];arm=cross(pos,f)
   F=[a+b for a,b in zip(F,f)];M=[a+b+c for a,b,c in zip(M,mom,arm)]
  maxf=max(maxf,vecnorm(F));maxm=max(maxm,vecnorm(M))
 assert maxf<1e-6 and maxm<1e-6
 checks.append({'geometry':gid,'coefficients_rows':n,'scaled_coefficient_error_max':maxscaled,'independent_force_closure_N':maxf,'independent_moment_closure_Nm':maxm,'status':'PASS'})
 for name in ['signed_material_point_influence.csv','unit_end_actions.csv','unit_reactions.csv','group_peak_transfer.csv']:
  source_hashes[str((folder/name).relative_to(ROOT))]=digest(folder/name)
ledger=rows(BASE/'formal_36_case_ledger.csv');assert len(ledger)==36
queries=rows(BASE/'new_queries.csv');diagnostics=rows(BASE/'leg_diagnostic_queries.csv')
assert len(queries)==144 and len(diagnostics)==72
summaries={(r['Geometry'],r['Group'],r['Case']):r for r in rows(BASE/'all_group_peak_transfer.csv')}
for q in queries+diagnostics:
 r=summaries[q['Geometry'],q['Group'],q['Case']]
 gamma=float(q['GammaM']);assert gamma in [1.,1.3]
 assert q['Channel']==('Mz' if q['Case']=='FAT_MZ' else 'My')
 k=float(r['k_peak_Pa_per_Nm'])*1e-6
 assert abs(float(q['MPa_per_Nm'])-k)<1e-12*abs(k)
 assert abs(float(q['EffectiveA'])-abs(k)*gamma)<1e-12*abs(k)*gamma
 assert q['Element']==r['Element'] and q['End']==r['End'] and q['Node']==r['Node']
assert all(q['Group'] in ['lattice_brace','lattice_crossbar'] for q in queries)
assert all(q['Group']=='lattice_leg' for q in diagnostics)
out={'status':'PASS','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'geometry_units':12,'formal_cases':36,'primary_queries':len(queries),'leg_diagnostic_queries':len(diagnostics),'checks':checks,'source_hashes':source_hashes,'scope':'Independent Python reconstruction of section stresses, support equilibrium and query coefficients.'}
(ROOT/'checks/geometry_independent_python_audit.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in out.items() if k not in ['source_hashes','checks']},ensure_ascii=False))
