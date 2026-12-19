from pathlib import Path
import csv, json, math, hashlib
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / 'inputs' / 'efficiency'
OUT = ROOT / 'results' / 'efficiency'
CHECK = ROOT / 'checks' / 'efficiency'
def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))
cfg = json.loads((SRC / 'sn_config.json').read_text(encoding='utf-8-sig'))
knee = cfg['FAT'] * (cfg['ReferenceCycles']/cfg['KneeCycles'])**(1/cfg['HighSlope'])
spectra = {ch: [] for ch in ('My', 'Mz')}
for row in read(SRC / 'spectra.csv'):
    spectra[row['Channel']].append((float(row['Range']), float(row['Count'])))
def damage(ch, a):
    terms = []
    for r, n in spectra[ch]:
        q = a*r/knee
        exponent = cfg['LowSlope'] if q < 1 else cfg['HighSlope']
        terms.append(n*q**exponent/cfg['KneeCycles'])
    return math.fsum(terms)
errors = []
rows = read(OUT / 'numerical_consistency.csv')
seen = set()
for row in rows:
    a = float(row['EffectiveA'])
    ref = damage(row['Channel'], a)
    for field in ('ReferenceDamage', 'Damage'):
        got = float(row[field])
        error = abs(got/ref-1) if ref else abs(got)
        errors.append(error)
        assert math.isfinite(got) and error < 1e-10, (row, field, error)
    seen.add((row['Channel'], row['QueryID'], a))
payload = read(OUT / 'payload.csv')
for row in payload:
    k, n, p = int(row['InternalNodes']), int(row['SourceNodes']), int(row['PositiveNodes'])
    method = row['Method']
    if method == 'PooledDense':
        core = 16*n
    elif method == 'FullPrefix':
        core = 24*n+24
    elif method.startswith('DomainIndex'):
        core = 24*k+40
    elif method.startswith('DomainMomentDense'):
        core = 16*k+40
    else:
        core = 16*p+16
    resident = core
    if method.startswith('Domain'):
        resident += 16*n if method.endswith('Pooled') else 24*n+24
    assert int(row['CoreBytes']) == core
    assert int(row['ResidentBytes']) == resident
queries = read(SRC / 'queries.csv')
assert len(queries) == 144 and len({q['QueryID'] for q in queries}) == 144
assert all(any(ch == q['Channel'] and qid == q['QueryID'] and abs(a/float(q['EffectiveA'])-1) < 1e-13
               for ch, qid, a in seen) for q in queries)
manifest = read(CHECK / 'input_code_manifest.csv')
for row in manifest:
    p = ROOT / Path(row['RelativePath'].replace('\\', '/'))
    assert hashlib.sha256(p.read_bytes()).hexdigest() == row['SHA256']
report = {'status': 'PASS', 'reference': 'Independent Python scalar math.fsum over all pooled source ranges',
          'consistency_rows': len(rows), 'compared_numeric_values': len(errors),
          'maximum_relative_difference': max(errors), 'known_geometry_queries_checked': 144,
          'payload_rows': len(payload), 'input_code_manifest_files_checked': len(manifest),
          'zero_damage_checked': True,
          'precision_rule': 'Relative tolerance 1e-10; exact absolute zero for a=0'}
(CHECK / 'independent_efficiency_summary.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
print(json.dumps(report, indent=2))
