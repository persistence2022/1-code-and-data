from pathlib import Path
import hashlib,json
R=Path(__file__).resolve().parents[1]
paths=[p for folder in ('inputs/core','inputs/geometry','inputs/archive','code')
       for p in (R/folder).rglob('*') if p.is_file() and '__pycache__' not in p.parts]
paths += [R/p for p in ['config/config.json','config/evaluation_protocol.txt','results/core/prepared.mat']]
obj={'files':[{'path':p.relative_to(R).as_posix(),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(set(paths))]}
p=R/'config/numerical_dependencies.json'
assert not p.exists(),'Use a new execution directory'
p.write_text(json.dumps(obj,indent=2),encoding='utf-8')
print('DEPENDENCIES',len(paths))
