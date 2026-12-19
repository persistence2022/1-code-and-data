from types import SimpleNamespace
from engine import dest,savepdf
import sys,json
for n in sys.argv[1:]:
    if n in ('GA','F01','F03','S09'):
        continue
    record=json.loads((dest/(n+'.json')).read_text('utf-8'))
    assert record['name']==n
    savepdf(SimpleNamespace(**record),dest/(n+'.pdf'))
