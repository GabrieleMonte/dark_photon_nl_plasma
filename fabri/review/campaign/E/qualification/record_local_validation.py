"""Record local qualification and bind it to the exact frozen launch sources."""
from pathlib import Path
import ast,json,hashlib,datetime,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'software'))
from cpu_backend import fake_cupy
sys.modules['cupy']=fake_cupy()
import run_e
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=json.loads((ROOT/'qualification/cpu_checks.json').read_text())
assert len(checks)==34 and all(v is True for v in checks.values())
assert json.loads((ROOT/'qualification/control_checks.json').read_text())['passed']
source=json.loads((ROOT/'planning/source.json').read_text())
for name,digest in source['sha256'].items():assert sha(ROOT/'software/reference'/name)==digest
for path in (ROOT/'operations').glob('*.py'):ast.parse(path.read_text(),filename=str(path))
for path in (ROOT/'software').glob('*.py'):ast.parse(path.read_text(),filename=str(path))
cases=json.loads((ROOT/'planning/cases.json').read_text());assert len(cases)==3
config_checks={}
for c in cases:
    ns,tag,p=run_e.namespace(c,ROOT/'qualification/config_inspection'/c['case_id'])
    config_checks[c['case_id']]=dict(tag=tag,parameters=p,steps=int(round(c['reference_case'][4]/p['dt'])),
        chunks=ns['N_CHUNKS'],snapshots=ns['N_SNAPS'],sorting=ns['SORT_EVERY'])
    assert p['L']==512. and p['ppc']==256 and p['dt']==.1 and ns['DX']==1.
    assert ns['N_CHUNKS']==20 and ns['N_SNAPS']==100 and ns['SORT_EVERY']==0
assert len({r['tag'] for r in config_checks.values()})==3
names=['software/run_e.py','software/restart_io.py','software/qualify_e.py','software/cpu_backend.py','operations/worker.py']
out={'passed':True,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'bounded_cpu_checks':34,
     'cpu_backend':'Serial NumPy port of upstream E0 test, without numba; N=8, ppc=4. CUDA qualification is separate.',
     'config_checks':config_checks,'sha256':{name:sha(ROOT/name) for name in names}}
(ROOT/'qualification/local_validation.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
