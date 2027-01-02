"""Inventory lightweight handoff files and external dependencies; never copy or publish."""
from pathlib import Path
import datetime,hashlib,json
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4194304),b''):h.update(b)
    return h.hexdigest()
kept=[];omitted=[];runtime={}
generated={'handoff/files.json','handoff/external_artifacts.json'}
allowed={'.md','.py','.sh','.json','.sub','.ad','.txt','.log','.png','.pdf'}
for p in sorted(ROOT.rglob('*')):
    if not p.is_file():continue
    rel=p.relative_to(ROOT);name=str(rel)
    if name in generated:continue
    size=p.stat().st_size
    is_state=any(x in rel.parts for x in ('native','resume','__pycache__','logs','vendor','cupy_cache'))
    if not is_state and p.suffix in allowed and size<=5_000_000:
        kept.append({'path':name,'bytes':size,'sha256':sha(p)})
    else:
        item={'path':name,'bytes':size,'retained_at':str(p.resolve()),
              'reason':'Optional compact science history: explicitly review before transfer' if p.name=='result.npz' and p.parent.name=='results' else 'Heavy/generated output or cache; retain outside Git'}
        receipt=p.parent/'submission.json'
        if p.name=='input.tar' and receipt.exists():item['sha256']=json.loads(receipt.read_text())['input_sha256']
        omitted.append(item)
for p in ROOT.glob('runs/*/attempt*/manifest.json'):
    m=json.loads(p.read_text())
    runtime['container']={'path':m['container'],'sha256_recorded':m['container_sha256_recorded']}
    runtime['vendor_bundle']={'path':'Expensive_Runs/B/software/vendor_bundle.tar.gz',
        'sha256':m['files']['vendor_bundle.tar.gz']}
stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
(ROOT/'handoff').mkdir(exist_ok=True)
(ROOT/'handoff/external_artifacts.json').write_text(json.dumps({'observed_utc':stamp,'runtime_dependencies':runtime,'excluded_or_optional':omitted},indent=2)+'\n')
(ROOT/'handoff/files.json').write_text(json.dumps({'observed_utc':stamp,'files':kept,'total_bytes':sum(x['bytes'] for x in kept),
    'also_include':['handoff/files.json','handoff/external_artifacts.json'],
    'scope':'This batch only; parent reviews and earlier comparison data are documented in README.md.'},indent=2)+'\n')
print(f'{len(kept)} lightweight files, {sum(x["bytes"] for x in kept)} bytes; {len(omitted)} excluded/optional files. Nothing copied or published.')
