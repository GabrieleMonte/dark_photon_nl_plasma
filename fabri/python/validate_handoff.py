"""Review the complete local handoff before staging/publishing; no simulation or remote write."""
from pathlib import Path
import os,json,hashlib,re,ast,datetime,subprocess
ROOT=Path(__file__).resolve().parents[1];REPO=ROOT.parent
SKIP={'.work','__pycache__','.ipynb_checkpoints'}
def files():
 for base,dirs,names in os.walk(ROOT):
  dirs[:]=[d for d in dirs if d not in SKIP]
  for name in names:yield Path(base)/name
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
 return h.hexdigest()
def main():
 rows=[];broken=[];sensitive=[];syntax=[];npzs=[]
 patterns=[re.compile(rb'-----BEGIN (?:OPENSSH|RSA|EC|DSA) PRIVATE KEY-----'),re.compile(rb'gh[pousr]_[A-Za-z0-9]{30,}'),re.compile(rb'github_pat_[A-Za-z0-9_]{40,}'),re.compile(rb'AKIA[0-9A-Z]{16}'),re.compile(rb'X-Amz-Signature=[a-fA-F0-9]{40,}')]
 for p in files():
  rel=str(p.relative_to(ROOT))
  if p.is_symlink():raise AssertionError('Unexpected symlink: '+rel)
  if p.suffix=='.npz':
   assert rel.startswith('data/'),rel;npzs.append(p)
  elif p.suffix in ('.tar','.gz','.sif','.whl','.so','.pyc'):raise AssertionError('Unexpected heavy/runtime file: '+rel)
  if p.suffix in ('.py','.sh','.md','.json','.txt','.sub','.ad','.csv','.ipynb'):
   b=p.read_bytes()
   if any(q.search(b) for q in patterns):sensitive.append(rel)
   if p.suffix=='.py':
    try:ast.parse(b)
    except SyntaxError as e:syntax.append([rel,str(e)])
   if p.suffix=='.md':
    for target in re.findall(r'\]\(([^)]+)\)',b.decode()):
     if target.startswith(('http:','https:','mailto:','#','codex:')):continue
     name=target.split('#')[0]
     if name and not (p.parent/name).exists():broken.append([rel,target])
  if rel not in ('PACKAGE_MANIFEST.json','data/validation/package_review.json'):
   rows.append({'path':rel,'bytes':p.stat().st_size,'sha256':sha(p)})
 assert len(npzs)==67,len(npzs)
 assert not sensitive,sensitive
 assert not syntax,syntax
 assert not broken,broken
 nb=json.loads((ROOT/'notebooks/00_campaign_overview.ipynb').read_text());cells=[c for c in nb['cells'] if c['cell_type']=='code']
 assert cells and all(c.get('execution_count') is not None for c in cells)
 assert not any(o.get('output_type')=='error' for c in cells for o in c.get('outputs',[]))
 before=ROOT/'.work/outside_before.json';outside=None
 if before.exists():
  old=json.loads(before.read_text());changed=[p for p,h in old.items() if not (REPO/p).is_file() or sha(REPO/p)!=h]
  assert not changed,changed;outside={'original_tracked_files_verified':len(old),'changed':[]}
 result={'passed':True,'observed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'file_count':len(rows),'npz_files':67,'npz_bytes':sum(p.stat().st_size for p in npzs),'broken_local_markdown_links':broken,'credential_pattern_findings':sensitive,'python_syntax_failures':syntax,'executed_notebook_code_cells':len(cells),'outside_fabri_check':outside,'scope':'File selection, credential-pattern scan, syntax, notebook execution state, links and byte hashes. Scientific arithmetic is checked separately by reproduce.py; this is not a security proof or physical-convergence certificate.'}
 (ROOT/'data/validation/package_review.json').write_text(json.dumps(result,indent=2)+'\n')
 (ROOT/'PACKAGE_MANIFEST.json').write_text(json.dumps({'files':rows,'note':'SHA-256 of delivered artifacts, excluding this manifest and the package-review record to avoid self-reference. Temporary tools/environments are ignored.'},indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
