"""Pin the updated checkout, materialize exact LFS objects, and preserve review evidence."""
from pathlib import Path
import concurrent.futures
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import tarfile
import time
import urllib.request

root = Path(__file__).resolve().parents[1]
project = root.parents[3]
repo = project/'GitHub/dark_photon_nl_plasma'
old = project/'Full_Pipeline/Dec_27/Review_of_Existing/01_Gab_Repository'
snapshot = root/'snapshot'
evidence = root/'evidence'
evidence.mkdir(parents=True, exist_ok=True)
head = subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()
assert head == '791afea404646b6ce4be9aabfbc6479b198e0389', head
status = subprocess.check_output(['git','-C',str(repo),'status','--porcelain'],text=True)
assert not status, status
if not snapshot.exists():
    archive = subprocess.check_output(['git','-C',str(repo),'archive',head])
    snapshot.mkdir()
    with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
        for member in tar.getmembers():
            assert not Path(member.name).is_absolute() and '..' not in Path(member.name).parts
        tar.extractall(snapshot)

files = subprocess.check_output(['git','-C',str(repo),'ls-files','-z']).decode().split('\0')
groups = {}
for name in filter(None,files):
    p = repo/name
    if not p.is_file(): continue
    with p.open('rb') as f: data = f.read(180)
    if data.startswith(b'version https://git-lfs.github.com/spec/v1'):
        sha = re.search(rb'oid sha256:([0-9a-f]+)',data).group(1).decode()
        size = int(re.search(rb'size (\d+)',data).group(1))
        groups.setdefault(sha,dict(sha256=sha,bytes=size,paths=[]))['paths'].append(name)

previous = json.loads((old/'evidence/snapshot_verification.json').read_text())
cache = {row['sha256']:old/'snapshot'/row['path'] for row in previous['files'] if row['kind']=='lfs'}
print('HEAD',head,'LFS paths',sum(len(g['paths']) for g in groups.values()),
      'unique objects',len(groups),'new objects',sum(sha not in cache for sha in groups),flush=True)

def valid(path, group):
    return path.is_file() and path.stat().st_size == group['bytes'] and hashlib.sha256(path.read_bytes()).hexdigest() == group['sha256']

def fetch(group):
    destination = snapshot/group['paths'][0]
    if valid(destination, group): source='already materialized'
    elif group['sha256'] in cache and valid(cache[group['sha256']],group):
        shutil.copyfile(cache[group['sha256']],destination)
        source='December 27 verified snapshot'
    else:
        url='https://media.githubusercontent.com/media/GabrieleMonte/dark_photon_nl_plasma/'+head+'/'+group['paths'][0]
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url,timeout=45) as response: data=response.read()
                assert len(data)==group['bytes'] and hashlib.sha256(data).hexdigest()==group['sha256'],group['paths'][0]
                destination.write_bytes(data)
                source=url
                break
            except Exception:
                if attempt==2:raise
                time.sleep(1+attempt)
    for name in group['paths'][1:]:
        target=snapshot/name
        if not valid(target,group): shutil.copyfile(destination,target)
    return {**group,'source':source,'verified':True}

results=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    for result in pool.map(fetch,groups.values()):
        results.append(result)
        (evidence/'lfs_retrieval.json').write_text(json.dumps(dict(commit=head,objects=results),indent=2))
        if len(results)%20==0:print('Verified',len(results),'objects',flush=True)

for name,args in [('chronology.txt',['log','--reverse','--stat','--format=fuller','f89d78a..HEAD']),
                  ('changed_files.txt',['diff','--name-status','f89d78a..HEAD']),
                  ('science_code.patch',['diff','f89d78a..HEAD','--','python','entity_scripts','sec_analytic_notes.tex','notes.tex'])]:
    (evidence/name).write_bytes(subprocess.check_output(['git','-C',str(repo),*args]))

for path in sorted((snapshot/'notebooks').glob('*.ipynb')):
    notebook=json.loads(path.read_text()); parts=[]
    for i,cell in enumerate(notebook['cells']):
        parts.append('\nCELL '+str(i)+' '+cell['cell_type']+'\n'+''.join(cell['source']))
        for output in cell.get('outputs',[]):
            for item in [output.get('text'),output.get('data',{}).get('text/plain'),output.get('data',{}).get('text/markdown')]:
                if item: parts.append(''.join(item) if isinstance(item,list) else str(item))
    (evidence/(path.stem+'_audit.txt')).write_text('\n'.join(parts))

(evidence/'snapshot.json').write_text(json.dumps(dict(commit=head,base_commit='f89d78a85d48152d4488f3f04962fe50ede28179',
    original_clean=True,lfs_paths=sum(len(x['paths']) for x in results),lfs_unique_objects=len(results),
    total_path_bytes=sum(x['bytes']*len(x['paths']) for x in results),unique_bytes=sum(x['bytes'] for x in results)),indent=2))
print('Snapshot ready; original checkout unchanged.',flush=True)
