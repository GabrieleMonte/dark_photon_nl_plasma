"""Export the staged fabri tree and verify/hydrate its LFS files inside ignored .work.
Run after staging: python fabri/python/prepare_clean_export.py
Git versions may archive LFS pointers or automatically materialize them; both are verified.
"""
from pathlib import Path
import subprocess,tarfile,io,json,hashlib,re
ROOT=Path(__file__).resolve().parents[1];REPO=ROOT.parent;OUT=ROOT/'.work/clean_export'
def run(*a):return subprocess.check_output(['git',*a],cwd=REPO)
def digest(p,algorithm='sha256',git_blob=False):
 h=hashlib.new(algorithm)
 if git_blob:h.update(b'blob '+str(p.stat().st_size).encode()+b'\0')
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
 return h.hexdigest()
def verify_export(tree):
 gd=Path(run('rev-parse','--git-common-dir').decode().strip());gd=gd if gd.is_absolute() else REPO/gd
 hydrated=[];count=0
 for line in run('ls-tree','-r',tree,'fabri').decode().splitlines():
  meta,name=line.split('\t',1);mode,kind,blob=meta.split();p=OUT/name
  assert kind=='blob' and mode in ('100644','100755') and p.is_file(),name
  count+=1
  if p.suffix!='.npz':assert digest(p,'sha1',True)==blob,name;continue
  pointer=run('show',tree+':'+name).decode();m=re.fullmatch(r'version https://git-lfs.github.com/spec/v1\noid sha256:([0-9a-f]{64})\nsize (\d+)\n',pointer);assert m,name
  oid,n=m.groups()
  with p.open('rb') as f:prefix=f.read(40)
  if prefix.startswith(b'version https://git-lfs.github.com'):
   source=gd/'lfs/objects'/oid[:2]/oid[2:4]/oid;assert source.stat().st_size==int(n)
   with source.open('rb') as inf,p.open('wb') as out:
    for b in iter(lambda:inf.read(4*1024**2),b''):out.write(b)
  assert p.stat().st_size==int(n) and digest(p)==oid,name
  hydrated.append({'file':name,'sha256':oid,'bytes':int(n)})
 assert len(hydrated)==67
 report={'staged_tree':tree,'exported_files':count,'hydrated_lfs_files':len(hydrated),'hydrated_bytes':sum(r['bytes'] for r in hydrated),'all_regular_blobs_verified':True,'data_source':'Git index/tree plus local Git LFS object store, not original project storage.','path':'.work/clean_export/fabri'}
 (ROOT/'data/validation/clean_export.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
 return report

def main():
 tree=run('write-tree').decode().strip();changed=run('diff','--cached','--name-only').decode().splitlines();assert changed and all(x.startswith('fabri/') for x in changed)
 OUT.mkdir(parents=True,exist_ok=False)
 with tarfile.open(fileobj=io.BytesIO(run('archive',tree,'fabri'))) as tf:
  for m in tf:
   p=Path(m.name);assert p.parts[0]=='fabri' and '..' not in p.parts
   if m.isdir():continue
   assert m.isfile(),m.name
   dest=OUT/p;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(tf.extractfile(m).read())
 verify_export(tree)
if __name__=='__main__':main()
