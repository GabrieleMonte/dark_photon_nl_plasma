"""Upload this reviewed fabri-only commit and its LFS objects to a review branch.
No merge, force-push, upstream-file edit, credential change, or simulation launch.
Run from an authenticated terminal after the local handoff has been committed.
"""
from pathlib import Path
import subprocess,shutil,re,json,os
ROOT=Path(__file__).resolve().parents[1];REPO=ROOT.parent
BASE='99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb'
BRANCH='fabri/results-2027-01-02'
def git(*args):return subprocess.check_output(['git',*args],cwd=REPO,text=True).strip()
def main():
 if git('status','--porcelain'):raise SystemExit('Working tree has changes. Review and commit them before publishing.')
 if git('branch','--show-current')!=BRANCH:raise SystemExit('Switch to the reviewed branch '+BRANCH+' before publishing.')
 changes=git('diff','--name-only',BASE,'HEAD').splitlines()
 if not changes or not all(p.startswith('fabri/') for p in changes):raise SystemExit('Refusing publication: the commit range is not confined to fabri/.')
 if git('remote','get-url','origin')!='git@github.com:GabrieleMonte/dark_photon_nl_plasma.git':raise SystemExit('Unexpected origin; inspect before publishing.')
 installed=shutil.which('git-lfs');local=ROOT/'.work/git-lfs'
 if installed:binary=installed
 elif local.is_file():binary=str(local)
 else:raise SystemExit('Install Git LFS, then rerun. See PUBLISHING.md.')
 paths=git('ls-files','fabri/data').splitlines();oids=[]
 for p in paths:
  if not p.endswith('.npz'):continue
  pointer=git('show','HEAD:'+p)
  match=re.fullmatch(r'version https://git-lfs.github.com/spec/v1\noid sha256:([0-9a-f]{64})\nsize (\d+)',pointer)
  if not match:raise SystemExit('Expected an LFS pointer in Git: '+p)
  oids.append(match.group(1))
 if len(oids)!=67:raise SystemExit(f'Expected 67 reviewed LFS products, found {len(oids)}; review the changed scope.')
 env=os.environ.copy();env['PATH']=str(Path(binary).parent)+os.pathsep+env.get('PATH','')
 print('Uploading the 67 reviewed LFS objects, then the fabri-only review branch.',flush=True)
 subprocess.run([binary,'push','--object-id','origin',*sorted(set(oids))],cwd=REPO,check=True,env=env)
 subprocess.run(['git','push','origin','HEAD:refs/heads/'+BRANCH],cwd=REPO,check=True,env=env)
 remote=git('ls-remote','origin','refs/heads/'+BRANCH).split()[0]
 if remote!=git('rev-parse','HEAD'):raise SystemExit('Remote verification failed; inspect before retrying.')
 print('Published and verified:',remote)
 print('https://github.com/GabrieleMonte/dark_photon_nl_plasma/tree/'+BRANCH+'/fabri')
if __name__=='__main__':main()
