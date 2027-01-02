"""Upload this reviewed fabri-only commit and its LFS objects to main.
Then remove the temporary handoff branch if its tip is still the reviewed commit.
No upstream-file edit, credential change, or simulation launch.
Run from an authenticated terminal after the local handoff has been committed.
"""
from pathlib import Path
import subprocess,shutil,re,os
ROOT=Path(__file__).resolve().parents[1];REPO=ROOT.parent
BASE='99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb'
BRANCH='main'
TEMP_BRANCH='fabri/results-2027-01-02'
TEMP_COMMIT='553c4c155b50eac32e1d8f009fa342c8f02e7c86'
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
 print('Checking remote main before publishing.',flush=True)
 subprocess.run(['git','fetch','--no-tags','origin','refs/heads/main'],cwd=REPO,check=True,env=env)
 if subprocess.run(['git','merge-base','--is-ancestor','FETCH_HEAD','HEAD'],cwd=REPO).returncode:
  raise SystemExit('Remote main has new work. Integrate and review it before publishing; nothing was pushed.')
 print('Uploading the 67 reviewed LFS objects, then fast-forwarding main.',flush=True)
 subprocess.run([binary,'push','--object-id','origin',*sorted(set(oids))],cwd=REPO,check=True,env=env)
 subprocess.run(['git','push','origin','HEAD:refs/heads/'+BRANCH],cwd=REPO,check=True,env=env)
 remote=git('ls-remote','origin','refs/heads/'+BRANCH).split()[0]
 if remote!=git('rev-parse','HEAD'):raise SystemExit('Remote verification failed; inspect before retrying.')
 print('Published and verified:',remote)
 temporary=git('ls-remote','origin','refs/heads/'+TEMP_BRANCH).split()
 if temporary:
  if temporary[0]!=TEMP_COMMIT:
   print('Temporary remote branch has new work; leaving it intact.')
   return
  subprocess.run(['git','merge-base','--is-ancestor',TEMP_COMMIT,'HEAD'],cwd=REPO,check=True)
  subprocess.run(['git','push','--force-with-lease=refs/heads/'+TEMP_BRANCH+':'+TEMP_COMMIT,'origin',':refs/heads/'+TEMP_BRANCH],cwd=REPO,check=True,env=env)
  if git('ls-remote','origin','refs/heads/'+TEMP_BRANCH):
   raise SystemExit('Main is published, but temporary branch cleanup needs inspection.')
 local_ref='refs/heads/'+TEMP_BRANCH
 local_tip=subprocess.run(['git','rev-parse','--verify',local_ref],cwd=REPO,text=True,capture_output=True)
 if local_tip.returncode==0 and local_tip.stdout.strip()==TEMP_COMMIT:
  subprocess.run(['git','update-ref','-d',local_ref,TEMP_COMMIT],cwd=REPO,check=True)
 print('Temporary dated branch cleanup complete.')
 print('https://github.com/GabrieleMonte/dark_photon_nl_plasma/tree/'+BRANCH+'/fabri')
if __name__=='__main__':main()
