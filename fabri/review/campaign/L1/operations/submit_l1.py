"""Prepare immutable per-attempt inputs and submit only explicitly selected L1 cases."""
from pathlib import Path
import argparse,datetime,hashlib,json,subprocess,tarfile,shutil,re
ROOT=Path(__file__).resolve().parents[1]
HOME_JOBS=Path('/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/L1')
IMAGE='/staging/f/fevassallo/Environments/Inflation_PBH_ML/pbh-training-torch2.9.1-cu128-py311-v2.sif'
CAMPAIGN='Gab_L1_20261229'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
 return h.hexdigest()
def staging(p):
 return str(p.resolve()).replace('/mnt/htc-cephfs/fuse/root/staging/','/staging/',1)
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
p=argparse.ArgumentParser();p.add_argument('case');p.add_argument('--attempt',default='attempt001');p.add_argument('--submit',action='store_true');p.add_argument('--defer-release',action='store_true',help='Prepare only, for a DAG with an enforced qualification dependency');a=p.parse_args()
assert not (a.submit and a.defer_release), 'Deferred release is preparation only'
assert re.fullmatch(r'attempt[0-9]{3}',a.attempt)
pilot=a.case=='qualification'
cases=json.loads((ROOT/'planning/cases.json').read_text())
if pilot:
 c={'case_id':'qualification','kind':'staged','qualification':True,'test_end':'quiet',
    'checkpoint_wall_seconds':3600,'max_total_wall_seconds':1800,
    'env':{'SL_AEFF':'3.3','SL_DTHETA':'0.03','SL_XSW':'-0.3','SL_SEED':'0','SL_N':'256','SL_L':'512','SL_DT':'2','SL_WDOT_FAST':'1e-5','SL_T_STALL':'80','SL_T_SMOOTH':'20','SL_T_CHUNK':'20','SL_T_CKPT':'40','SL_T2_MAX':'120'}}
else:
 c=next(x for x in cases if x['case_id']==a.case)
 if not a.defer_release:
  approval=json.loads((ROOT/'qualification/RELEASE.json').read_text())
  assert approval['passed'] and approval['adapter_sha256']==sha(ROOT/'software/run_staged.py')
run=ROOT/('qualification' if pilot else 'runs')/a.case/a.attempt
run.mkdir(parents=True,exist_ok=True)
if (run/'submission.json').exists():raise RuntimeError('Receipt exists; reconcile, do not resubmit')
files={}
for f in (ROOT/'software/reference').rglob('*.py'):files['software/reference/'+str(f.relative_to(ROOT/'software/reference'))]=f
for name in ('run_staged.py','run_fixed.py','qualify_l1.py'):files['software/'+name]=ROOT/'software'/name
files['worker.py']=ROOT/'operations/worker.py'
write(run/'config.json',c); files['config.json']=run/'config.json'
vendor=ROOT.parent/'B/software/vendor_bundle.tar.gz'
hashes={n:sha(f) for n,f in files.items()};hashes[vendor.name]=sha(vendor)
manifest={'campaign':CAMPAIGN,'kind':'qualification' if pilot else 'production',
 'created_utc':now(),'source_commit':'99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb',
 'case':c,'files':hashes,'container':IMAGE,
 'container_sha256':'583123b9a5596bd75692b932b51b87f4a9122f1f8f67a3c2af4bd5546810b5eb',
 'resources':{'gpus':1,'minimum_gpu_memory_GB':4,'cpus':2,'memory_GB':4,'disk_GB':20}}
write(run/'manifest.json',manifest)
with tarfile.open(run/'input.tar','w') as tf:
 for n,f in files.items():tf.add(f,arcname=n)
 tf.add(run/'manifest.json',arcname='manifest.json')
jobdir=HOME_JOBS/a.case/a.attempt;jobdir.mkdir(parents=True,exist_ok=True)
exe=jobdir/'run.sh';shutil.copyfile(ROOT/'operations/run.sh',exe);exe.chmod(0o755)
inputs=['file://'+staging(run/'input.tar'),'file://'+staging(vendor)]
checkpoint_files='restart.npz,pilot_preflight.json,runtime.json' if pilot else 'restart.npz'
deck=f'''universe = vanilla
container_image = file://{IMAGE}
requirements = (TARGET.HasCHTCStaging == true) && (TARGET.CUDAMaxSupportedVersion >= 12080) && regexp("A100|H100|H200", TARGET.GPUs_DeviceName)
initialdir = {jobdir}
executable = {exe}
transfer_input_files = {','.join(inputs)}
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = results.tar
transfer_output_remaps = "results.tar=file://{staging(run)}/results_$(Cluster)_$(Process).tar"
checkpoint_exit_code = 85
transfer_checkpoint_files = {checkpoint_files}
request_gpus = 1
gpus_minimum_memory = 4GB
gpus_minimum_capability = 8.0
request_cpus = 2
request_memory = 4GB
request_disk = 20GB
+WantGPULab = true
+GPUJobLength = "{'short'}"
+is_resumable = true
getenv = false
notification = Never
stream_output = true
stream_error = true
on_exit_hold = (ExitBySignal == true) || ((ExitCode != 0) && (ExitCode != 85))
periodic_hold = (JobStatus == 2) && ((time() - JobCurrentStartDate) > {3600 if pilot else c['max_total_wall_seconds']+3600})
output = {jobdir}/$(Cluster).$(Process).out
error = {jobdir}/$(Cluster).$(Process).err
log = {jobdir}/$(Cluster).$(Process).log
+JobBatchName = "{CAMPAIGN}"
+GabL1Campaign = "{CAMPAIGN}"
+GabL1Case = "{a.case}"
+GabL1Attempt = "{a.attempt}"
queue 1
'''
(run/'submit.sub').write_text(deck);(jobdir/'submit.sub').write_text(deck)
dry=subprocess.run(['condor_submit','-dry-run',str(run/'expanded.ad'),str(jobdir/'submit.sub')],capture_output=True,text=True)
(run/'dry_run.stdout').write_text(dry.stdout);(run/'dry_run.stderr').write_text(dry.stderr)
if dry.returncode:raise RuntimeError(dry.stderr)
if not a.submit:print('PREPARED',run);raise SystemExit(0)
q=subprocess.run(['condor_q','-constraint',f'GabL1Campaign == "{CAMPAIGN}" && GabL1Case == "{a.case}"','-json'],capture_output=True,text=True,check=True)
if json.loads(q.stdout or '[]'):raise RuntimeError('Case already active/held; reconcile first')
receipt={'state':'SUBMITTING','case':a.case,'attempt':a.attempt,'utc':now(),'run_directory':str(run),'job_directory':str(jobdir),'input_sha256':sha(run/'input.tar')}
with (run/'submission.json').open('x') as f:json.dump(receipt,f,indent=2)
r=subprocess.run(['condor_submit','-terse',str(jobdir/'submit.sub')],capture_output=True,text=True)
receipt.update(returncode=r.returncode,stdout=r.stdout,stderr=r.stderr)
match=re.search(r'(?m)^(\d+)\.(\d+)',r.stdout)
receipt['state']='SUBMITTED' if r.returncode==0 and match else 'UNCERTAIN_RECONCILE_BEFORE_RETRY'
if match:receipt['scheduler_id']='.'.join(match.groups())
write(run/'submission.json',receipt);print(json.dumps(receipt,indent=2))
if receipt['state']!='SUBMITTED':raise SystemExit(1)
