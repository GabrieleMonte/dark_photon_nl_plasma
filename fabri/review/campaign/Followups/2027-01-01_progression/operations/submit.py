"""Prepare/submit reviewed follow-ups once, with in-job native GPU preflight gates."""
from pathlib import Path
import argparse,datetime,hashlib,json,subprocess,tarfile,shutil,re
ROOT=Path(__file__).resolve().parents[1]
PROJECT=ROOT.parents[2]
HOME_JOBS=Path('/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/Followups/2027-01-01_progression')
IMAGE='/staging/f/fevassallo/Environments/Inflation_PBH_ML/pbh-training-torch2.9.1-cu128-py311-v2.sif'
CAMPAIGN='Gab_Followups_20270101_progression'
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(4194304),b''):h.update(b)
    return h.hexdigest()
def staging(p):return str(p.resolve()).replace('/mnt/htc-cephfs/fuse/root/staging/','/staging/',1)
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
p=argparse.ArgumentParser();p.add_argument('case');p.add_argument('--submit',action='store_true');a=p.parse_args()
c=next(c for c in json.loads((ROOT/'planning/cases.json').read_text()) if c['case_id']==a.case)
local=json.loads((ROOT/'qualification/local_validation.json').read_text());assert local['passed']
for name,digest in local['sha256'].items():assert sha(ROOT/name)==digest,'Changed qualified source: '+name
assert local['cases_sha256']==sha(ROOT/'planning/cases.json')
science=json.loads((ROOT/'planning/SCIENCE_RELEASE.json').read_text());assert science['release_cases'][a.case]
run=ROOT/'runs'/a.case/'attempt001';run.mkdir(parents=True,exist_ok=True)
if (run/'submission.json').exists():raise RuntimeError('Receipt exists: reconcile before retrying')
files={}
for f in (ROOT/'software'/c['adapter']).rglob('*.py'):files['software/'+str(f.relative_to(ROOT/'software'))]=f
files.update({'software/preflight.py':ROOT/'software/preflight.py','worker.py':ROOT/'operations/worker.py'})
write(run/'config.json',c);files['config.json']=run/'config.json'
vendor=PROJECT/'Expensive_Runs/B/software/vendor_bundle.tar.gz'
hot=PROJECT/'Expensive_Runs/inputs/checkpoints/zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed1_v0.ckpt.npz'
hashes={n:sha(f) for n,f in files.items()};hashes[vendor.name]=sha(vendor)
if c['adapter']=='B':assert sha(hot)==c['checkpoint_sha256'];hashes[hot.name]=c['checkpoint_sha256']
manifest={'campaign':CAMPAIGN,'created_utc':now(),'case':c,'files':hashes,
 'source_commit':'9c3a9d74f89d0279cc0a0af579c471273cdcf4fc' if c['adapter']=='B' else '99e5f3ba776f3cd3d728ae6f8c9287ad46c85acb',
 'container':IMAGE,'container_sha256_recorded':'583123b9a5596bd75692b932b51b87f4a9122f1f8f67a3c2af4bd5546810b5eb',
 'science_release_sha256':sha(ROOT/'planning/SCIENCE_RELEASE.json'),'local_validation_sha256':sha(ROOT/'qualification/local_validation.json')}
write(run/'manifest.json',manifest)
with tarfile.open(run/'input.tar','w') as tf:
    for n,f in files.items():tf.add(f,arcname=n)
    tf.add(run/'manifest.json',arcname='manifest.json')
jobdir=HOME_JOBS/a.case/'attempt001';jobdir.mkdir(parents=True,exist_ok=True)
exe=jobdir/'run.sh';shutil.copyfile(ROOT/'operations/run.sh',exe);exe.chmod(0o755)
inputs=['file://'+staging(run/'input.tar'),'file://'+staging(vendor)]
if c['adapter']=='B':inputs.append('file://'+staging(hot))
res=c['resources'];whole=' && !regexp("MIG", TARGET.GPUs_DeviceName)' if res['gpu_memory_GB']>=39 or c.get('whole_gpu',False) else ''
gpu_pattern=c.get('gpu_device_regex','A100|H100|H200')
assert gpu_pattern in ('H100','A100','A100|H100|H200')
deck=f'''universe = vanilla
container_image = file://{IMAGE}
requirements = (TARGET.HasCHTCStaging == true) && (TARGET.CUDAMaxSupportedVersion >= 12080) && regexp("{gpu_pattern}", TARGET.GPUs_DeviceName){whole}
initialdir = {jobdir}
executable = {exe}
transfer_input_files = {','.join(inputs)}
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = results.tar
transfer_output_remaps = "results.tar=file://{staging(run)}/results_$(Cluster)_$(Process).tar"
checkpoint_exit_code = 85
transfer_checkpoint_files = resume,runtime.json
request_gpus = 1
gpus_minimum_memory = {res['gpu_memory_GB']}GB
gpus_minimum_capability = 8.0
request_cpus = 2
request_memory = {res['host_memory_GB']}GB
request_disk = {res['disk_GB']}GB
+WantGPULab = true
+GPUJobLength = "{'short' if c['adapter']=='L1' else 'long'}"
+is_resumable = true
getenv = false
notification = Never
stream_output = true
stream_error = true
on_exit_hold = (ExitBySignal == true) || ((ExitCode != 0) && (ExitCode != 85))
periodic_hold = (JobStatus == 2) && ((time() - JobCurrentStartDate) > {c['max_total_wall_seconds']+7200})
output = {jobdir}/$(Cluster).$(Process).out
error = {jobdir}/$(Cluster).$(Process).err
log = {jobdir}/$(Cluster).$(Process).log
+JobBatchName = "{CAMPAIGN}"
+GabFollowupCampaign = "{CAMPAIGN}"
+GabFollowupCase = "{a.case}"
+GabFollowupFamily = "{c['adapter']}"
queue 1
'''
(run/'submit.sub').write_text(deck);(jobdir/'submit.sub').write_text(deck)
r=subprocess.run(['condor_submit','-dry-run',str(run/'expanded.ad'),str(jobdir/'submit.sub')],capture_output=True,text=True)
(run/'dry_run.stdout').write_text(r.stdout);(run/'dry_run.stderr').write_text(r.stderr);assert r.returncode==0,r.stderr
if not a.submit:print('PREPARED',a.case);raise SystemExit(0)
q=subprocess.run(['condor_q','-constraint',f'GabFollowupCampaign == "{CAMPAIGN}" && GabFollowupCase == "{a.case}"','-json'],capture_output=True,text=True,check=True)
assert not json.loads(q.stdout or '[]'),'Already active; reconcile first'
receipt={'state':'SUBMITTING','case':a.case,'utc':now(),'run_directory':str(run),'job_directory':str(jobdir),'input_sha256':sha(run/'input.tar')}
with (run/'submission.json').open('x') as f:json.dump(receipt,f,indent=2)
r=subprocess.run(['condor_submit','-terse',str(jobdir/'submit.sub')],capture_output=True,text=True)
m=re.search(r'(?m)^(\d+)\.(\d+)',r.stdout)
receipt.update(returncode=r.returncode,stdout=r.stdout,stderr=r.stderr,state='SUBMITTED' if r.returncode==0 and m else 'UNCERTAIN_RECONCILE_BEFORE_RETRY')
if m:receipt['scheduler_id']='.'.join(m.groups())
write(run/'submission.json',receipt);print(json.dumps(receipt,indent=2));assert receipt['state']=='SUBMITTED'
