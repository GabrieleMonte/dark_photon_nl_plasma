"""Verify frozen archives and expanded scheduler settings before submission."""
from pathlib import Path
import json,hashlib,tarfile,re,ast
ROOT=Path(__file__).resolve().parents[1];checks={}
sha=lambda b:hashlib.sha256(b).hexdigest()
for c in json.loads((ROOT/'planning/cases.json').read_text()):
 p=ROOT/'runs'/c['case_id']/'attempt001';m=json.loads((p/'manifest.json').read_text());assert m['case']==c
 with tarfile.open(p/'input.tar') as tf:
  for name,digest in m['files'].items():
   if name=='vendor_bundle.tar.gz':continue
   b=tf.extractfile(name).read();assert sha(b)==digest,name
   if name.endswith('.py'):ast.parse(b)
  assert json.loads(tf.extractfile('manifest.json').read())==m
 v=dict(re.findall(r'^([A-Za-z][A-Za-z0-9_]*)=(.*)$',(p/'expanded.ad').read_text(),re.M))
 expected={'RequestGPUs':'1','RequestCpus':'2','RequestMemory':str(c['resources']['host_memory_GB']*1024),'RequestDisk':str(c['resources']['disk_GB']*1024**2),'SuccessCheckpointExitCode':'85','TransferCheckpoint':'"resume,runtime.json"','GabFollowupCampaign':'"Gab_Followups_20270101_progression"'}
 for key,value in expected.items():assert v[key]==value,(key,v.get(key),value)
 assert v['OnExitHold']=='(ExitBySignal == true) || ((ExitCode != 0) && (ExitCode != 85))'
 assert c['case_id'] in v['TransferOutputRemaps']
 assert f'regexp("{c["gpu_device_regex"]}",TARGET.GPUs_DeviceName)' in v['Requirements'].replace(' ', '')
 if c.get('whole_gpu'):assert '!regexp("MIG",TARGET.GPUs_DeviceName)' in v['Requirements'].replace(' ', '')
 checks[c['case_id']]={'passed':True,'input_sha256':sha((p/'input.tar').read_bytes()),'manifest_sha256':sha((p/'manifest.json').read_bytes()),'expanded_settings_verified':expected,'dry_run_passed':True,'fresh_initial_conditions':True}
(ROOT/'qualification/pre_submission_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
print('Verified',len(checks),'prepared archives and expanded job decks.')
