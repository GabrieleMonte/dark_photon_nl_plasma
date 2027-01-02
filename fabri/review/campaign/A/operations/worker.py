"""Verify frozen A inputs and execute the reference-driver checkpoint adapter."""
from pathlib import Path
import hashlib,json,sys,tarfile,traceback,time

def sha(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def main():
 manifest=json.loads(Path('manifest.json').read_text())
 for name,digest in manifest['files'].items():
  if sha(name)!=digest:raise RuntimeError('Input hash mismatch: '+name)
 if not Path('vendor/cupy/__init__.py').exists():
  with tarfile.open('vendor_bundle.tar.gz') as tf:tf.extractall('vendor')
 sys.path[:0]=[str(Path('software').resolve()),str(Path('vendor').resolve())]
 import cupy as cp,numpy as np,run_a
 props=cp.cuda.runtime.getDeviceProperties(0)
 Path('runtime.json').write_text(json.dumps({'gpu':props['name'].decode(),'numpy':np.__version__,'cupy':cp.__version__,'python':sys.version,'driver_version':cp.cuda.runtime.driverGetVersion(),'runtime_version':cp.cuda.runtime.runtimeGetVersion()},indent=2)+'\n')
 c=json.loads(Path('config.json').read_text())
 if manifest['kind']=='qualification':
  import qualify_a
  if not Path('pilot_preflight.json').exists():
   begin=time.monotonic();checks=qualify_a.tests(gpu=True)
   Path('pilot_preflight.json').write_text(json.dumps({'passed':all(checks.values()),'checks':checks,'seconds':time.monotonic()-begin},indent=2)+'\n')
  run_a.execute(c,stop_after_chunks=1 if not Path('restart.npz').exists() else None)
  status=json.loads(Path('status.json').read_text());assert status['resumes']==1
  # Full interrupted trajectory must equal the already completed uninterrupted reference.
  import tempfile
  with tempfile.TemporaryDirectory() as tmp:
   ns,tag=run_a.namespace(c,True,tmp);ns['run_case'](*c['reference_case'][1:])
   assert qualify_a.same_npz(ns['RUN_DIR']/(tag+'.ckpt.npz'),Path('native')/(tag+'.ckpt.npz'))
   assert (ns['RUN_DIR']/(tag+'.dat')).read_bytes()==(Path('native')/(tag+'.dat')).read_bytes()
   assert qualify_a.same_npz(ns['RUN_DIR']/(tag+'_snaps.npz'),Path('native')/(tag+'_snaps.npz'))
  Path('qualification.json').write_text(json.dumps({'passed':True,'native_restart_reference_exact':True,**json.loads(Path('pilot_preflight.json').read_text())},indent=2)+'\n')
 else:run_a.execute(c)
 return 0
if __name__=='__main__':
 rc=1
 try:rc=main()
 except SystemExit as e:rc=int(e.code)
 except Exception:
  Path('failure.txt').write_text(traceback.format_exc());traceback.print_exc()
 finally:
  if rc!=85:
   Path('exit_code.txt').write_text(str(rc)+'\n')
   with tarfile.open('results.tar','w') as tf:
    for name in ('manifest.json','config.json','result.npz','status.json','runtime.json','qualification.json','pilot_preflight.json','failure.txt','exit_code.txt','restart.npz','native'):
     if Path(name).exists():tf.add(name,arcname=name)
 sys.exit(rc)
