"""Frozen GPU job entrypoint; explicit checkpoints and archival status."""
from pathlib import Path
import hashlib,json,os,sys,tarfile,time,traceback

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
    return h.hexdigest()

def main():
    manifest=json.loads(Path('manifest.json').read_text())
    for name,digest in manifest['files'].items():
        if sha(name)!=digest:raise RuntimeError('Input hash mismatch: '+name)
    if not Path('vendor/cupy/__init__.py').exists():
        with tarfile.open('vendor_bundle.tar.gz') as tf:tf.extractall('vendor')
    sys.path.insert(0,str(Path('vendor').resolve()))
    sys.path.insert(0,str(Path('software').resolve()))
    import run_b
    cfg=json.loads(Path('config.json').read_text())
    initial=next(Path('.').glob('zak3d_*.ckpt.npz'),None)
    if manifest['kind']=='qualification':
        import qualify_b
        if not Path('pilot_preflight.json').exists():
            qualify_b.cpu_tests();qualify_b.gpu_tests(initial)
            Path('pilot_preflight.json').write_text(json.dumps(qualify_b.checks,indent=2)+'\n')
        # Force one real scheduler checkpoint/restart using the actual 256^3 state.
        status=run_b.execute(cfg,initial,stop_after_chunks=2)
        if status==85:return 85
        assert json.loads(Path('status.json').read_text())['resumes']>=1
        Path('qualification.json').write_text(json.dumps({'passed':True,
            'checks':json.loads(Path('pilot_preflight.json').read_text()),
            'native_scheduler_checkpoint_resume':True},indent=2)+'\n')
    else:
        import cupy as cp,numpy as np
        props=cp.cuda.runtime.getDeviceProperties(0)
        Path('runtime.json').write_text(json.dumps({'gpu':props['name'].decode(),
            'numpy':np.__version__,'cupy':cp.__version__,'python':sys.version,
            'driver_version':cp.cuda.runtime.driverGetVersion()},indent=2)+'\n')
        status=run_b.execute(cfg,initial)
    return status

if __name__=='__main__':
    rc=1
    try:rc=main()
    except Exception:
        Path('failure.txt').write_text(traceback.format_exc());traceback.print_exc()
    finally:
        if rc!=85:
            Path('exit_code.txt').write_text(str(rc)+'\n')
            with tarfile.open('results.tar','w') as tf:
                for name in ('manifest.json','config.json','result.npz','status.json','runtime.json',
                             'qualification.json','pilot_preflight.json','failure.txt',
                             'exit_code.txt','restart.npz'):
                    if Path(name).exists():tf.add(name,arcname=name)
    sys.exit(rc)
