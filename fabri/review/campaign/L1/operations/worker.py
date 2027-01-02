"""Verify frozen L1 inputs, qualify the GPU runtime, or run one declared science case."""
from pathlib import Path
import hashlib,json,sys,tarfile,traceback,time,tempfile

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(4194304),b''):h.update(block)
    return h.hexdigest()

def main():
    manifest=json.loads(Path('manifest.json').read_text())
    for name,digest in manifest['files'].items():
        if sha(name)!=digest:raise RuntimeError('Input hash mismatch: '+name)
    if not Path('vendor/cupy/__init__.py').exists():
        with tarfile.open('vendor_bundle.tar.gz') as tf:tf.extractall('vendor')
    sys.path[:0]=[str(Path('software').resolve()),str(Path('vendor').resolve())]
    import cupy as cp,numpy as np,run_staged,run_fixed
    props=cp.cuda.runtime.getDeviceProperties(0)
    Path('runtime.json').write_text(json.dumps({'gpu':props['name'].decode(),'numpy':np.__version__,
        'cupy':cp.__version__,'python':sys.version,'driver_version':cp.cuda.runtime.driverGetVersion(),
        'runtime_version':cp.cuda.runtime.runtimeGetVersion()},indent=2)+'\n')
    c=json.loads(Path('config.json').read_text())
    if manifest['kind']=='qualification':
        import qualify_l1
        if not Path('pilot_preflight.json').exists():
            begin=time.monotonic();checks=qualify_l1.tests(gpu=True)
            Path('pilot_preflight.json').write_text(json.dumps({'passed':all(checks.values()),
                'checks':checks,'seconds':time.monotonic()-begin},indent=2)+'\n')
        run_staged.execute(c,stop_rule='inside_stage2' if not Path('restart.npz').exists() else None)
        status=json.loads(Path('status.json').read_text());assert status['resumes']==1
        with tempfile.TemporaryDirectory() as td:
            ns=run_staged.reference(c,True,td)
            assert qualify_l1.same_npz(ns['OUT'],'result.npz')
            assert qualify_l1.same_npz(Path(td)/'final.ckpt.npz','final.ckpt.npz')
        Path('qualification.json').write_text(json.dumps({**json.loads(Path('pilot_preflight.json').read_text()),
            'native_restart_reference_exact':True,'passed':True},indent=2)+'\n')
    elif c['kind']=='staged':run_staged.execute(c)
    elif c['kind']=='fixed':run_fixed.execute(c)
    else:raise ValueError(c['kind'])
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
                for name in ('manifest.json','config.json','result.npz','status.json','runtime.json','qualification.json',
                    'pilot_preflight.json','failure.txt','exit_code.txt','restart.npz','final.ckpt.npz','native'):
                    if Path(name).exists():tf.add(name,arcname=name)
    sys.exit(rc)
