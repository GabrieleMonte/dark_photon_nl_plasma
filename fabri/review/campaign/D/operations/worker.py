"""Verify frozen D inputs and execute a reference-matched heated trajectory."""
from pathlib import Path
import hashlib,json,sys,tarfile,traceback,time,tempfile,resource,gc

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
    import cupy as cp,numpy as np,run_d
    props=cp.cuda.runtime.getDeviceProperties(0)
    runtime={'gpu':props['name'].decode(),'numpy':np.__version__,'cupy':cp.__version__,'python':sys.version,
        'driver_version':cp.cuda.runtime.driverGetVersion(),'runtime_version':cp.cuda.runtime.runtimeGetVersion(),
        'device_total_bytes':int(props['totalGlobalMem'])}
    def save_runtime():
        runtime.update(max_host_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            cupy_pool_reserved_bytes=cp.get_default_memory_pool().total_bytes())
        Path('runtime.json').write_text(json.dumps(runtime,indent=2)+'\n')
    save_runtime();c=json.loads(Path('config.json').read_text())
    if manifest['kind']=='qualification':
        import qualify_d
        if not Path('pilot_preflight.json').exists():
            begin=time.monotonic();checks=qualify_d.tests(gpu=True)
            Path('pilot_preflight.json').write_text(json.dumps({'passed':all(checks.values()),'checks':checks,
                'seconds':time.monotonic()-begin,'gpu_grid_N':768},indent=2)+'\n')
            gc.collect();save_runtime();cp.get_default_memory_pool().free_all_blocks()
        run_d.execute(c,stop_after_chunks=1 if not Path('restart.npz').exists() else None)
        status=json.loads(Path('status.json').read_text());assert status['resumes']==1
        with tempfile.TemporaryDirectory() as td:
            ns,tag,_=run_d.namespace(c,True,td);ns['run_case'](*c['reference_case'][1:])
            assert qualify_d.same_npz(ns['RUN_DIR']/(tag+'.ckpt.npz'),Path('native')/(tag+'.ckpt.npz'))
            assert (ns['RUN_DIR']/(tag+'.dat')).read_bytes()==(Path('native')/(tag+'.dat')).read_bytes()
            assert qualify_d.same_npz(ns['RUN_DIR']/(tag+'_snaps.npz'),Path('native')/(tag+'_snaps.npz'))
        Path('qualification.json').write_text(json.dumps({**json.loads(Path('pilot_preflight.json').read_text()),
            'native_restart_reference_exact':True,'passed':True},indent=2)+'\n')
    else:run_d.execute(c)
    save_runtime()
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
                    'pilot_preflight.json','failure.txt','exit_code.txt','restart.npz','native'):
                    if Path(name).exists():tf.add(name,arcname=name)
    sys.exit(rc)
