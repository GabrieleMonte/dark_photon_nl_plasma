"""Verify frozen PIC inputs, qualify native transport, and run the authorized seed cases."""
from pathlib import Path
import hashlib,json,sys,tarfile,traceback,time,resource,gc

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(4194304),b''):h.update(block)
    return h.hexdigest()

def write(path,value):Path(path).write_text(json.dumps(value,indent=2)+'\n')

def main():
    manifest=json.loads(Path('manifest.json').read_text())
    for name,digest in manifest['files'].items():
        if sha(name)!=digest:raise RuntimeError('Input hash mismatch: '+name)
    if not Path('vendor/cupy/__init__.py').exists():
        with tarfile.open('vendor_bundle.tar.gz') as tf:tf.extractall('vendor')
    sys.path[:0]=[str(Path('software').resolve()),str(Path('vendor').resolve())]
    import cupy as cp,numpy as np,run_e
    props=cp.cuda.runtime.getDeviceProperties(0)
    runtime={'gpu':props['name'].decode(),'numpy':np.__version__,'cupy':cp.__version__,'python':sys.version,
        'driver_version':cp.cuda.runtime.driverGetVersion(),'runtime_version':cp.cuda.runtime.runtimeGetVersion(),
        'device_total_bytes':int(props['totalGlobalMem'])}
    def save_runtime():
        runtime.update(max_host_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            cupy_pool_reserved_bytes=cp.get_default_memory_pool().total_bytes())
        write('runtime.json',runtime)
    save_runtime();c=json.loads(Path('config.json').read_text())
    if manifest['kind']=='qualification':
        import qualify_e
        restarting=Path('restart.npz').exists()
        if restarting:
            preflight=json.loads(Path('pilot_preflight.json').read_text())
            assert preflight['passed'] and sha('restart.npz')==preflight['transport_sha256'],'Transferred checkpoint changed'
        else:
            begin=time.monotonic();checks=qualify_e.tests(gpu=True)
            preflight={'passed':all(checks.values()),'checks':checks,'metrics':qualify_e.METRICS,
                'seconds':time.monotonic()-begin,'small_gpu_grid_N':32,'small_gpu_ppc':32}
            write('pilot_preflight.json',preflight)
            gc.collect();cp.get_default_memory_pool().free_all_blocks();save_runtime()
        try:run_e.execute(c,stop_after_chunks=None if restarting else 1)
        except SystemExit as e:
            if e.code==85:
                preflight.update(transport_sha256=sha('restart.npz'),transport_bytes=Path('restart.npz').stat().st_size,
                    before_transport_runtime=runtime)
                save_runtime();write('pilot_preflight.json',preflight)
            raise
        assert restarting,'Qualification must include an actual scheduler relaunch'
        status=json.loads(Path('status.json').read_text());audit=json.loads(Path('restore_audit.json').read_text())
        assert status['resumes']==1 and status['step_count']==300 and status['rows']==30
        assert abs(status['last_diagnostic_t']-29.)<1e-8 and abs(status['state_t']-30.)<1e-8
        assert status['max_energy_decomposition_defect']<1e-10
        assert audit['passed'] and all(audit['checks'].values()) and audit['step_count']==100
        assert c['reference_case'][6]['L']==512 and c['reference_case'][6]['ppc']==256
        assert preflight['transport_bytes']>4294967296
        write('qualification.json',{**preflight,'native_transport_verified':True,'native_restore_exact':True,
            'gpu_grid_N':512,'ppc_per_species':256,'particles_per_species':512*512*256,'passed':True,
            'limitation':'Short functional tests and exact serialized-state restoration, not bitwise reproducibility of long atomic-deposition trajectories or physical convergence.'})
    else:run_e.execute(c)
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
                    'pilot_preflight.json','restore_audit.json','failure.txt','exit_code.txt','restart.npz','native'):
                    if Path(name).exists():tf.add(name,arcname=name)
    sys.exit(rc)
