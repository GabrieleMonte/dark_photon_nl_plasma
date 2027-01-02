"""Per-job full-grid reference/native-restart preflight before any follow-up production."""
from pathlib import Path
import hashlib,json,sys,tarfile,traceback,shutil,gc,resource
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(4194304),b''):h.update(b)
    return h.hexdigest()
def write(p,v):Path(p).write_text(json.dumps(v,indent=2)+'\n')
def main():
    manifest=json.loads(Path('manifest.json').read_text());c=manifest['case']
    for name,digest in manifest['files'].items():assert sha(name)==digest,'Input changed: '+name
    if not Path('vendor/cupy/__init__.py').exists():
        with tarfile.open('vendor_bundle.tar.gz') as tf:tf.extractall('vendor')
    sys.path[:0]=[str((Path('software')/c['adapter']).resolve()),str(Path('software').resolve()),str(Path('vendor').resolve())]
    import cupy as cp,numpy as np,preflight
    prop=cp.cuda.runtime.getDeviceProperties(0)
    assert any(name in prop['name'].decode() for name in c['gpu_device_regex'].split('|')),'Unexpected GPU family'
    if c.get('whole_gpu'):
        assert prop['totalGlobalMem']>70*1024**3,'The matched D3 matrix requires a full H100 device'
    runtime={'gpu':prop['name'].decode(),'cupy':cp.__version__,'numpy':np.__version__,
        'driver_version':cp.cuda.runtime.driverGetVersion(),'runtime_version':cp.cuda.runtime.runtimeGetVersion(),
        'device_total_bytes':int(prop['totalGlobalMem'])}
    def save_runtime():
        runtime.update(host_max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,pool_reserved_bytes=cp.get_default_memory_pool().total_bytes())
        write('runtime.json',runtime)
    save_runtime();resume=Path('resume');resume.mkdir(exist_ok=True);folder=resume/'preflight'
    initial=next(iter(Path('.').glob('zak3d_*.ckpt.npz')),None) if c['adapter']=='B' else None
    marker=resume/'PREFLIGHT.json'
    if not marker.exists():
        q=preflight.configuration(c);restart=folder/'restart.npz';restarted=restart.exists()
        if restarted:
            transport=json.loads((resume/'transport.json').read_text());assert sha(restart)==transport['sha256']
            print('PREFLIGHT NATIVE TRANSPORT VERIFIED',flush=True)
        try:preflight.advance(q,folder,True,force=not restarted,initial=initial)
        except SystemExit as e:
            if e.code==85:
                assert not restarted
                write(resume/'transport.json',{'sha256':sha(restart),'bytes':restart.stat().st_size})
                # Native files are reconstructed from the atomic restart on relaunch.
                if (folder/'native').exists():shutil.rmtree(folder/'native')
                save_runtime()
            raise
        assert restarted,'Actual scheduler transfer/relaunch is mandatory'
        gc.collect();cp.get_default_memory_pool().free_all_blocks();cp.fft.config.get_plan_cache().clear()
        checks=preflight.compare_reference(q,folder,True,initial)
        gc.collect();cp.get_default_memory_pool().free_all_blocks();cp.fft.config.get_plan_cache().clear()
        probe=preflight.hot_resource_probe(c) if c['adapter']=='D' else None
        evidence={'passed':True,'case_id':c['case_id'],'checks':checks,'transport':transport,'hot_probe':probe,
            'runtime':runtime,'limitation':'Functional reference/restart/resource checks; production convergence and scientific acceptance remain separate.'}
        write(marker,evidence);write('preflight.json',evidence)
        # Preserve compact preflight evidence, discard only generated test particle/field archives.
        for name in ('native','restart.npz','final.ckpt.npz'):
            p=folder/name
            if p.is_dir():shutil.rmtree(p)
            elif p.exists():p.unlink()
    else:
        evidence=json.loads(marker.read_text());assert evidence['passed'];write('preflight.json',evidence)
    print('PREFLIGHT PASSED; STARTING OR RESUMING '+c['case_id'],flush=True)
    prod=resume/'production'
    try:preflight.advance(c,prod,True,initial=initial)
    except SystemExit as e:
        if e.code==85:
            if (prod/'native').exists():shutil.rmtree(prod/'native')
            save_runtime()
        raise
    for n in ('result.npz','status.json'):shutil.copyfile(prod/n,n)
    save_runtime();return 0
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
                for n in ('manifest.json','config.json','runtime.json','preflight.json','result.npz','status.json','failure.txt','exit_code.txt','resume'):
                    if Path(n).exists():tf.add(n,arcname=n)
    sys.exit(rc)
