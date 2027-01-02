"""Bounded CPU/reference and GPU qualification; no production histories."""
from pathlib import Path
import json, os, shutil, subprocess, sys, tempfile, time, gc
import numpy as np
import run_b

BASE=Path(__file__).resolve().parent
checks={}

def same(a,b,keys):
    with np.load(a) as x, np.load(b) as y:
        return all(np.array_equal(x[k],y[k]) for k in keys)

def cpu_tests():
    original=run_b.HERE
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp); shutil.copytree(BASE/'reference',tmp/'reference')
        # Matched test-only small grids and shortened times, applied to BOTH executions.
        rh=tmp/'reference/review/run_ramp_hold.py'
        s=rh.read_text().replace('3.45e-8, 1e-8','3.45e-6, 1e-6').replace('10, 2000','10, 20').replace('use_gpu=True','use_gpu=False')
        rh.write_text(s.replace('DT = 2.0','DT = 1.0'))
        lo=tmp/'reference/review/run_offresonance_long.py'
        s=lo.read_text().replace('256, 512.0, 1e-4','16, 32.0, 1e-4').replace('1.5e4','40.0').replace('use_gpu=True','use_gpu=False')
        lo.write_text(s.replace('DT, SEED = 2.0, 1','DT, SEED = 1.0, 1')); run_b.HERE=tmp
        c=dict(case_id='test',N=16,L=32.,ndim=3,E_DP=1e-4,zeta_ref=4.64e-4,dt=1.,numerical_refinement=True,
               seed=1,noise_Ws=1e-12,diag_every=10,chunk_steps=20,
               checkpoint_wall_seconds=1e9,max_total_wall_seconds=300)
        for family,x in [('B1',-.92),('B2',.5)]:
            cfg=dict(c,family=family,x=x,hold_time=200.)
            initial=None
            if family=='B1':
                env=dict(os.environ,RH_NDIM='3',RH_L='32',RH_SEED='1',RH_X=str(x),RH_T='200')
                script=rh; reference=tmp/'reference/review/out/rhold3d_x-0.92_L32_seed1.npz'
            else:
                hot=run_b.DrivenZakharov(3,16,32.,1e-4,use_gpu=False)
                hot.seed_noise(1e-6,seed=1); hot.run(100,2)
                initial=tmp/'reference/next_runs/checkpoints/zak3d_Edp1e-04_N16_L32_nus0.5_wdot0e+00_seed1_v0.ckpt.npz'
                initial.parent.mkdir(parents=True); hot.save_state(initial)
                env=dict(os.environ,LONG_NDIM='3',LONG_BRANCH='hot',LONG_X=str(x),LONG_T='200')
                script=lo;reference=tmp/'reference/review/out/long3d_hot_x+0.50.npz'
            subprocess.run([sys.executable,str(script)],env=env,check=True,capture_output=True)
            full=tmp/(family+'_full'); split=tmp/(family+'_split')
            assert run_b.execute(cfg,initial,gpu=False,workdir=full)==0
            assert run_b.execute(cfg,initial,gpu=False,workdir=split,stop_after_chunks=2)==85
            assert run_b.execute(cfg,initial,gpu=False,workdir=split)==0
            refkeys=['t','W0','Ws','P_in','nu_rms']
            if family=='B1':refkeys+=['P_loss','t_mode','W_mode']
            else:refkeys+=['P_blocks','block_edges']
            checks[family+'_reference_diagnostics_exact']=same(reference,full/'result.npz',refkeys)
            checks[family+'_restart_fields_exact']=same(full/'restart.npz',split/'restart.npz',
                    ['E_hat','nu_hat','u_hat','t','Q_in','Q_loss','W_start'])
            checks[family+'_restart_history_exact']=same(full/'result.npz',split/'result.npz',list(run_b.DrivenZakharov.diag_keys))
            try:run_b.execute(dict(cfg,x=x+.01),initial,gpu=False,workdir=split)
            except RuntimeError as e:checks[family+'_wrong_config_rejected']='configuration hash' in str(e)
        run_b.HERE=original
    assert all(checks.values()),checks

def gpu_tests(initial):
    import cupy as cp
    cp.cuda.Device().use()
    props=cp.cuda.runtime.getDeviceProperties(0)
    info={'cupy':cp.__version__,'numpy':np.__version__,'python':sys.version,
          'gpu_name':props['name'].decode(),'total_memory':props['totalGlobalMem'],
          'driver_version':cp.cuda.runtime.driverGetVersion(),'runtime_version':cp.cuda.runtime.runtimeGetVersion()}
    # Identical Fourier state, NOT backend-dependent random loading.
    cpu=run_b.DrivenZakharov(3,16,32.,1e-4,use_gpu=False,Delta0=-.0004)
    gpu=run_b.DrivenZakharov(3,16,32.,1e-4,use_gpu=True,Delta0=-.0004)
    cpu.seed_noise(1e-6,seed=1)
    for name in ('E_hat','nu_hat','u_hat'):setattr(gpu,name,cp.asarray(getattr(cpu,name)))
    a=cpu.run(200,2);b=gpu.run(200,2)
    checks['cpu_gpu_small_work']=bool(np.allclose(a['Q_in'],b['Q_in'],rtol=1e-10,atol=1e-14))
    checks['cpu_gpu_small_fields']=bool(np.allclose(cpu.E_hat,cp.asnumpy(gpu.E_hat),rtol=1e-9,atol=1e-13))
    del cpu,gpu;gc.collect();cp.get_default_memory_pool().free_all_blocks();cp.fft.config.get_plan_cache().clear()
    cfg=dict(case_id='gpu_probe',family='B2',N=256,L=512.,E_DP=1e-4,zeta_ref=4.64e-4,dt=2.,x=.5,seed=1,hold_time=40.)
    m,ns,end=run_b.reference_namespace(cfg,True)
    assert run_b.digest(initial)=='c17d25c51cf7a339c1e61230e94f6a594c60eaed29832d258a632361c3a0eb8a'
    m.load_state(initial);checks['hot_shape_time']=m.E_hat.shape==(3,256,256,256) and m.t==300000
    m.t=0.; start=time.monotonic();r=m.run(40,2);cp.cuda.Stream.null.synchronize()
    info['hot_20_steps_seconds']=time.monotonic()-start
    info['cupy_pool_allocated_bytes']=cp.get_default_memory_pool().total_bytes()
    info['gpu_memory_free_bytes'],info['gpu_memory_total_bytes']=cp.cuda.runtime.memGetInfo()
    checks['full_grid_finite']=all(np.isfinite(r[k]).all() for k in m.diag_keys)
    # On-device state checkpoint/reload and matched continuation from the real turbulent state.
    m.save_state('probe_state.npz');direct=m.run(60,2)
    state=cp.asnumpy(m.E_hat)
    m.load_state('probe_state.npz');replayed=m.run(60,2)
    checks['gpu_hot_restart_exact']=all(np.array_equal(direct[k],replayed[k]) for k in m.diag_keys) and np.array_equal(state,cp.asnumpy(m.E_hat))
    Path('probe_state.npz').unlink()
    Path('runtime.json').write_text(json.dumps(info,indent=2)+'\n')
    assert all(checks.values()),checks

if __name__=='__main__':
    cpu_tests()
    if '--gpu' in sys.argv:gpu_tests(sys.argv[sys.argv.index('--gpu')+1])
    Path('qualification.json').write_text(json.dumps({'passed':all(checks.values()),'checks':checks},indent=2)+'\n')
    print(json.dumps(checks,indent=2))
