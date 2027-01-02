"""Short reference comparisons at the requested numerical settings and actual GPU grid."""
from pathlib import Path
import json,tempfile,gc,copy
import numpy as np

def configuration(c,small=False):
    family=c['adapter'];q=copy.deepcopy(c);q['case_id']='preflight';q['qualification']=True
    q['checkpoint_wall_seconds']=3600;q['max_total_wall_seconds']=3600
    if family=='D':
        q['reference_case'][0]='test';q['reference_case'][6:8]=[400.,1200.-1e-12]
        if small:q['reference_case'][2:4]=[16,32.]
    elif family=='L1':
        import qualify_l1
        if c['kind']=='staged':
            q=qualify_l1.config(float(c['env']['SL_DT']),16 if small else 256)
            q['env']['SL_SEED']=c['env']['SL_SEED']
            q['env']['SL_AEFF']=c['env']['SL_AEFF']
        else:
            q=qualify_l1.fixed_config(16 if small else 256,c['reference_case'][9]['Ti_over_Te'])
            q['reference_case'][8]=c['reference_case'][8]
        q['adapter']='L1';q['case_id']='preflight'
    else:
        q.update(hold_time=80.,chunk_steps=20,diag_every=10)
        if small:q.update(N=16,L=32.,checkpoint_sha256=None)
    return q

def advance(q,folder,gpu=True,force=False,initial=None):
    family=q['adapter']
    if family=='D':
        import run_d
        return run_d.execute(q,gpu,folder,stop_after_chunks=1 if force else None)
    if family=='B':
        import run_b
        rc=run_b.execute(q,initial,gpu,stop_after_chunks=1 if force else None,workdir=folder)
        if rc==85:raise SystemExit(85)
        return rc
    if q['kind']=='staged':
        import run_staged
        run_staged.execute(q,gpu,folder,stop_rule='switch' if force else None)
    else:
        import run_fixed
        run_fixed.execute(q,gpu,folder,stop_after_chunks=1 if force else None)
    return 0

def same_npz(a,b,keys=None):
    with np.load(a,allow_pickle=False) as x,np.load(b,allow_pickle=False) as y:
        return all(np.array_equal(x[k],y[k],equal_nan=True) if x[k].dtype.kind in 'fc' else np.array_equal(x[k],y[k]) for k in (keys or x.files))

def compare_reference(q,folder,gpu=True,initial=None):
    folder=Path(folder);family=q['adapter'];checks={}
    with tempfile.TemporaryDirectory() as td:
        ref=Path(td)
        if family=='D' or (family=='L1' and q['kind']=='fixed'):
            if family=='D':import run_d as adapter
            else:import run_fixed as adapter
            ns,tag,*_=adapter.namespace(q,gpu,ref);ns['run_case'](*q['reference_case'][1:])
            checks['reference_table_exact']=(ns['RUN_DIR']/(tag+'.dat')).read_bytes()==(folder/'native'/(tag+'.dat')).read_bytes()
            checks['reference_fields_exact']=same_npz(ns['RUN_DIR']/(tag+'.ckpt.npz'),folder/'native'/(tag+'.ckpt.npz'))
            checks['reference_snapshots_exact']=same_npz(ns['RUN_DIR']/(tag+'_snaps.npz'),folder/'native'/(tag+'_snaps.npz'))
            del ns
        elif family=='L1':
            import run_staged
            ns=run_staged.reference(q,gpu,ref)
            checks['reference_result_exact']=same_npz(ns['OUT'],folder/'result.npz')
            checks['reference_fields_exact']=same_npz(ref/'final.ckpt.npz',folder/'final.ckpt.npz')
            del ns
        else:
            import run_b
            model,ns,end=run_b.reference_namespace(q,gpu);model.load_state(initial);model.t=0.
            direct=model.run(end,q['dt'],diag_every=q['diag_every'])
            with np.load(folder/'result.npz') as z:checks['reference_diagnostics_exact']=all(np.array_equal(z[k],direct[k]) for k in model.diag_keys)
            with np.load(folder/'restart.npz') as z:
                checks['reference_fields_exact']=all(np.array_equal(z[k],model._to_host(getattr(model,k))) for k in ('E_hat','nu_hat','u_hat'))
            del model,ns
        with np.load(folder/'result.npz') as z:
            checks['finite_ordered_history']=bool(np.all(np.diff(z['t'])>0) and all(np.isfinite(z[k]).all() for k in ('W0','Ws','P_in','P_loss','Q_in','Q_loss','budget_err')))
        status=json.loads((folder/'status.json').read_text());checks['one_restart_completed']=status['resumes']==1
    gc.collect();assert all(checks.values()),checks
    return checks

def hot_resource_probe(c):
    """Exercise temperature-dependent arrays at elevated theta; no convergence claim."""
    import cupy as cp
    from zakharov import HeatedZakharov
    from ion_stability import mode_check,theta_limit
    a=c['reference_case'];theta=400.
    m=HeatedZakharov(a[1],a[2],a[3],a[4],use_gpu=True,heat_capacity=a[9]['heat_capacity'],relax_rate=a[9]['relax_rate'],theta_tol=1e-4)
    m._set_theta(theta);m.seed_noise(1e-3,seed=0);d=m.run(40.,a[8],diag_every=10)
    cp.cuda.Stream.null.synchronize();free,total=cp.cuda.runtime.memGetInfo()
    r={'N':a[2],'initial_theta':theta,'ion_theta_limit':theta_limit(m,a[8]),'finite':all(np.isfinite(d[k]).all() for k in m.diag_keys),
       'free_device_bytes_after_probe':int(free),'total_device_bytes':int(total),
       'pool_reserved_bytes':int(cp.get_default_memory_pool().total_bytes())}
    assert r['finite'] and free>2*1024**3,'Full-grid probe failed or has insufficient memory margin'
    del m;gc.collect();cp.get_default_memory_pool().free_all_blocks();cp.fft.config.get_plan_cache().clear()
    # Probe the highest retained ion mode explicitly. Low-k electric noise alone
    # does not promptly excite the mode that failed in the previous long run.
    m=HeatedZakharov(a[1],a[2],a[3],0.,use_gpu=True,heat_capacity=np.inf,relax_rate=0.)
    r['highest_retained_ion_mode']=mode_check(m,theta,a[8])
    assert r['highest_retained_ion_mode']['one_step_amplification']<1
    del m;gc.collect();cp.get_default_memory_pool().free_all_blocks();cp.fft.config.get_plan_cache().clear()
    return r
