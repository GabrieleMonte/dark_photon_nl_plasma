"""Bounded CPU-stand-in/GPU PIC reference and restart checks; no production inference."""
from pathlib import Path
import tempfile,json,sys,gc
import numpy as np
METRICS={}

def config(family='P1',seed=1,gpu=False):
    return {'case_id':f'test_{family}_seed{seed}','qualification':True,'checkpoint_wall_seconds':3600,'max_total_wall_seconds':1800,
        'reference_case':['test',1e-4 if family=='P1' else 3e-4,1e-8,10.,30.,0,
            {'seed':seed,'L':32. if gpu else 8.,'ppc':32 if gpu else 4}]}

def compare_npz(a,b,keys=None,tolerance=1e-10):
    largest=0.;ok=True
    with np.load(a,allow_pickle=False) as x,np.load(b,allow_pickle=False) as y:
        for k in (keys or x.files):
            if x[k].dtype.kind not in 'fci':
                ok &= np.array_equal(x[k],y[k]);continue
            aa,bb=x[k],y[k]
            if aa.shape!=bb.shape:return False,float('inf')
            if not (np.isfinite(aa).all() and np.isfinite(bb).all()):
                ok &= np.array_equal(aa,bb,equal_nan=True);continue
            dev=float(np.max(abs(aa-bb),initial=0.)/max(1.,float(np.max(abs(aa),initial=0.))))
            largest=max(largest,dev);ok &= dev<=tolerance
    return bool(ok),largest

def tests(gpu=False):
    if not gpu:
        from cpu_backend import fake_cupy
        sys.modules['cupy']=fake_cupy()
    import run_e
    checks={};prefix='gpu' if gpu else 'cpu';tol=1e-10 if gpu else 0.
    final_particle_signatures=[]
    with tempfile.TemporaryDirectory() as td:
        root=Path(td)
        for family,seed in (('P1',1),('P1',2),('H3',1)):
            c=config(family,seed,gpu);stem=f'{prefix}_{family}_seed{seed}'
            ref=root/(stem+'_reference');full=root/(stem+'_full');split=root/(stem+'_split')
            ns,tag,_=run_e.namespace(c,ref);ns['run_case'](*c['reference_case'][1:])
            run_e.execute(c,full)
            for _ in range(2):
                try:run_e.execute(c,split,stop_after_chunks=1)
                except SystemExit as e:assert e.code==85
                else:raise AssertionError('Forced checkpoint did not occur')
            run_e.execute(c,split)
            actual=full/'native';source=ns['RUN_DIR'];pairs={
                'reference_fields':(source/(tag+'.ckpt.npz'),actual/(tag+'.ckpt.npz')),
                'reference_snapshots':(source/(tag+'_snaps.npz'),actual/(tag+'_snaps.npz')),
                'restart_fields':(actual/(tag+'.ckpt.npz'),split/'native'/(tag+'.ckpt.npz')),
                'restart_snapshots':(actual/(tag+'_snaps.npz'),split/'native'/(tag+'_snaps.npz')),
                'restart_history':(full/'result.npz',split/'result.npz')}
            for label,(a,b) in pairs.items():
                ok,dev=compare_npz(a,b,tolerance=tol);checks[stem+'_'+label]=ok;METRICS[stem+'_'+label+'_max_scaled_difference']=dev
            a=np.loadtxt(source/(tag+'.dat'));b=np.loadtxt(actual/(tag+'.dat'))
            dev=float(np.max(abs(a-b)/np.maximum(1.,np.max(abs(a),axis=0))))
            checks[stem+'_reference_table']=dev<=tol;METRICS[stem+'_table_max_scaled_difference']=dev
            audit=json.loads((split/'restore_audit.json').read_text())
            checks[stem+'_restored_state_exact']=audit['passed'] and all(audit['checks'].values())
            with np.load(full/'result.npz') as z:
                split_identity=z['budget_err']-z['budget_res']-z['Q_num']-((z['U_grid']-z['U_grid'][0])-(z['U_int']-z['U_int'][0]))
                checks[stem+'_energy_decomposition']=bool(abs(split_identity).max()<1e-10)
                checks[stem+'_all_14_diagnostics_finite']=all(k in z and np.isfinite(z[k]).all() for k in run_e.DIAG_KEYS)
                checks[stem+'_diagnostic_clock_is_pre_step']=bool(z['step_count']==300 and len(z['t'])==30 and abs(z['t'][-1]-29.)<1e-8 and z['state_t']>z['t'][-1])
            try:run_e.execute(dict(c,case_id='wrong'),split)
            except RuntimeError as e:checks[stem+'_wrong_config_rejected']='configuration hash' in str(e)
            else:checks[stem+'_wrong_config_rejected']=False
            if family=='P1':
                with np.load(actual/(tag+'.ckpt.npz')) as z:final_particle_signatures.append(z['e_x'][:100].copy())
            del ns;gc.collect()
        checks[prefix+'_different_seeds_produce_different_particles']=not np.array_equal(*final_particle_signatures)
        assert all(checks.values()),checks
    return checks

if __name__=='__main__':
    checks=tests();Path('cpu_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    Path('cpu_metrics.json').write_text(json.dumps(METRICS,indent=2)+'\n');print(json.dumps(checks,indent=2))
