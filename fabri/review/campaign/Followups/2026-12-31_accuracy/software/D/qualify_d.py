"""Bounded heated/cooling reference and transactional restart checks."""
from pathlib import Path
import tempfile,json,gc,time
import numpy as np
import run_d

def same_npz(a,b,keys=None):
    with np.load(a,allow_pickle=False) as x,np.load(b,allow_pickle=False) as y:
        return all(np.array_equal(x[k],y[k],equal_nan=True) if x[k].dtype.kind in 'fc' else np.array_equal(x[k],y[k]) for k in (keys or x.files))

def config(variant='baseline',N=16):
    dt=1. if variant=='dt1' else 2.;tol=1e-5 if variant=='ttol' else 1e-4
    return {'case_id':'test_'+variant,'qualification':True,'checkpoint_wall_seconds':3600,'max_total_wall_seconds':3600,
        'reference_case':['test',2,N,float(2*N),3e-4,1e-8,400.,1200.-1e-12,dt,
            {'heat_capacity':.025,'relax_rate':2e-4,'rel_shift':.0017081,'theta_tol':tol}]}

def tests(gpu=False):
    prefix='gpu' if gpu else 'cpu';checks={};N=768 if gpu else 16;cache_lag=False
    with tempfile.TemporaryDirectory() as td:
        root=Path(td)
        for variant in ('baseline','dt1','ttol'):
            c=config(variant,N);stem=prefix+'_'+variant
            ref=root/(variant+'_reference');full=root/(variant+'_full');split=root/(variant+'_split')
            ns,tag,pars=run_d.namespace(c,gpu,ref);ns['run_case'](*c['reference_case'][1:])
            run_d.execute(c,gpu,full)
            for stop in range(2):
                try:run_d.execute(c,gpu,split,stop_after_chunks=1)
                except SystemExit as e:assert e.code==85
                else:raise AssertionError('Forced checkpoint did not occur')
                with np.load(split/'restart.npz') as z:cache_lag |= float(z['state_theta'])!=float(z['ops_theta_ops'])
            run_d.execute(c,gpu,split)
            actual=full/'native';ref=ns['RUN_DIR']
            checks[stem+'_reference_table_exact']=(ref/(tag+'.dat')).read_bytes()==(actual/(tag+'.dat')).read_bytes()
            checks[stem+'_reference_fields_exact']=same_npz(ref/(tag+'.ckpt.npz'),actual/(tag+'.ckpt.npz'))
            checks[stem+'_reference_snapshots_exact']=same_npz(ref/(tag+'_snaps.npz'),actual/(tag+'_snaps.npz'))
            checks[stem+'_restart_fields_exact']=same_npz(actual/(tag+'.ckpt.npz'),split/'native'/(tag+'.ckpt.npz'))
            checks[stem+'_restart_result_exact']=same_npz(full/'result.npz',split/'result.npz')
            with np.load(full/'restart.npz') as z:keys=[k for k in z.files if k.startswith(('ops_','part_'))]
            checks[stem+'_restart_history_snapshots_cache_exact']=same_npz(full/'restart.npz',split/'restart.npz',keys)
            with np.load(full/'result.npz') as z:
                checks[stem+'_roundoff_endpoint_completed']=bool(z['t'][-1]==1200. and z['T_end']!=1200.)
                checks[stem+'_heating_and_cooling_exercised']=bool(z['theta'].max()>1.001 and z['Q_cool'][-1]>1e-6 and z['theta'][-1]<z['theta'].max())
                checks[stem+'_heat_closure_keeps_cooling']=bool(np.array_equal(z['heat_closure_residual'],pars['heat_capacity']*(z['theta']-1)+z['Q_cool']-z['Q_loss']))
            try:run_d.execute(dict(c,case_id='wrong'),gpu,split)
            except RuntimeError as e:checks[stem+'_wrong_config_rejected']='configuration hash' in str(e)
            else:checks[stem+'_wrong_config_rejected']=False
            del ns;gc.collect()
        checks[prefix+'_nontrivial_cache_lag_exercised']=bool(cache_lag)
        assert all(checks.values()),checks
    return checks

if __name__=='__main__':
    checks=tests();Path('cpu_checks.json').write_text(json.dumps(checks,indent=2)+'\n');print(json.dumps(checks,indent=2))
