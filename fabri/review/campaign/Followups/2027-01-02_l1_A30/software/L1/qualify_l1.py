"""Bounded tests against the frozen drivers; shortened schedules are qualification-only."""
from pathlib import Path
import tempfile,json,gc
import numpy as np
import run_staged,run_fixed

def same_npz(a,b,keys=None):
    with np.load(a,allow_pickle=False) as x,np.load(b,allow_pickle=False) as y:
        return all(np.array_equal(x[k],y[k],equal_nan=True) if x[k].dtype.kind in 'fc' else np.array_equal(x[k],y[k]) for k in (keys or x.files))

def config(dt=2,N=16,end='quiet'):
    return {'case_id':f'test_staged_dt{dt}_{end}','kind':'staged','qualification':True,'test_end':end,
        'checkpoint_wall_seconds':3600,'max_total_wall_seconds':1800,
        'env':{'SL_AEFF':'3.3','SL_DTHETA':'0.03','SL_XSW':'-0.3','SL_SEED':'0',
            'SL_N':str(N),'SL_L':str(2*N),'SL_DT':str(dt),'SL_WDOT_FAST':'1e-5',
            'SL_T_STALL':'1000' if end=='cap' else '80','SL_T_SMOOTH':'20',
            'SL_T_CHUNK':'20','SL_T_CKPT':'40','SL_T2_MAX':'120'}}

def fixed_config(N=16,ratio=.5):
    return {'case_id':'test_fixed','kind':'fixed','qualification':True,
        'checkpoint_wall_seconds':3600,'max_total_wall_seconds':1800,
        'reference_case':['test-fixed',2,N,float(2*N),3e-4,0.,0.,600.,1.,{'seed':0,'Ti_over_Te':ratio}]}

def interrupted(c,gpu,path,rule):
    try:run_staged.execute(c,gpu,path,stop_rule=rule)
    except SystemExit as e:assert e.code==85
    else:raise AssertionError('Forced checkpoint did not occur')

def tests(gpu=False):
    checks={};prefix='gpu' if gpu else 'cpu';N=256 if gpu else 16
    with tempfile.TemporaryDirectory() as td:
        root=Path(td)
        for dt,end in ((.5,'quiet'),(1,'quiet'),(.5,'cap'),(.5,'reached')):
            c=config(dt,N,end);stem=f'{prefix}_dt{dt}_{end}'
            ref=root/(stem+'_ref');ref.mkdir();full=root/(stem+'_full');split=root/(stem+'_split')
            ns=run_staged.reference(c,gpu,ref)
            run_staged.execute(c,gpu,full)
            interrupted(c,gpu,split,'switch')
            if end!='reached':interrupted(c,gpu,split,'inside_stage2')
            interrupted(c,gpu,split,'second_switch')
            run_staged.execute(c,gpu,split)
            checks[stem+'_reference_result_exact']=same_npz(ns['OUT'],full/'result.npz')
            checks[stem+'_reference_fields_exact']=same_npz(ref/'final.ckpt.npz',full/'final.ckpt.npz')
            checks[stem+'_restart_result_exact']=same_npz(full/'result.npz',split/'result.npz')
            checks[stem+'_restart_fields_exact']=same_npz(full/'final.ckpt.npz',split/'final.ckpt.npz')
            with np.load(full/'restart.npz') as z:keys=[k for k in z.files if k.startswith('ops_')]
            checks[stem+'_restart_operator_cache_exact']=same_npz(full/'restart.npz',split/'restart.npz',keys)
            status=json.loads((full/'status.json').read_text())
            checks[stem+'_expected_stage_end']=status['stage2_end']==end
            if end in ('quiet','cap'):checks[stem+'_scientific_failure_recorded']=status['scientific_acceptance']=='FAILED_PREPARATION_OR_STAGE2_END'
            try:run_staged.execute({**c,'case_id':'wrong'},gpu,split)
            except RuntimeError as e:checks[stem+'_wrong_config_rejected']='configuration hash' in str(e)
            else:checks[stem+'_wrong_config_rejected']=False
            # Stage phases and the stall helper are the original upstream functions.
            model=ns['model'];eps=1e-6
            checks[stem+'_phase_continuity']=all(abs(model.phase(ts+eps)-model.phase(ts-eps))<1e-7 for ts in (ns['T1'],model.t2))
            del ns;gc.collect()
        c=config(2,N);ns,_=run_staged.namespace(c,gpu,root/'stall')
        blocks={k:([1.,1] if k<4 else [.01,1]) for k in range(8)}
        checks[prefix+'_stall_criterion']=bool(ns['stage2_stalled'](blocks,ns['T1']+160)) and not ns['stage2_stalled']({k:[1.,1] for k in range(8)},ns['T1']+160)
        for ratio in (.5,1.):
            c=fixed_config(N,ratio);stem=f'{prefix}_fixed_{ratio:g}';ref=root/(stem+'_ref');full=root/(stem+'_full');split=root/(stem+'_split')
            ns,tag=run_fixed.namespace(c,gpu,ref);ns['run_case'](*c['reference_case'][1:])
            run_fixed.execute(c,gpu,full)
            try:run_fixed.execute(c,gpu,split,stop_after_chunks=1)
            except SystemExit as e:assert e.code==85
            else:raise AssertionError('Fixed-control checkpoint did not occur')
            run_fixed.execute(c,gpu,split)
            checks[stem+'_reference_table_exact']=(ns['RUN_DIR']/(tag+'.dat')).read_bytes()==(full/'native'/(tag+'.dat')).read_bytes()
            checks[stem+'_reference_fields_exact']=same_npz(ns['RUN_DIR']/(tag+'.ckpt.npz'),full/'native'/(tag+'.ckpt.npz'))
            checks[stem+'_reference_snapshots_exact']=same_npz(ns['RUN_DIR']/(tag+'_snaps.npz'),full/'native'/(tag+'_snaps.npz'))
            checks[stem+'_restart_fields_exact']=same_npz(full/'native'/(tag+'.ckpt.npz'),split/'native'/(tag+'.ckpt.npz'))
            checks[stem+'_restart_result_exact']=same_npz(full/'result.npz',split/'result.npz')
        assert all(checks.values()),checks
    return checks

if __name__=='__main__':
    checks=tests();Path('cpu_checks.json').write_text(json.dumps(checks,indent=2)+'\n');print(json.dumps(checks,indent=2))
