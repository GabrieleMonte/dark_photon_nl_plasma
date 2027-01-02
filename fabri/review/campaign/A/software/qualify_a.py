"""Bounded reference equivalence, envelope and restart tests. No production evolutions."""
from pathlib import Path
import tempfile,json,time,gc
import numpy as np
import run_a
checks={}
def same_npz(a,b,keys=None):
    with np.load(a) as x,np.load(b) as y:
        return all(np.array_equal(x[k],y[k]) for k in (keys or x.files))
def config(family,N=16):
    dt=2. if family=='A1' else 1.
    return {'case_id':'test_'+family,'qualification':True,'reference_case':[family,2,N,2.*N,1e-4,1e-8,300.,600.,dt,{'seed':1,'T_on':0. if family=='A1' else 400.}], 'checkpoint_wall_seconds':3600,'max_total_wall_seconds':1800}
def tests(gpu=False):
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        for family in ('A1','A2'):
            c=config(family,256 if gpu else 16)
            ns,tag=run_a.namespace(c,gpu,root/(family+'_reference'))
            ns['run_case'](*c['reference_case'][1:])
            full=root/(family+'_full');split=root/(family+'_split')
            run_a.execute(c,gpu,full)
            try:run_a.execute(c,gpu,split,stop_after_chunks=1)
            except SystemExit as e:assert e.code==85
            else:raise AssertionError('No forced checkpoint')
            run_a.execute(c,gpu,split)
            prefix=('gpu_' if gpu else 'cpu_')+family
            ref=ns['RUN_DIR'];actual=full/'native'
            checks[prefix+'_reference_table_exact']=(ref/(tag+'.dat')).read_bytes()==(actual/(tag+'.dat')).read_bytes()
            checks[prefix+'_reference_fields_exact']=same_npz(ref/(tag+'.ckpt.npz'),actual/(tag+'.ckpt.npz'))
            checks[prefix+'_reference_snapshots_exact']=same_npz(ref/(tag+'_snaps.npz'),actual/(tag+'_snaps.npz'))
            checks[prefix+'_restart_fields_exact']=same_npz(actual/(tag+'.ckpt.npz'),split/'native'/(tag+'.ckpt.npz'))
            checks[prefix+'_restart_history_snapshots_exact']=same_npz(full/'restart.npz',split/'restart.npz',[k for k in np.load(full/'restart.npz').files if k.startswith('part_')])
            try:run_a.execute(dict(c,case_id='wrong'),gpu,split)
            except RuntimeError as e:checks[prefix+'_wrong_config_rejected']='configuration hash' in str(e)
            else:checks[prefix+'_wrong_config_rejected']=False
            m=ns['DrivenZakharov'](2,16,32.,1e-4,use_gpu=gpu,T_on=400.)
            checks[prefix+'_envelope_values']=all(np.isclose(m.envelope(t),v) for t,v in [(0.,0.),(200.,.5),(400.,1.),(600.,1.)])
            del m;gc.collect()
        assert all(checks.values()),checks
    return checks
if __name__=='__main__':
    tests();Path('cpu_checks.json').write_text(json.dumps(checks,indent=2)+'\n');print(json.dumps(checks,indent=2))
