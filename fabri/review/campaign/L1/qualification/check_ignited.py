"""Repeat Gab's late-igniting small-grid schedule against the exact-resume adapter."""
from pathlib import Path
import tempfile,json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'software'))
import run_staged,qualify_l1
import numpy as np
c={'case_id':'cpu_ignited','kind':'staged','qualification':True,'short_test_overrides':False,
   'checkpoint_wall_seconds':3600,'max_total_wall_seconds':1800,
   'env':{'SL_GPU':'0','SL_WDOT_FAST':'1e-7','SL_T_STALL':'2e4','SL_T_SMOOTH':'2e3',
          'SL_T_CKPT':'1e3','SL_T2_MAX':'1e5','SL_N':'32','SL_L':'128','SL_XSW':'0','SL_AEFF':'1','SL_DT':'2','SL_SEED':'0'}}
with tempfile.TemporaryDirectory() as td:
    root=Path(td);ref=root/'reference';ref.mkdir();full=root/'full';split=root/'split'
    ns=run_staged.reference(c,False,ref)
    run_staged.execute(c,False,full)
    qualify_l1.interrupted(c,False,split,'switch')
    qualify_l1.interrupted(c,False,split,'inside_stage2')
    qualify_l1.interrupted(c,False,split,'second_switch')
    run_staged.execute(c,False,split)
    status=json.loads((full/'status.json').read_text())
    checks={'reference_result_exact':qualify_l1.same_npz(ns['OUT'],full/'result.npz'),
        'reference_fields_exact':qualify_l1.same_npz(ref/'final.ckpt.npz',full/'final.ckpt.npz'),
        'restart_result_exact':qualify_l1.same_npz(full/'result.npz',split/'result.npz'),
        'restart_fields_exact':qualify_l1.same_npz(full/'final.ckpt.npz',split/'final.ckpt.npz'),
        'stage2_reached':status['stage2_end']=='reached',
        'late_ignition_detected':bool(np.max(ns['out']['Ws'])>ns['WS_LIT']),
        'quiet_switch_rejected':not status['turbulent_at_switch'] and status['scientific_acceptance']=='FAILED_PREPARATION_OR_STAGE2_END'}
    with np.load(full/'restart.npz') as z:keys=[k for k in z.files if k.startswith('ops_')]
    checks['operator_cache_exact']=qualify_l1.same_npz(full/'restart.npz',split/'restart.npz',keys)
    result={'passed':all(checks.values()),'checks':checks,'status':status,'config':c}
    Path('ignited_checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
    assert result['passed']
