"""Exercise all three stage-end paths and mid-loop restarts at the new dt=0.25."""
from pathlib import Path
import sys,json,tempfile,shutil,gc
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'software/L1'))
import qualify_l1 as q,run_staged
checks={}
with tempfile.TemporaryDirectory() as td:
 root=Path(td)
 for end in ('quiet','cap','reached'):
  c=q.config(.25,16,end);c['env']['SL_AEFF']='30';ref=root/(end+'_ref');ref.mkdir();split=root/(end+'_split')
  ns=run_staged.reference(c,False,ref)
  q.interrupted(c,False,split,'switch')
  shutil.rmtree(split/'native')
  if end!='reached':q.interrupted(c,False,split,'inside_stage2')
  q.interrupted(c,False,split,'second_switch')
  shutil.rmtree(split/'native')
  run_staged.execute(c,False,split)
  checks[end+'_reference_result_exact']=q.same_npz(ns['OUT'],split/'result.npz')
  checks[end+'_reference_fields_exact']=q.same_npz(ref/'final.ckpt.npz',split/'final.ckpt.npz')
  status=json.loads((split/'status.json').read_text())
  checks[end+'_expected_stage_end']=status['stage2_end']==end
  if end in ('quiet','cap'):checks[end+'_scientific_failure_flagged']=status['scientific_acceptance']=='FAILED_PREPARATION_OR_STAGE2_END'
  del ns;gc.collect()
assert all(checks.values()),checks
(ROOT/'qualification/stage_restarts.json').write_text(json.dumps({'passed':True,'checks':checks},indent=2)+'\n')
print(json.dumps(checks,indent=2))
