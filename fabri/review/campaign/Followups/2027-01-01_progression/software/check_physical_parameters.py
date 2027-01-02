"""Check A=10 derived physics and a bounded reference/restart test without heat/noise overrides."""
from pathlib import Path
import sys,json,tempfile,copy,shutil,math
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'software/L1'))
import run_staged,preflight
checks={};parameters=[]
with tempfile.TemporaryDirectory() as td:
 root=Path(td)
 for c in json.loads((ROOT/'planning/cases.json').read_text()):
  if c['adapter']!='L1':continue
  ns,_=run_staged.namespace(c,False,root/'config')
  base=copy.deepcopy(c);base.update(qualification=True,short_test_overrides=False);base['env']['SL_AEFF']='3.3'
  old,_=run_staged.namespace(base,False,root/'base')
  label=c['case_id']
  checks[label+'_kappa_scaling']=math.isclose(ns['KAPPA']/old['KAPPA'],(3.3/10)**2,rel_tol=1e-14)
  checks[label+'_capacity_scaling']=math.isclose(ns['HEAT_CAPACITY']/old['HEAT_CAPACITY'],(10/3.3)**2,rel_tol=1e-14)
  checks[label+'_shift_unchanged']=math.isclose(ns['REL_SHIFT'],old['REL_SHIFT'],rel_tol=1e-14)
  checks[label+'_stage_rules_unchanged']=all(ns[k]==old[k] for k in ('T1','T_CHUNK','T_CKPT','T_STALL','T_SMOOTH','T2_MAX','X_START','X_SW','X_END2','X_END3','THETA_TOL','Ws0','E_DP'))
  parameters.append({'case':label,**{k:ns[k] for k in ('A_EFF','KAPPA','HEAT_CAPACITY','REL_SHIFT','T1','T_EST','DIAG_EVERY')}})
  q=preflight.configuration(c,small=True);q['short_test_overrides']=False
  folder=root/label
  try:preflight.advance(q,folder,False,force=True)
  except SystemExit as e:assert e.code==85
  else:raise AssertionError('No forced checkpoint')
  shutil.rmtree(folder/'native');preflight.advance(q,folder,False)
  checks.update({label+'_physical_'+k:v for k,v in preflight.compare_reference(q,folder,False).items()})
assert all(checks.values()),checks
r={'passed':True,'checks':checks,'derived_parameters':parameters,'scope':'Small-grid shortened schedules with the actual derived heat capacity and original initial noise; not physical ignition qualification.'}
(ROOT/'qualification/physical_parameters.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
