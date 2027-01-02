from pathlib import Path
import json,numpy as np
ROOT=Path(__file__).resolve().parents[3];OUT=Path(__file__).resolve().parent
checks={};runtime={}
for p in sorted((ROOT/'Followups/2027-01-01_progression/runs').glob('*/attempt001/results/result.npz')):
 case=p.parents[2].name;folder=p.parent;cfg=json.loads((folder/'config.json').read_text());status=json.loads((folder/'status.json').read_text())
 preflight=json.loads((folder/'preflight.json').read_text());assert preflight['passed'] and all(preflight['checks'].values())
 with np.load(p,allow_pickle=False) as z:
  assert case==status['case_id']==cfg['case_id']
  assert abs(float(z['Q_in'][-1])-status['Q_in'])<1e-12
  assert abs(abs(float(z['budget_err'][-1]/z['Q_in'][-1]))-status['relative_budget_residual'])<1e-12
  assert float(z['t'][-1])==status['t_final']
  if cfg['adapter']=='D':
   a=cfg['reference_case'];assert (int(z['N']),float(z['L']),float(z['dt']),int(z['seed']))==(a[2],a[3],a[8],a[9].get('seed',0))
   assert abs(float(z['t'][-1])-a[7])<1e-8
  else:
   e=cfg['env'];assert (int(z['N']),float(z['L']),float(z['dt']),int(z['seed']),float(z['A_eff']))==(int(e['SL_N']),float(e['SL_L']),float(e['SL_DT']),int(e['SL_SEED']),float(e['SL_AEFF']))
   assert abs(float(z['c_core']+z['c_wing'])-status['c_total'])<1e-12
   assert str(z['stage2_end'])==status['stage2_end']=='reached' and status['turbulent_at_switch']
 checks[case]={'gpu_gate_passed':True,'metadata_matches_config':True,'status_recomputed':True,'completed_endpoint_or_stage':True}
 runtime[case]=json.loads((folder/'runtime.json').read_text())
assert len(checks)==5
(OUT/'latest_audit.json').write_text(json.dumps({'passed':True,'checks':checks,'runtime':runtime},indent=2)+'\n');print('All five returned cases pass metadata, GPU-gate, status-recomputation and endpoint/stage audits.')
