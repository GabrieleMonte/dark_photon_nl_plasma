from pathlib import Path
import numpy as np,json
p=Path('/work/inputs/controls');records=json.loads((p/'manifest.json').read_text());result={}
for rec in records:
 meta=rec['metadata'];z=np.load(p/(rec['label']+'.npz'))
 q=float(z['Q_in'][-1]);qlin=np.pi*float(meta['E_DP'])**2/(2*float(meta['wdot']))
 assert z['t'][-1]==float(meta['T_end'])
 assert np.all(np.diff(z['t'])>0)
 result[rec['label']]={'t_final':float(z['t'][-1]),'rows':len(z['t']),'Q_lin':qlin,'f':q/qlin,'final_relative_budget':float(abs(z['budget_err'][-1])/abs(q)),'dt':float(meta['dt']),'seed':int(meta['seed'])}
(p/'summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
