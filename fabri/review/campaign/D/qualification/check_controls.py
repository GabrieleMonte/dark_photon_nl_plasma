"""Summarize verified historical controls with notebook 09's common unheated reference."""
from pathlib import Path
import numpy as np
import json
ROOT=Path(__file__).resolve().parents[1]
directory=ROOT/'inputs/controls'
manifest=json.loads((directory/'manifest.json').read_text());summary={}
for label,record in manifest.items():
    with np.load(directory/record['local_file'],allow_pickle=False) as z:
        row=record['manifest_row'];E=float(row['E_DP']);wdot=float(row['wdot']);Qlin=np.pi*E**2/(2*wdot)
        assert np.all(np.diff(z['t'])>0) and z['t'][-1]==float(row['T_end'])
        Q=float(z['Q_in'][-1]);r={'f':Q/Qlin,'Q_in':Q,'Q_lin':Qlin,'t_final':float(z['t'][-1]),'rows':len(z['t']),
            'relative_budget_residual':float(abs(z['budget_err'][-1])/abs(Q)),
            'dt':float(row['dt']),'N':int(row['N']),'L':float(row['L']),'seed':int(row['seed'])}
        if 'theta' in z:
            C=.025;res=C*(z['theta']-1)+z['Q_cool']-z['Q_loss']
            r.update(theta_peak=float(z['theta'].max()),Q_cool=float(z['Q_cool'][-1]),
                heat_closure_relative_to_final_loss=float(res[-1]/abs(z['Q_loss'][-1])))
        summary[label]=r
fref=np.mean([summary[label]['f'] for label in ('Zheat-ref','Zheat-ref-s1')])
for r in summary.values():r['f_over_common_fref']=r['f']/fref
result={'common_fref':float(fref),'definition':'Notebook 09 G6_REF: mean f of Zheat-ref and Zheat-ref-s1; common to all D0 comparisons.','controls':summary}
(directory/'summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
