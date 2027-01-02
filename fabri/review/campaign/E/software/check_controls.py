"""Recheck the local historical products and E0 accounting without rerunning E0."""
from pathlib import Path
import json,hashlib,numpy as np
ROOT=Path(__file__).resolve().parents[1]
folder=ROOT/'inputs/controls';manifest=json.loads((folder/'manifest.json').read_text());out={}
for name,record in manifest.items():
    path=folder/record['local_file'];assert hashlib.sha256(path.read_bytes()).hexdigest()==record['sha256']
    with np.load(path,allow_pickle=False) as z:
        if name=='E0':
            q=z['Q_in'][-1];dt=.1
            identity=z['budget_err']-z['budget_res']-z['Q_num']-((z['U_grid']-z['U_grid'][0])-(z['U_int']-z['U_int'][0]))
            r={'Q_in':float(q),'old_residual_over_Q':float(z['budget_err'][-1]/q),
                'Q_num_over_Q':float(z['Q_num'][-1]/q),'new_final_residual_over_Q':float(z['budget_res'][-1]/q),
                'max_new_residual_over_Q':float(abs(z['budget_res']).max()/abs(q)),
                'max_heuristic_centered_residual_over_Q':float(abs(z['budget_res']+.5*dt**2*z['U_grid']).max()/abs(q)),
                'max_decomposition_defect':float(abs(identity).max())}
            assert r['max_decomposition_defect']<1e-12
            assert abs(r['new_final_residual_over_Q'])<1e-3 and r['max_heuristic_centered_residual_over_Q']<1e-3
        else:
            row=record['manifest_row'];qlin=np.pi*float(row['E_DP'])**2/(2*float(row['wdot']))
            assert len(z['t'])==int(row['n_rows']) and np.isfinite(z['Q_in']).all()
            r={'Q_in':float(z['Q_in'][-1]),'Q_lin':qlin,'f':float(z['Q_in'][-1]/qlin),
                'old_budget_over_Q':float(z['budget_err'][-1]/z['Q_in'][-1]),'rows':len(z['t']),
                'last_diagnostic_t':float(z['t'][-1]),'new_diagnostics_present':all(k in z for k in ('U_int','Q_grid','Q_num','budget_res'))}
        out[name]={'verified_sha256':record['sha256'],**r}
out['passed']=True
(ROOT/'qualification/control_checks.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
