"""Bounded manufactured single-mode damping test of the unchanged reference solver."""
from pathlib import Path
import sys,json,numpy as np
ROOT=Path(__file__).resolve().parents[3];OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'Followups/2026-12-31_accuracy/software/D/reference/python'))
from zakharov import HeatedZakharov
# Match a retained D3 axial wave number exactly, without allocating the large grid.
N=16;L=3072./23;theta0=85.;Winit=.01;T=20.
def solve(dt,heated):
 m=HeatedZakharov(2,N,L,0.,use_gpu=False,heat_capacity=.012 if heated else np.inf,relax_rate=2e-4 if heated else 0.,theta_tol=1e-4)
 m._set_theta(theta0);m.E_hat[0,1,0]=np.sqrt(Winit)
 p0=float(m._powers()[1]);gamma=float(m.Gamma_k[1,0]);d=m.run(T,dt,diag_every=1)
 w=float(d['W0'][-1]+d['Ws'][-1]);ql=float(d['Q_loss'][-1]);budget=float(d['budget_err'][-1])
 out={'dt':dt,'theta_final':m.theta,'W_final':w,'Q_loss':ql,'budget_over_initial_energy':budget/Winit,'Gamma_initial':gamma}
 if heated:
  heat=.012*(m.theta-theta0)+m.Q_cool-ql
  out['heat_closure']=heat;out['heat_closure_telescoping_prediction']=.5*dt*(p0-float(d['P_loss'][-1]))
  assert abs(heat-out['heat_closure_telescoping_prediction'])<1e-12
 else:
  exactw=Winit*np.exp(-2*gamma*T);exactq=Winit-exactw;x=gamma*dt
  predicted=exactq*(x/np.tanh(x)-1)/Winit
  out.update(exact_W_final=exactw,analytic_budget_fraction=predicted)
  assert abs(w-exactw)<1e-14 and abs(budget/Winit-predicted)<1e-11
 return out
rows={str(heated):[solve(dt,heated) for dt in (2.,1.,.5,.25,.0625,.015625)] for heated in (False,True)}
r={'passed':True,'test_grid':{'N':N,'L':L,'theta_initial':theta0,'mode_D3_index':23,'T':T,'initial_wave_energy':Winit},'runs':rows,
 'scope':'Manufactured zero-drive single-mode test, not a measurement of the cause/fraction of production error. No solver code or production ledger changed.',
 'identity':'C*(theta-theta_initial)+Q_cool-Q_loss = dt/2*(P_loss_initial-P_loss_final) for this constant-dt Euler-heat/trapezoid-loss bookkeeping.'}
(OUT/'accounting_probe.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
