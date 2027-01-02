"""Check the D3 spectral boundary and guard on the unchanged reference update."""
from pathlib import Path
import sys,json,numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'software/D'),str(ROOT/'software/D/reference/python')]
from zakharov import HeatedZakharov
from ion_stability import mode_check,theta_limit,ensure_stable_temperature
case=next(c for c in json.loads((ROOT/'planning/cases.json').read_text()) if c['adapter']=='D')
a=case['reference_case'];N,L=a[2:4]
k=2*np.pi*np.fft.fftfreq(N,d=L/N)
j=int(np.flatnonzero(abs(k[:N//2])<=(2/3)*(np.pi*N/L))[-1])
small_N=32;small_L=L*(small_N//3)/j
rows=[];checks={}
for theta in (100.,400.):
 for dt in (2.,1.,.5,.25):
  m=HeatedZakharov(2,small_N,small_L,0.,use_gpu=False)
  r=mode_check(m,theta,dt);rows.append(r)
  checks[f'theta{theta:g}_dt{dt:g}_RK4_match']=r['relative_error']<1e-10
  checks[f'theta{theta:g}_dt{dt:g}_stability']=(r['one_step_amplification']>1) if theta==400 and dt==2 else (r['one_step_amplification']<1)
m=HeatedZakharov(2,small_N,small_L,0.,use_gpu=False);limit=theta_limit(m,a[8])
m._set_theta(.79*limit);ensure_stable_temperature(m,limit)
checks['guard_allows_below_margin']=True
m._set_theta(.81*limit)
try:ensure_stable_temperature(m,limit)
except FloatingPointError:checks['guard_rejects_above_margin']=True
else:checks['guard_rejects_above_margin']=False
m.theta=1.
try:ensure_stable_temperature(m,limit)
except FloatingPointError:checks['guard_checks_cached_operator']=True
else:checks['guard_checks_cached_operator']=False
assert all(checks.values()),checks
r={'passed':True,'checks':checks,'production_grid':{'N':N,'L':L,'max_positive_retained_index':j},
 'matched_test_grid':{'N':small_N,'L':small_L},'production_dt':a[8],'production_theta_limit':limit,'guard_temperature':.8*limit,'mode_tests':rows,
 'scope':'Frozen-temperature linear ion stability only; nonlinear accuracy and final budget remain separate.'}
(ROOT/'qualification/ion_stability.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps(r,indent=2))
