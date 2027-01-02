"""Reproduce the failed D1 mode with the unchanged solver on a spectrally matched small grid."""
from pathlib import Path
import sys,json,numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'software/D'),str(ROOT/'software/D/reference/python')]
from zakharov import HeatedZakharov
from ion_stability import mode_check,theta_limit,ensure_stable_temperature
# The small grid's highest retained diagonal mode has exactly the D1 wavenumber.
# This tests the actual RK4 implementation without allocating N=3584 on a login node.
N=32;L=7168.*(N//3)/(3584//3)
rows=[];checks={}
for theta in (372.9745289945767,400.):
    for dt in (2.,1.,.5):
        m=HeatedZakharov(2,N,L,0.,use_gpu=False)
        r=mode_check(m,theta,dt);rows.append(r)
        checks[f'mode_theta{theta:g}_dt{dt:g}_matches_RK4']=r['relative_error']<1e-10
        checks[f'mode_theta{theta:g}_dt{dt:g}_stability']=(r['one_step_amplification']>1) if dt==2 else (r['one_step_amplification']<1)
        del m
m=HeatedZakharov(2,N,L,0.,use_gpu=False)
limit=theta_limit(m,1.)
m._set_theta(.79*limit);ensure_stable_temperature(m,limit)
checks['guard_allows_below_margin']=True
m._set_theta(.81*limit)
try:ensure_stable_temperature(m,limit)
except FloatingPointError:checks['guard_rejects_above_margin']=True
else:checks['guard_rejects_above_margin']=False
# The cached operator temperature matters even if the current scalar has cooled.
m.theta=1.
try:ensure_stable_temperature(m,limit)
except FloatingPointError:checks['guard_checks_cached_operator_temperature']=True
else:checks['guard_checks_cached_operator_temperature']=False
assert all(checks.values()),checks
review=ROOT.parents[1]/'Progress_Reviews/2026-12-30_held_job_review'
with np.load(review/'D1_partial_history.npz') as z:
    hit=np.flatnonzero(z['theta']>limit/4)
    history={'theta_peak':float(z['theta'].max()),'first_saved_time_above_dt2_limit':float(z['t'][hit[0]]) if len(hit) else None,
        'saved_rows_above_limit':len(hit),'rows':len(z['t'])}
r={'passed':True,'checks':checks,'matched_small_grid':{'N':N,'L':L},
   'production_grid':{'N':3584,'L':7168.,'max_retained_index':1194},
   'theta_limits':{'dt2':limit/4,'dt1':limit,'dt0.5':4*limit},'mode_tests':rows,'failed_history':history,
   'scope':'Frozen-temperature linear ion stability, necessary but not sufficient for nonlinear accuracy. Actual full-grid GPU mode and resource tests gate production.'}
(ROOT/'qualification/ion_stability.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps(r,indent=2))
