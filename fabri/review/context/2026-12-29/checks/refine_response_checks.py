"""Refine exploratory response-model sensitivities before reporting findings."""
from pathlib import Path
import sys,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'evidence'
sys.path.insert(0,str(ROOT/'snapshot/python'))
import analysis as an
import prerecomb_estimates as pe

def save(name,obj):
    (OUT/name).write_text(json.dumps(obj,indent=2,default=lambda x:x.tolist()))

original=an._qs_profile;us,gs,a,old_f=original();hold=an.adiabatic_f_infinity()
# Preserve the jump at ignition: do not interpolate a long fictitious negative wing.
hx=np.r_[us[0],hold['x'][0]-1e-9,hold['x']];hp=np.r_[0.,0.,np.clip(hold['P'],0,None)]
hg=hp*2*an.ZETA_REF_2D/1e-8;hf=float(np.trapezoid(hg,hx)/np.pi)
variants={'original':(us,gs,a,old_f),
    'zero_noisy_wings':(us,np.where((us>=-.5)&(us<=1.5),gs,0),a,old_f),
    'hold_profile':(hx,hg,a,hf)}
sens=[]
try:
    for name,profile in variants.items():
        an._qs_profile=lambda profile=profile:profile
        f0=an.quasi_static_deposit(0,window=pe.WINDOW)['f']
        for D,R in ((.50,1.7),(1.13,3.1),(7.3,25.),(7.3,48.)):
            f=an.quasi_static_deposit(D,R/D,window=pe.WINDOW)['f']
            sens.append(dict(profile=name,D=D,shift=R,R_deposit=f/f0,f0=f0))
finally:an._qs_profile=original
save('profile_sensitivity_refined.json',sens);print('Profile check',sens,flush=True)

points=((.5,10.),(1.13,10.),(.5,25.),(1.13,25.),(.1,25.),(.1,50.))
rows=[]
for grid in ((2001,3001,1e6),an.QS_GRID,(7001,32001,1e8)):
    for D,R in points:
        ans=an.quasi_static_deposit(D,R/D,window=pe.WINDOW,grid=grid)
        rows.append(dict(grid=grid,D=D,shift=R,f=ans['f'],theta_peak=ans['theta_peak']))
    save('monotonicity_refinement.json',rows);print('Monotonicity grid',grid,rows[-6:],flush=True)

# Valid positive arguments exhibiting a failure of F_lower <= F in the general API.
# This is a model counterexample, not a cosmological point in the notebook.
counter=an.self_detuned_factor(20.,1e-3,1e-12,window=pe.WINDOW,grid=an.QS_GRID)
save('clipping_api_counterexample.json',dict(D0=20.,zeta0=1e-3,theta0=1e-12,
    result=counter,note='Not a sampled cosmological configuration. Tests the unconditional lower-limit claim.'))
print('Clipping counterexample',counter,flush=True)
