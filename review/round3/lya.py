import sys, numpy as np
from scipy.optimize import brentq
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import os; os.chdir('/global/u1/g/gab97/entity/dark_photon_nl_plasma/notebooks')
import analysis as an, prerecomb_estimates as pe
print('pe.H0', pe.H0, 'ZETA_EXP', pe.ZETA_EXP, 'ZETA_1E4', pe.ZETA_1E4)
scan = an.detune_profile(2); hot = scan['hot']
def prof(x_on=-0.58, x_core=2.0):
    xs = np.linspace(hot['x'][0], hot['x'][-1], 4001)
    gs = np.interp(xs, hot['x'], np.clip(hot['P'], 0, None))*2*scan['zeta_ref']/scan['E_DP']**2
    if x_on is not None: gs[xs < x_on] = 0
    if x_core is not None: gs[xs > x_core] = 0
    return xs, gs
def c(R, xs, gs): return float(np.trapezoid((R*gs/np.pi)/(1+R*gs/np.pi), xs))
core = prof(); wing = prof(x_core=None); qs = an._qs_profile()
qsx, qsg = np.linspace(qs[0][0], qs[0][-1], 8001), None
qsg = np.interp(qsx, qs[0], qs[1])
print('x range', hot['x'][0], hot['x'][-1], 'gmax core', core[1].max())
for R in (30, 100, 300, 1000, 3000):
    print(f'R={R}: c core {c(R,*core):.2f}  hot+wing {c(R,*wing):.2f}  qs_profile {c(R,qsx,qsg):.2f}')
p = 0.709
for Rl in (20.1, 20.25, 20.4):
    for cc in (2.26, 2.30, 2.34, 1.9):
        print(f'R_lin {Rl} c {cc}: F = {(Rl/cc)**(1/p):.2f}  R_b = {Rl*(Rl/cc)**((2-p)/p):.0f}')
# self-consistent bound with each profile
def bound(Rl, prof_, p=0.709):
    h = lambda lF: np.log10(c(Rl*10**((2-p)*lF), *prof_)/(Rl*10**((2-p)*lF))) + 2*lF
    return 10**brentq(h, 0, 3)
for name, pr in (('core', core), ('hot+wing', wing), ('qs', (qsx, qsg))):
    F = bound(20.25, pr); print(f'self-consistent F ({name}) = {F:.2f}, R_b = {20.25*F**1.291:.0f}, c(R_b) = {c(20.25*F**1.291,*pr):.2f}')
# A_eff
gmax = core[1].max()
for A, R in ((12.6, 30), (362*21.6**0.709, 1000), (362*45**0.709, 20.25*45**1.291)):
    print(f'A={A:.0f} R={R:.0f}: A_eff = {A*(1+R*gmax/np.pi)**-0.5:.1f}')
# narrowing
for d in (0.7, 0.95):
    eff = ((1+d)**1.354 - 1)/1.354
    print(f'dT/T0={d}: int (T/T0)^a dT / dT = {eff/d:.3f} -> weakening x {(eff/d)**(1/p):.3f}; endpoint ratio {(1+d)**0.354:.3f}->{(1+d)**(0.354/p):.3f}')
print('dT_e per electron [eV] = ', 1/(1.5*0.82), ' / T_IGM 0.86 =', 1/(1.5*0.82)/0.86)
