"""
Checks behind review finding 1: self-detuning with accumulated heat (the Lyman-alpha case).

Workflow:
  1. Inputs. The linear bound for 1 eV per baryon against the McDermott & Witte curve; Compton
     and adiabatic cooling times against the crossing time at z = 2-6.
  2. Quasi-static model. With accumulated heat the effective detuning is monotonic,
         d Delta_eff/dt = wdot (1 + R g/pi),   g = 2 zeta0 P/E_DP^2,
     so f(R) = (1/pi) int g/(1 + R g/pi) dx on the measured 2D line profile g(x), with R the
     shift of the full linear deposit over the linewidth. The bound follows from
     f(R(eps)) eps^2 = eps_lin^2 with R ~ eps^(2 - p).
  3. Runs. f of the accumulated-heat sweeps (run_accumulated_shift.py, review/out/acc_*.npz)
     against the model and against the unshifted references.
  4. Entity. The kinetic pair lzT3/lzT4 (T0 = 1e-3 and 1e-4) against the same model.

Units: n [cm^-3], T [eV], rates [1/s]; x = Delta/zeta0; energies [W_*] in section 3.
Output: tables on stdout.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

import analysis as an
import prerecomb_estimates as pe


# ---- configuration --------------------------------------------------
_Mpc_in_km_ = 3.0856775814e19        # km/Mpc
_me_c2_ = 510998.95                  # eV
_sigma_T_ = 6.6524587e-25            # cm^2
_c_ = 2.99792458e10                  # cm/s

H0_true = 100*pe.h/_Mpc_in_km_       # [1/s] (the module's H0 is low by 1.52, finding 2)
BUDGET_LYA = 1.0                     # eV per baryon
T_IGM = 0.86                         # eV (1e4 K)
X_E = 0.82                           # n_e/n_b, H and He singly ionised
X_ON = -0.58                         # ignition of a slow sweep [zeta_ref] (ZA40)
X_CORE = 2.0                         # hot power is within one block error of zero beyond it
RS = (1.0, 3.0, 9.0, 30.0)           # shifts of the runs
OUT_DIR = ROOT / 'review' / 'out'
LIT_MW = ROOT / 'data' / 'literature' / 'Cosmology_Witte_homogeneous.txt'
# References of the accumulated-heat runs: point -> unshifted sweeps of the manifest
REFERENCES = {'Zh': ('Zh', 'Zh-s1', 'Zh-s2'), 'Zw3e-5': ('Zw3e-5-A6', 'Zw3e-5-A6-s1')}


# ---- line profile and model ------------------------------------------
def line_profile(x_max=X_CORE, n=4001):
    """g(x) = 2 zeta_ref P/E^2 of the 2D scan as a sweep meets it: zero below the ignition
    point X_ON, the turbulent (hot) branch above it, clipped at zero; linear interpolation.
    Points beyond x_max are set to zero (None keeps the clipped noise of the far wing, which
    a strong shift does not suppress and which then dominates the model)."""
    scan = an.detune_profile(2)
    hot = scan['hot']
    xs = np.linspace(hot['x'][0], hot['x'][-1], n)
    gs = np.interp(xs, hot['x'], np.clip(hot['P'], 0, None))*2*scan['zeta_ref']/scan['E_DP']**2
    gs[xs < X_ON] = 0.0
    if x_max is not None:
        gs[xs > x_max] = 0.0
    return xs, gs


def f_accumulated(R, xs, gs):
    """Deposit fraction of the quasi-static accumulated-heat model at shift ratio R."""
    return float(np.trapezoid(gs/(1 + R*gs/np.pi), xs)/np.pi)


xs, gs = line_profile()
xs_wing, gs_wing = line_profile(x_max=None)
f0, f0_wing = f_accumulated(0.0, xs, gs), f_accumulated(0.0, xs_wing, gs_wing)
span = float(np.ptp(xs[gs > 0.05*gs.max()]))
print(f'line profile (core, x <= {X_CORE}): f(0) = {f0:.3f}, peak g = {gs.max():.2f}, span '
      f'above 5% of the peak = {span:.2f} zeta_ref; with the clipped far wing f(0) = '
      f'{f0_wing:.3f}')
print(f'{"R":>5s} {"f(R)":>7s} {"f/f(0)":>7s} {"with wing":>9s} {"span/R":>7s} '
      f'{"sweep speed-up at peak":>23s}')
for R in (0.3, 1, 3, 9, 30, 100):
    print(f'{R:5.1f} {f_accumulated(R, xs, gs):7.3f} {f_accumulated(R, xs, gs)/f0:7.3f} '
          f'{f_accumulated(R, xs_wing, gs_wing)/f0_wing:9.3f} {span/R:7.3f} '
          f'{1 + R*gs.max()/np.pi:23.1f}')


# ---- 1. inputs at z = 2-6 ----------------------------------------------
lit = np.loadtxt(LIT_MW, comments='#')
p = pe.ZETA_EXP
print('\n--- Lyman-alpha regime ---')
print(f'{"z":>3s} {"m [eV]":>9s} {"eps_lin":>9s} {"MW curve":>9s} {"R_lin":>6s} '
      f'{"t_cross/t_H":>11s} {"t_Compton/t_H":>13s} {"eps_sd/eps_lin":>14s} {"f at bound":>10s} '
      f'{"R at bound":>10s} {"with wing":>9s}')
for z in (2.0, 4.0, 6.0):
    n_b = pe.nb0*(1 + z)**3
    n_e = X_E*n_b
    H = H0_true*np.sqrt(pe.Om_rad*(1 + z)**4 + pe.Om_m*(1 + z)**3 + 1 - pe.Om_m)
    omega_p = 5.64e4*np.sqrt(n_e)
    rho_DM = pe.Om_c_h2*pe.rho_c0_h2*(1 + z)**3
    rho_gam = pe.rho_gam0*(1 + z)**4
    wdot = 1.5*H/omega_p
    m_A = omega_p*pe.hbar

    eps_lin = np.sqrt(BUDGET_LYA*n_b*3*H/(np.pi*rho_DM*omega_p))        # Q_lin = budget
    eps_MW = 10**np.interp(np.log10(m_A), np.log10(lit[:, 0]), np.log10(lit[:, 1]))
    zeta = pe.ZETA_1E4*(eps_lin*np.sqrt(2*rho_DM/(n_e*T_IGM))/1e-4)**p
    dT = BUDGET_LYA/(1.5*(1 + X_E))                                     # eV per particle
    R_lin = 1.25*dT/_me_c2_/zeta

    t_cross = span*zeta/(wdot*omega_p)                                  # [s], unshifted
    nu_C = 4*_sigma_T_*_c_*rho_gam/(3*_me_c2_)
    t_Compton = (1 + X_E)/X_E/(2*nu_C)                                  # gas, through electrons

    # bound: f(R) eps^2 = eps_lin^2, R = R_lin (eps/eps_lin)^(2 - p)
    def bound(profile):
        """eps/eps_lin at which f(R) Q_lin meets the budget, on a line profile (xs, gs)."""
        def excess(log_s):
            s = 10**log_s
            return np.log10(f_accumulated(R_lin*s**(2 - p), *profile)*s**2)

        if excess(0.0)*excess(3.0) > 0:
            raise RuntimeError(f'z = {z}: the bound is not bracketed by 1..1e3 eps_lin')
        return 10**brentq(excess, 0.0, 3.0)

    s_bound, s_wing = bound((xs, gs)), bound((xs_wing, gs_wing))
    R_bound = R_lin*s_bound**(2 - p)
    print(f'{z:3.0f} {m_A:9.2e} {eps_lin:9.2e} {eps_MW:9.2e} {R_lin:6.1f} {t_cross*H:11.1e} '
          f'{t_Compton*H:13.1f} {s_bound:14.1f} {f_accumulated(R_bound, xs, gs):10.4f} '
          f'{R_bound:10.0f} {s_wing:9.1f}')
print(f'without the shift the bound is f(0)^-1/2 = {f0**-0.5:.2f} eps_lin')


# ---- 3. the accumulated-heat runs --------------------------------------
files = sorted(OUT_DIR.glob('acc_*.npz'))
if files:
    print('\n--- accumulated-heat sweeps ---')
    print(f'{"run":26s} {"A":>5s} {"R":>4s} {"f":>6s} {"f/f_ref":>8s} {"model":>6s} '
          f'{"shift_end":>9s} {"theta-1":>8s} {"maxW0/Qlin":>10s} {"budget":>8s}')
    refs = {point: np.mean([an.deposit_fraction(label) for label in labels])
            for point, labels in REFERENCES.items()}
    for path in files:
        with np.load(path) as data:
            point, R = str(data['point']), float(data['R'])
            Q_lin, zeta0 = float(data['Q_lin']), float(data['zeta0'])
            f = data['Q_in'][-1]/Q_lin
            theta_end = data['theta'][-1]
            shift_end = float(data['rel_shift'])*(theta_end - 1)/zeta0
            peak = data['W0'].max()/Q_lin
            budget = data['budget_err'][-1]/data['Q_in'][-1]
            A = zeta0/np.sqrt(float(data['wdot']))
        if point not in refs:
            same = [q for q in files if f'acc_{point}_R0_' in q.name]
            if same:
                with np.load(same[0]) as ref:
                    refs[point] = ref['Q_in'][-1]/float(ref['Q_lin'])
        f_ref = refs.get(point, np.nan)
        model = f_accumulated(R, xs, gs)/f0
        print(f'{path.stem:26s} {A:5.1f} {R:4.0f} {f:6.3f} {f/f_ref:8.3f} {model:6.3f} '
              f'{shift_end:9.2f} {theta_end - 1:8.4f} {peak:10.3f} {budget:8.1e}')
    print('references (unshifted f): ' + ', '.join(f'{k} {v:.3f}' for k, v in refs.items()))


# ---- 4. Entity pair ------------------------------------------------------
# 1V: the longitudinal response carries <gamma^-3>, so omega_p,eff = omega_p (1 - (3/2) K),
# K the kinetic energy per electron [m_e c^2] (notebook 10 uses (5/4) dT with dT = 2 dK, the
# coefficient of an isotropic 3V plasma, which is 5/3 larger).
ZETA_3E3 = an.linewidth('Zo-fixed')                # strongest fixed run, E_DP = 3e-3
print('\n--- Entity, v_q/v_th = 0.1, literal ramp ---')
for name in ('lzT4', 'lzT3'):
    run = an.load_entity(name)
    zeta = ZETA_3E3*(run['v']/3e-3)**p             # extrapolated [omega_p]
    f = run['deposit'][-1]/run['Q_lin']
    R_run = 1.5*run['Q_lin']/zeta                  # all of Q_lin in the electrons
    shift_end = 1.5*run['dKE_e'][-1]/zeta
    print(f'{name}: T0 = {run["T0"]:.0e}, A = {zeta/np.sqrt(run["wdot"]):.1f}, f = {f:.3f}, '
          f'R = {R_run:.2f}, model f/f(0) = {f_accumulated(R_run, xs, gs)/f0:.3f}, '
          f'final shift = {shift_end:.2f} zeta')
