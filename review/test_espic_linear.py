"""
Linear Landau-Zener test of the swept drive and the work diagnostic in python/espic.py.

A uniform plasma driven at k = 0 responds linearly until the modulational instability grows,
so a sweep fast enough to finish before that must deposit what the exact linear oscillator
    E0'' + (1 + mu) E0 = -(1 + mu) E_DP cos(phi(t)),   P_in = -2 E_DP cos(phi) E0'
deposits (integrated here with solve_ivp), independently of the particle noise up to a cross
term ~ 2 (Q_lin/N_part)^(1/2). The window (+-0.2 omega_pe) is too wide for the rotating-wave
(Fresnel) value, which is printed for reference only. This tests the leapfrog resonance
frequency Omega_res, the drive phase, P_in and Q_in, and the uniform-mode energy W0.

Units: x [lambda_De], t [1/omega_pe], energies [W_*], wdot [omega_pe^2].
Output: one line per case on stdout; raises RuntimeError if a case fails.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import fresnel

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

from espic import ESPIC2D, me_over_mp


# ---- configuration --------------------------------------------------
N, L, PPC = 64, 64.0, 1024            # 4.2e6 particles per species
E_DP, WDOT, X = 3e-3, 1e-3, 0.2       # drive, sweep rate, half window [omega_pe]
DTS = (0.1, 0.2)                      # [1/omega_pe]
SEED = 0
TOL = 0.02                            # relative, covers the noise cross term


def fresnel_fraction(wdot, X_lo, X_hi):
    """W0(end)/Q_lin of an undamped linear sweep from detuning X_lo to X_hi [omega_p]."""
    scale = np.sqrt(1/(np.pi*wdot))
    S_hi, C_hi = fresnel(X_hi*scale)
    S_lo, C_lo = fresnel(X_lo*scale)
    return 0.5*((C_hi - C_lo)**2 + (S_hi - S_lo)**2)


def oscillator_fraction(E_DP, wdot, X, mu=me_over_mp):
    """Q_in/Q_lin of the exact linear k = 0 oscillator swept from -X to +X [omega_pe], averaged
    over the last plasma period."""
    Omega = np.sqrt(1 + mu)
    t_cross, t_end = X/wdot, 2*X/wdot

    def rhs(t, y):
        E0, u_e, u_i, Q = y
        E_ext = E_DP*np.cos(Omega*t + 0.5*wdot*((t - t_cross)**2 - t_cross**2))
        return [u_e - u_i, -(E0 + E_ext), mu*(E0 + E_ext), 2*E_ext*(u_i - u_e)]

    sol = solve_ivp(rhs, (0, t_end), [0, 0, 0, 0], rtol=1e-10, atol=1e-14, dense_output=True)
    if not sol.success:
        raise RuntimeError(f'reference oscillator failed: {sol.message}')
    ts = np.linspace(t_end - 2*np.pi, t_end, 400)
    return sol.sol(ts)[3].mean()/(np.pi*E_DP**2/(2*wdot))


# ---- runs -------------------------------------------------------------
Q_lin = np.pi*E_DP**2/(2*WDOT)
f_th = oscillator_fraction(E_DP, WDOT, X)
noise = 2*np.sqrt(1/(Q_lin*N*N*PPC))
print(f'Q_lin = {Q_lin:.4e} W_*, exact oscillator {f_th:.4f} (rotating-wave Fresnel value '
      f'{fresnel_fraction(WDOT, -X, X):.4f}), noise cross term ~{noise:.1%}')

n_fail = 0
for dt in DTS:
    model = ESPIC2D(N, L, PPC, E_DP, wdot=WDOT, t_cross=X/WDOT, dt=dt, seed=SEED)
    out = model.run(2*X/WDOT, diag_every=1)
    Q_in, W0 = np.array(out['Q_in']), np.array(out['W0'])
    U_grid, K_e = np.array(out['U_grid']), np.array(out['K_e'])
    n_avg = int(round(2*np.pi/dt))                       # one plasma period
    f_Q = Q_in[-n_avg:].mean()/Q_lin
    f_W0 = (W0[-n_avg:].mean() - W0[:n_avg].mean())/Q_lin
    ok = abs(f_Q/f_th - 1) < TOL and abs(f_W0/f_th - 1) < TOL
    n_fail += not ok
    print(f'  [{"PASS" if ok else "FAIL"}] dt = {dt}: Q_in/Q_lin = {f_Q:.4f}, '
          f'W0 gain/Q_lin = {f_W0:.4f}, oscillator {f_th:.4f}; U_grid {U_grid[0]:.2e} -> '
          f'{U_grid[-1]:.2e}, K_e {K_e[0]:.4f} -> {K_e[-1]:.4f}, '
          f'budget_err/Q_in = {out["budget_err"][-1]/Q_in[-1]:+.1e}', flush=True)

if n_fail:
    raise RuntimeError(f'{n_fail} case(s) outside {TOL:.0%} of the linear oscillator')
