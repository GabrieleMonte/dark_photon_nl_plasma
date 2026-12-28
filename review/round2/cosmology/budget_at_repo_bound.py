"""Fraction of the budget that the repository's own model deposits at the repository's quoted
bound eps = F_repo eps_lin, when the model is given the heating that this eps produces
(D_param = D0 s^(2-2a), sigma = sigma0 s^(-2a), s = F_repo/F0): R s^2 (= 1 at a true bound)."""
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an
import prerecomb_estimates as pe
import qs_own
import selfdetune_corrected as sc

a, f_inf, F0, W = sc.a, sc.f_inf, sc.F0, sc.W
GRID = (2001, 3001, 1e12)
f0 = an.quasi_static_deposit(0.0, window=W, grid=GRID)['f']
print(f'{"z":>8s} {"F_repo":>7s} {"s":>6s} {"D used":>9s} {"D consistent":>12s} | budget fraction '
      f'deposited: repo fn / own core-only / G6 runs')
for z in (1e5, 3e4, 1e4, 3e3, 1425.36):
    t = pe.compton_table(f=f_inf, zs=[z])
    D0, zeta0 = t['dT_over_T'][0], t['zeta_nl'][0]
    theta0 = pe.background(z)[1]/pe.me_c2
    sigma0 = 1.25*theta0/zeta0
    r = an.self_detuned_factor(D0, zeta0, theta0, window=W, grid=(2001, 3001, 1e8))
    s = r['F']/F0
    D, sig = D0*s**(2 - 2*a), sigma0*s**(-2*a)
    A = an.quasi_static_deposit(D, sig, window=W, grid=GRID)['f']/f0*s**2
    B = qs_own.deposit(D, sig, sc.us, sc.gs_core, a, f_inf, W)['f']/sc.f0_core*s**2
    C = sc.R_runs(D, sig)*s**2
    print(f'{z:8.4g} {r["F"]:7.2f} {s:6.2f} {r["D"]:9.3g} {D:12.3g} | {A:8.3f} / {B:8.3f} / '
          f'{C:8.3f}', flush=True)
