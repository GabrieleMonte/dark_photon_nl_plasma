"""Scan R(s) s^2 for the corrected feedback, repository model against own implementation,
with the repository's clipped profile and with a core-only profile (noise wings set to 0)."""
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an
import prerecomb_estimates as pe
import qs_own

W = pe.WINDOW
us, gs, a, f_inf = an._qs_profile()
GRID = (2001, 3001, 1e8)

# core-only profile: keep the points that are significant, zero the rest
gs_core = np.where((us >= -0.5) & (us <= 1.5), gs, 0.0)
print('us      ', us)
print('gs      ', np.round(gs, 4))
print('gs_core ', np.round(gs_core, 4))
f0_repo = an.quasi_static_deposit(0.0, window=W, grid=GRID)['f']
f0_own = qs_own.deposit(0.0, 0.0, us, gs, a, f_inf, W)['f']
f0_core = qs_own.deposit(0.0, 0.0, us, gs_core, a, f_inf, W)['f']
print(f'f(0): repo {f0_repo:.4f}, own {f0_own:.4f}, own core-only {f0_core:.4f}')

# G6 validation points with both implementations (D = 7.18, zeta0 = 1.264e-3)
print('\nG6 points (D = 7.18): R_param, repo model f/f0, own f/f0, own core-only f/f0; runs 0.413 '
      '0.146 0.054')
for rel in (0.0, 0.0003416, 0.0017081, 0.0085405):
    sig = rel/1.264e-3
    r = an.quasi_static_deposit(7.18, sig, window=W, grid=GRID)['f']/f0_repo
    o = qs_own.deposit(7.18, sig, us, gs, a, f_inf, W)
    c = qs_own.deposit(7.18, sig, us, gs_core, a, f_inf, W)
    print(f'  R = {sig*7.18:6.2f}: repo {r:.3f}  own {o["f"]/f0_own:.3f} (D_real {o["D_real"]:.2f},'
          f' shift_real {sig*o["D_real"]:.2f})  core {c["f"]/f0_core:.3f} (D_real '
          f'{c["D_real"]:.2f}, shift_real {sig*c["D_real"]:.2f})')

m_per = pe.background(0.0)[2]*pe.hbar
for m in (1e-9, 1e-8, 1e-7, 6e-7):
    z = (m/m_per)**(2/3) - 1
    t = pe.compton_table(f=f_inf, zs=[z])
    D0, zeta0 = t['dT_over_T'][0], t['zeta_nl'][0]
    theta0 = pe.background(z)[1]/pe.me_c2
    sigma0 = 1.25*theta0/zeta0
    print(f'\nm = {m:.0e} eV, z = {z:.3e}: D0 = {D0:.3e}, sigma0 = {sigma0:.3g}, '
          f'R0 = {D0*sigma0:.3g}')
    print(f'{"s":>8s} {"D_param":>10s} {"sigma":>9s} | {"R s^2 repo":>11s} {"R s^2 own":>11s} '
          f'{"R s^2 core":>11s} | {"shift_real own":>14s} {"core":>8s}')
    for s in (1, 2, 4, 8, 16, 32, 64, 128, 256):
        D, sig = D0*s**(2 - 2*a), sigma0*s**(-2*a)
        try:
            r = an.quasi_static_deposit(D, sig, window=W, grid=GRID)['f']/f0_repo
        except RuntimeError as err:
            r = np.nan
        o = qs_own.deposit(D, sig, us, gs, a, f_inf, W)
        c = qs_own.deposit(D, sig, us, gs_core, a, f_inf, W)
        print(f'{s:8.0f} {D:10.3e} {sig:9.3g} | {r*s**2:11.3e} {o["f"]/f0_own*s**2:11.3e} '
              f'{c["f"]/f0_core*s**2:11.3e} | {sig*o["D_real"]:14.3g} {sig*c["D_real"]:8.3g}')
