"""
IGM (z = 2-6) at the bound rescaled with Q = f Q_lin and a budget of 1 eV per baryon: drive,
linewidth, adiabaticity, and the heating-induced relativistic shift over the linewidth, with
the repository's own background and self-detuning model.
"""
import sys

import numpy as np

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an
import prerecomb_estimates as pe

T_IGM = 0.86                   # [eV], 1e4 K
BUDGET = 1.0                   # [eV per baryon]
f_inf = an.f_infinity(2)[0]
fit = an.zeta_power_law()

for z in (2.0, 4.0, 6.0):
    n_e, _, w_p, H, rho_DM, _, _ = pe.background(z)
    wdot = 1.5*H/w_p
    nu_ei = 2.91e-6*n_e*25.0*T_IGM**-1.5
    eps = np.sqrt(2*wdot*n_e*BUDGET/(np.pi*f_inf*rho_DM))
    E_DP = np.sqrt(2*eps**2*rho_DM/(n_e*T_IGM))
    zeta = fit['amplitude']*E_DP**fit['exponent']
    A = zeta/np.sqrt(wdot)
    t_line = 2.4*zeta/wdot/w_p                                  # [s]
    t_eq = 1/(nu_ei*2/1836)                                     # e-i energy exchange [s]
    theta0 = T_IGM/pe.me_c2
    f_drive = 0.563*(E_DP/1e-6)**0.044
    print(f'\nz={z:.0f}: m={w_p*pe.hbar:.2e} eV wdot={wdot:.2e} eps(f Q_lin = 1 eV/b)={eps:.2e} '
          f'E_DP={E_DP:.2e} zeta={zeta:.2e} A={A:.0f}')
    print(f'  nu_ei/w_p={nu_ei/w_p:.1e}; crossing {t_line:.1e} s; e-i equilibration {t_eq:.1e} s; '
          f'f from the fitted decline E^0.044: {f_drive:.2f}')
    for share, dT in (('e and ions share', (2/3)*BUDGET/2), ('electrons only', (2/3)*BUDGET)):
        D0 = dT/T_IGM
        R0 = 1.25*theta0*D0/zeta
        sc = an.self_detuned_factor(D0, zeta, theta0, window=pe.WINDOW)
        print(f'  {share}: dT/T={D0:.2f} shift/linewidth (no feedback)={R0:.1f}; self-consistent '
              f'eps/eps_lin={sc["F"]:.2f} (f={sc["f"]:.3f}), shift/linewidth at the bound='
              f'{sc["shift_over_width"]:.1f}')
