"""
Plasma numbers of the pre-recombination crossing at the budget-saturating drive, from the
repository's own background (prerecomb_estimates.py), plus the scales the Zakharov model omits.
Units: cgs/eV as in the module; Zakharov units (lambda_De, 1/omega_p, W_* = n T/2) where stated.
"""
import sys

import numpy as np

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import prerecomb_estimates as pe

me_c2 = 5.11e5                 # [eV]
mu = 1/1836.15
beta2_fluid, beta2_kin = 4.0, 2.0     # 1 + 3 Ti/Te (fluid ions), 1 + Ti/Te (isothermal ions)
c = 2.998e10

swept = pe.swept_table()
comp = pe.compton_table()

print('z, m[eV], eps, E_DP, zeta, A, W0')
for i, z in enumerate(swept['z']):
    n_e, T_e, w_p, H, rho_DM, rho_gam, nu_ei = pe.background(z)
    E, zeta, A, W0 = swept['E_DP'][i], swept['zeta_nl'][i], swept['A_nl'][i], swept['W0_nl'][i]
    wdot = swept['sqrt_wdot'][i]**2
    lamD = 743*np.sqrt(T_e/n_e)                       # [cm]
    N_D = n_e*lamD**3
    vth_c = np.sqrt(T_e/me_c2)

    # collisions and Compton
    nuC = 4*pe.sigT*pe.c*rho_gam/(3*pe.me_c2)         # drag on electrons [1/s]
    t_line = 2.4*zeta/wdot                            # [1/omega_p]
    gam_coll = nu_ei/(2*w_p)                          # Langmuir damping [omega_p]
    gam_drag = nuC/(2*w_p)

    # modulational instability of the turbulent pump, static ions
    g_MI = W0/(8*beta2_fluid)
    k_L = np.sqrt(W0/(12*beta2_fluid))
    k_T = np.sqrt(W0/(4*beta2_fluid))*vth_c           # transverse sidebands: c^2 k^2/2 = W0/8b2
    sub = g_MI/(k_L*np.sqrt(mu*beta2_fluid))
    D_on = (E**2/(16*beta2_fluid))**(1/3)

    # thermal Langmuir noise, k < 0.25: W/nT = k^3/(6 pi^2 N_D); per mode in L^3 box: 2/(N_D L^3)
    W_th = 0.25**3/(6*np.pi**2*N_D)*2                 # in W_*

    # heating and relativistic shift at the budget (their estimate, electrons only)
    dT = comp['dT_over_T'][i]                         # Delta T/T, deposit spread over 2.4 zeta
    shift = 1.25*dT*T_e/me_c2

    # magnetic field with omega_c^2/(2 omega_p^2) = zeta; comoving value
    B = np.sqrt(2*zeta)*w_p/1.76e7
    # dark-matter wavenumber k = m v/hbar for v = 1e-3 c/(1+z)*(1+z_eq~3400) capped: use v
    # = 1e-3 c today-virial as a hard upper bound
    k_dm = (w_p/c)*1e-3*lamD

    print(f'\nz={z:.0e} m={swept["m"][i]:.2e} eV  eps={swept["eps_f"][i]:.2e} E_DP={E:.2e} '
          f'zeta={zeta:.2e} A={A:.2e} W0={W0:.2e} (W0/nT={W0/2:.1e})')
    print(f'  n_e={n_e:.2e} T={T_e:.3g} eV lamD={lamD:.3g} cm N_D={N_D:.2e} vth/c={vth_c:.2e} '
          f'wdot={wdot:.2e}')
    print(f'  nu_ei/w_p={nu_ei/w_p:.2e} gam_coll/zeta={gam_coll/zeta:.2e} '
          f'gam_drag/zeta={gam_drag/zeta:.2e} nuC/nu_ei={nuC/nu_ei:.2e}')
    print(f'  t_line={t_line:.2e}/w_p = {t_line/w_p:.2e} s; nu_ei t_line={nu_ei*t_line/w_p:.2e}; '
          f'nu_ei/sqrt(wdot)={nu_ei/w_p/np.sqrt(wdot):.1f} (collisions per linear LZ time)')
    print(f'  MI: growth={g_MI:.2e} (x{g_MI/gam_coll:.0f} coll. damping) k_L={k_L:.2e} '
          f'lam_L={2*np.pi/k_L:.0f} lamD; subsonic ratio g/(k cs)={sub:.2f}; '
          f'k mfp={k_L*w_p/nu_ei:.1e}')
    print(f'  EM sidebands: same growth {g_MI:.2e}, k_T={k_T:.2e} lam_T={2*np.pi/k_T:.2e} lamD '
          f'= {2*np.pi/k_T/4096:.0f} x (4096 box); k_T/k_L={k_T/k_L:.1e}')
    print(f'  OTSI onset Delta_on=-{D_on:.2e} = -{D_on/zeta:.2f} zeta (fluid ions), '
          f'-{(E**2/(16*beta2_kin))**(1/3)/zeta:.2f} zeta (isothermal ions)')
    print(f'  thermal Langmuir noise k<0.25: W/W*={W_th:.1e}; seeded 1e-12; '
          f'per-mode thermal in 512^3: {2/(N_D*512**3):.1e}')
    print(f'  heating dT/T={dT:.3g} -> rel. shift={shift:.2e} = {shift/zeta:.2f} zeta')
    print(f'  B for omega_c^2/2omega_p^2=zeta: {B:.2e} G physical = {B/(1+z)**2:.2e} G comoving')
    print(f'  k_DM lamD (v=1e-3c) = {k_dm:.1e}')

print('\nLandau damping, Maxwellian vs model Gamma = 4 (k^2 - 0.0625):')
for k in (0.2, 0.25, 0.3, 0.4, 0.5):
    gL = np.sqrt(np.pi/8)/k**3*np.exp(-1/(2*k*k) - 1.5)
    print(f'  k={k}: Landau={gL:.2e} model={max(0.0, 4*(k*k - 0.0625)):.2e}')
