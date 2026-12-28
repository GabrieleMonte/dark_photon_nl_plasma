"""
Independent check of the background and rates in python/prerecomb_estimates.py.

Workflow:
  1. Recompute H(z), omega_p, the Compton rates, nu_ei and the relativistic shift from CODATA
     constants and Planck 2018 parameters, and compare with pe.background at each redshift.
  2. Rerun pe.swept_table and pe.compton_table with the corrected Hubble constant (and, as a
     second variant, with helium in n_e) and tabulate how eps, E_DP, A, Delta T/T and the
     shift over the linewidth move.
  3. Compare the f = 1 pipeline with the McDermott & Witte curve before and after.

Units: n [cm^-3], T [eV], rates [1/s], energies [eV cm^-3]; E_DP = v_q/v_th.
Output: tables on stdout.
"""

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

import prerecomb_estimates as pe


# ---- configuration --------------------------------------------------
_Mpc_in_km_ = 3.0856775814e19        # km/Mpc
_hbar_ = 6.582119569e-16             # eV s
_c_ = 2.99792458e10                  # cm/s
_me_c2_ = 510998.95                  # eV
_sigma_T_ = 6.6524587e-25            # cm^2
_e2_ = 1.43996454e-7                 # e^2 [eV cm] (Gaussian)
_K_over_eV_ = 8.617333e-5            # eV/K

h = 0.674
T_cmb = 2.7255                       # K
Y_p = 0.245                          # helium mass fraction
H0_true = 100*h/_Mpc_in_km_          # [1/s]
LIT_MW = ROOT / 'data' / 'literature' / 'Cosmology_Witte_homogeneous.txt'


# ---- 1. background --------------------------------------------------
print(f'H0: module {pe.H0:.4e} 1/s, 100 h km/s/Mpc = {H0_true:.4e} 1/s, '
      f'module/true = {pe.H0/H0_true:.4f}')
print(f'    (2.13e-33 eV h / hbar = {2.1332e-33*h/_hbar_:.4e} 1/s)')

T0 = T_cmb*_K_over_eV_                                              # eV
rho_gam0 = (np.pi**2/15)*T0**4/(_hbar_*_c_)**3                      # eV/cm^3
print(f'T_gam0: module {pe.T_gam0:.4e}, direct {T0:.4e} eV;  rho_gam0: module '
      f'{pe.rho_gam0:.4f}, direct {rho_gam0:.4f} eV/cm^3')

print(f'\n{"z":>8s} {"H mod":>10s} {"H true":>10s} {"w_p mod":>10s} {"w_p dir":>10s} '
      f'{"nu_C":>10s} {"nu_ei/2wp":>10s} {"1.25T/m":>10s}')
for z in pe.Z_LIST:
    n_e, T_e, omega_p, H, rho_DM, rho_gam, nu_ei = pe.background(z)
    H_true = H*H0_true/pe.H0
    omega_p_dir = np.sqrt(4*np.pi*n_e*_e2_*_c_**2/_me_c2_)          # [rad/s]
    nu_C = 4*_sigma_T_*_c_*rho_gam/(3*_me_c2_)
    print(f'{z:8.0e} {H:10.3e} {H_true:10.3e} {omega_p:10.3e} {omega_p_dir:10.3e} '
          f'{nu_C:10.3e} {nu_ei/(2*omega_p):10.3e} {1.25*T_e/_me_c2_:10.3e}')


# ---- 2. tables with the corrected constants ---------------------------
def tables(H0, ne_factor=1.0):
    """swept_table and compton_table with H0 [1/s] and n_e = ne_factor n_b."""
    H0_old, nb0_old = pe.H0, pe.nb0
    pe.H0, pe.nb0 = H0, nb0_old*ne_factor
    try:
        return pe.swept_table(f=0.567), pe.compton_table(f=0.567)
    finally:
        pe.H0, pe.nb0 = H0_old, nb0_old


variants = {'module': tables(pe.H0), 'H0 fixed': tables(H0_true),
            'H0 fixed, n_e = (1 - Y/2) n_b': tables(H0_true, 1 - Y_p/2)}
ref_s, ref_c = variants['module']
for name, (swept, compton) in variants.items():
    print(f'\n--- {name} ---')
    print(f'{"z":>8s} {"m [eV]":>10s} {"eps_f1":>10s} {"E_DP":>9s} {"A_nl":>9s} '
          f'{"dT/T":>9s} {"shift/zeta":>10s} {"eps/ref":>8s} {"dT/ref":>7s}')
    for i, z in enumerate(swept['z']):
        T_e = pe.background(z)[1]
        R0 = 1.25*T_e/_me_c2_*compton['dT_over_T'][i]/compton['zeta_nl'][i]
        print(f'{z:8.0e} {swept["m"][i]:10.3e} {swept["eps_f1"][i]:10.3e} '
              f'{swept["E_DP"][i]:9.2e} {swept["A_nl"][i]:9.2e} {compton["dT_over_T"][i]:9.2e} '
              f'{R0:10.2e} {swept["eps_f1"][i]/ref_s["eps_f1"][i]:8.3f} '
              f'{compton["dT_over_T"][i]/ref_c["dT_over_T"][i]:7.3f}')


# ---- 3. f = 1 pipeline against McDermott & Witte ----------------------
lit = np.loadtxt(LIT_MW, comments='#')
for name, (swept, _) in variants.items():
    eps_MW = 10**np.interp(np.log10(swept['m']), np.log10(lit[:, 0]), np.log10(lit[:, 1]))
    ratio = swept['eps_f1']/eps_MW
    print(f'f = 1 pipeline / McDermott & Witte ({name}): '
          + ', '.join(f'{r:.2f}' for r in ratio))


# ---- 4. the Lyman-alpha regime (z = 2-6): self-detuning with accumulated heat ----------
# SUMMARY.md moves Li et al.'s bound to within f^-1/2 ~ 1.3 of the linear-response curve and
# states that the heating-induced shift stays below the linewidth there. Estimate, with the
# repository's own scalings: the linear bound for a budget of 1 eV per baryon, the drive and
# turbulent linewidth there, and the relativistic shift (5/4) dT/m_e c^2 once that budget has
# heated the gas (no Compton balance at these redshifts: the heat accumulates, so the gas
# slides off the line once the shift exceeds its span, SPAN |zeta|).
BUDGET_LYA = 1.0               # eV per baryon (McDermott & Witte; Li et al.)
T_IGM = 0.86                   # eV (1e4 K)
X_E = 0.82                     # n_e/n_b, H and He singly ionised
SPAN = 2.0                     # ignition to upper edge of the turbulent line [|zeta|]
EPS_LI = 2.6e-12               # Li et al.'s quoted bound

print('\n--- Lyman-alpha regime, accumulated heating ---')
print(f'{"z":>4s} {"m [eV]":>10s} {"eps_lin":>10s} {"E_DP":>9s} {"zeta":>9s} {"A":>8s} '
      f'{"shift/zeta":>10s} {"cap [eV/b]":>10s} {"eps_sd":>10s} {"eps_sd/lin":>10s}')
for z in (2.0, 4.0, 6.0):
    n_b = pe.nb0*(1 + z)**3
    n_e = X_E*n_b
    H = H0_true*np.sqrt(pe.Om_rad*(1 + z)**4 + pe.Om_m*(1 + z)**3 + 1 - pe.Om_m)
    omega_p = 5.64e4*np.sqrt(n_e)
    rho_DM = pe.Om_c_h2*pe.rho_c0_h2*(1 + z)**3
    wdot = 1.5*H/omega_p

    eps_lin = np.sqrt(BUDGET_LYA*n_b*3*H/(np.pi*rho_DM*omega_p))       # Q_lin = budget
    E_of_eps = np.sqrt(2*rho_DM/(n_e*T_IGM))                           # E_DP/eps
    zeta = pe.ZETA_1E4*(eps_lin*E_of_eps/1e-4)**pe.ZETA_EXP

    dT = BUDGET_LYA/(1.5*(1 + X_E))                                    # eV per particle
    shift_over_zeta = 1.25*dT/_me_c2_/zeta
    cap = SPAN*zeta*_me_c2_/1.25*1.5*(1 + X_E)                         # eV per baryon
    # deposit capped at SPAN zeta(eps): solve cap(eps) = budget with zeta ~ eps^ZETA_EXP
    eps_sd = eps_lin*(BUDGET_LYA/cap)**(1/pe.ZETA_EXP)
    print(f'{z:4.0f} {omega_p*pe.hbar:10.2e} {eps_lin:10.2e} {eps_lin*E_of_eps:9.2e} '
          f'{zeta:9.2e} {zeta/np.sqrt(wdot):8.1e} {shift_over_zeta:10.1f} {cap:10.2f} '
          f'{eps_sd:10.2e} {eps_sd/eps_lin:10.1f}')
print(f'Li et al. quote eps < {EPS_LI:.1e}; weakest simulated drive in this repository: '
      f'E_DP = 1e-6')
