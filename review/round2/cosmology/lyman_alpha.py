"""
Lyman-alpha epoch (z = 2-6): drive, linewidth, sweep, cooling against crossing time and the
relativistic shift implied by the deposited heat, ON the linear-response curve (and at
1.3x it), then the bound that the repository's own self-detuning mechanism implies when the
heat accumulates (no cooling during the crossing).

Own constants (cosmo_independent.py). From the repository only: the turbulent linewidth law
|zeta| = 6.3e-4 (E_DP/1e-4)^0.70 and the 2D line profile g(u) of the detuning scan.
"""
import sys

import numpy as np

sys.dont_write_bytecode = True
import cosmo_independent as ci

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an

ZETA_1E4, ZETA_EXP = 6.3e-4, 0.70
WINDOW = 2.4
T_IGM = 1.0e4*ci._kB_            # [eV], IGM at mean density
BUDGET = 1.0                     # [eV per baryon]
EPS_LI = 2.6e-12                 # Li et al. quoted bound

us, gs, a_T, f_inf = an._qs_profile()
gs_core = np.where((us >= -0.5) & (us <= 1.5), gs, 0.0)


def accumulated_bound(B1, tau, gs_use, f_target=1.0):
    """F = eps/eps_lin at which a sweep with accumulated heat deposits the budget.

    dq/dx = (F^2/pi) theta^a g(x_eff theta^a), x_eff = x + B q, theta = 1 + tau q,
    B = B1 F^(-2a) (shift of the full budget over the linewidth at F), q in budgets.
    B1: at F = 1. Returns F, q checks."""
    def q_final(F):
        B = B1*F**(-2*a_T)
        xs = np.linspace(us[0], us[-1] + 0.0, 200001)
        dx = xs[1] - xs[0]
        q = 0.0
        for x in xs:                                    # explicit Euler, fine grid
            th = 1 + tau*q
            g = np.interp((x + B*q)*th**a_T, us, gs_use, left=0.0, right=0.0)
            q += dx*F**2/np.pi*th**a_T*g
        return q

    lo, hi = 0.0, 0.5
    while q_final(np.exp(hi)) < f_target:
        lo, hi = hi, hi + 0.5
    for _ in range(18):
        mid = 0.5*(lo + hi)
        if q_final(np.exp(mid)) < f_target:
            lo = mid
        else:
            hi = mid
    return np.exp(0.5*(lo + hi))


print(f'T_IGM = {T_IGM:.3f} eV; budget = {BUDGET} eV per baryon; f_inf = {f_inf:.3f}; '
      f'a = {a_T:.3f}')
hdr = ('z', 'm[eV]', 'n_e', 'eps_lin', 'E_DP(lin)', 'zeta(lin)', 'sqrt(wdot)', 'A', 't_cross[yr]',
       't_ee[yr]', 't_ei[yr]', 't_Compton[yr]', 't_H[yr]', 'dTe/T', 'shift', 'shift/zeta',
       'same@1.3', 'same@Li')
print(' '.join(f'{h:>11s}' for h in hdr))
yr = 3.156e7
rows = []
for z in (2.0, 3.0, 4.0, 5.0, 6.0):
    nHe_e = 2 if z < 3 else 1
    n_e = (ci.nH0 + nHe_e*ci.nHe0)*(1 + z)**3
    n_b = ci.nb_over_mp0*(1 + z)**3
    wp = ci.omega_p(n_e)
    H = ci.H_of_z(z)
    wdot = 1.5*H/wp
    rdm = ci.Oc_h2*ci.rho_c_h2*(1 + z)**3
    PLZ1 = np.pi*wp/(3*H)
    eps_lin = np.sqrt(BUDGET*n_b/(PLZ1*rdm))
    E1 = np.sqrt(2*rdm/(n_e*T_IGM))                 # E_DP per unit eps
    E_lin = E1*eps_lin
    zeta = lambda E: ZETA_1E4*(E/1e-4)**ZETA_EXP
    z_lin = zeta(E_lin)
    A = z_lin/np.sqrt(wdot)
    t_cross = WINDOW*z_lin/wdot/wp
    lnL = ci.coulomb_log(n_e, T_IGM)
    nu = ci.nu_ei(n_e, T_IGM, lnL)
    t_ee = 1/nu
    t_ei = 1/(2*ci._me_/ci._mp_*nu)
    nuC = ci.nu_compton(ci.rho_g0*(1 + z)**4)
    t_C = 1/(2*nuC)
    u_e = BUDGET*n_b/n_e                             # eV per electron if electrons keep it
    dT = u_e/1.5
    shift = 5/6*u_e/ci._me_                          # = (5/4) dT/m_e c^2
    E_Li = E1*EPS_LI
    rows.append((z, n_e, wp, wdot, eps_lin, E1, shift, dT/T_IGM, z_lin))
    vals = (z, wp*ci._hbar_, n_e, eps_lin, E_lin, z_lin, np.sqrt(wdot), A, t_cross/yr, t_ee/yr,
            t_ei/yr, t_C/yr, 1/H/yr, dT/T_IGM, shift, shift/z_lin, shift/zeta(1.3*E_lin),
            shift/zeta(E_Li))
    print(' '.join(f'{v:11.3e}' for v in vals))

print('\nSelf-consistent bound with accumulated heat (all of it in the electrons during the '
      'crossing), profile: repo clipped / core-only; also heat shared with ions (shift/2)')
print(f'{"z":>4s} {"eps_lin":>10s} {"1.33 eps_lin":>12s} | {"F clipped":>9s} {"F core":>8s} '
      f'{"F core,shared":>13s} | {"eps_bound(core)":>15s} {"E_DP":>9s} {"zeta":>9s} '
      f'{"Li/eps_bound":>12s} {"Li/(1.33 eps_lin)":>17s}')
for z, n_e, wp, wdot, eps_lin, E1, shift, tau, z_lin in rows:
    B1 = shift/z_lin
    F_clip = accumulated_bound(B1, tau, gs)
    F_core = accumulated_bound(B1, tau, gs_core)
    F_sh = accumulated_bound(B1/2, tau/2, gs_core)
    eps_b = F_core*eps_lin
    E_b = E1*eps_b
    print(f'{z:4.0f} {eps_lin:10.2e} {eps_lin*f_inf**-0.5:12.2e} | {F_clip:9.1f} {F_core:8.1f} '
          f'{F_sh:13.1f} | {eps_b:15.2e} {E_b:9.2e} {ZETA_1E4*(E_b/1e-4)**ZETA_EXP:9.2e} '
          f'{EPS_LI/eps_b:12.0f} {EPS_LI/(eps_lin*f_inf**-0.5):17.0f}')
