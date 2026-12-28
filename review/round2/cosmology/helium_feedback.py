"""
Omitted effect: ionisation of He+ (and He0, H0) by the electrons that the crossing heats.

At 2500 <~ z <~ 6500 helium is singly ionised (Saha, below); n(He+)/n_e = 7.6%. Collisional
ionisation by electrons at T_e >> T_gamma raises n_e, hence omega_p (d omega_p/omega_p =
dn_e/2n_e), i.e. AGAINST the sweep and against the relativistic shift. Sizes: the He+ fraction
that shifts omega_p by one turbulent linewidth, the time to ionise it at a given T_e against
the deposit time, the recombination time, and T_e at the repository's bound.

Rates: Voronov (1997) fits for electron-impact ionisation; Saha for the equilibrium state.
"""
import sys

import numpy as np

sys.dont_write_bytecode = True
import cosmo_independent as ci

sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import prerecomb_estimates as pe

SAHA = 2.4146e15                       # (m_e k T/2 pi hbar^2)^(3/2) = SAHA T[K]^1.5 [cm^-3]


def voronov(T, dE, P, A, X, K):
    """Electron-impact ionisation rate coefficient [cm^3/s], T [eV]."""
    U = dE/T
    return A*(1 + P*np.sqrt(U))/(X + U)*U**K*np.exp(-U)


def k_HeII(T):
    return voronov(T, 54.4, 1, 2.05e-9, 0.265, 0.25)


def k_HeI(T):
    return voronov(T, 24.6, 0, 1.75e-8, 0.180, 0.35)


def k_HI(T):
    return voronov(T, 13.6, 0, 2.91e-8, 0.232, 0.39)


def saha_ratio(n_e, T, chi, gfac):
    """n_(i+1)/n_i = gfac SAHA T^1.5 exp(-chi/T)/n_e."""
    TK = T/ci._kB_
    return gfac*SAHA*TK**1.5*np.exp(-chi/T)/n_e


def ionisation_state(z):
    """Saha: fractions of He as He++, He+, He0 and hydrogen x_e (iterated on n_e)."""
    T = ci.T0*(1 + z)
    nH, nHe = ci.nH0*(1 + z)**3, ci.nHe0*(1 + z)**3
    n_e = nH + 2*nHe
    for _ in range(200):
        r32 = saha_ratio(n_e, T, 54.4, 1.0)          # He++/He+
        r21 = saha_ratio(n_e, T, 24.587, 4.0)        # He+/He0
        rH = saha_ratio(n_e, T, 13.598, 1.0)         # H+/H0
        f0 = 1/(1 + r21 + r21*r32)
        f1, f2 = r21*f0, r21*r32*f0
        xH = rH/(1 + rH)
        n_new = xH*nH + (f1 + 2*f2)*nHe
        n_e = 0.5*(n_e + n_new)
    return dict(T=T, n_e=n_e, nH=nH, nHe=nHe, He2=f2, He1=f1, He0=f0, xH=xH)


print('Saha state and the reservoir that hot electrons can ionise (fraction of n_e):')
print(f'{"z":>7s} {"m[eV]":>9s} {"T_g[eV]":>8s} {"x_H":>7s} {"He++":>9s} {"He+":>9s} {"He0":>9s} '
      f'{"reservoir/n_e":>13s} {"max +d w_p/w_p":>14s}')
for z in (1425, 1563, 2000, 2500, 3000, 4000, 5000, 6000, 6500, 7000, 8000, 1e4):
    s = ionisation_state(z)
    res = (s['He1']*s['nHe'] + 2*s['He0']*s['nHe'] + (1 - s['xH'])*s['nH'])/s['n_e']
    print(f'{z:7.0f} {ci.omega_p(s["n_e"])*ci._hbar_:9.2e} {s["T"]:8.3f} {s["xH"]:7.4f} '
          f'{s["He2"]:9.2e} {s["He1"]:9.2e} {s["He0"]:9.2e} {res:13.2e} {res/2:14.2e}')

print('\nAt the repository\'s bound (compton_table, f = f_inf = 0.567): unthrottled mean heating, '
      'linewidth, and ionisation times')
print(f'{"z":>7s} {"D0":>8s} {"T_e=D0 T_g":>10s} {"zeta":>9s} {"t_dep[s]":>9s} {"t_relax[s]":>10s} '
      f'| {"He+ frac for 1 zeta":>19s} | t to ionise it at T_e = 5, 10, 30 eV [s] | '
      f'{"T_e: 1 zeta in t_dep/10":>22s} {"rel. shift there/zeta":>21s} | {"t_rec[s]":>9s}')
for z in (3000, 4000, 5000, 6000):
    s = ionisation_state(z)
    t = pe.compton_table(f=0.567, zs=[z])
    zeta, t_dep, t_relax, D0 = t['zeta_nl'][0], t['t_dep'][0], t['t_relax'][0], t['dT_over_T'][0]
    frac1 = 2*zeta*s['n_e']/(s['He1']*s['nHe'])       # He+ fraction to ionise for 1 linewidth
    times = [frac1/(s['n_e']*k_HeII(T)) for T in (5.0, 10.0, 30.0)]
    # T_e at which one linewidth of shift is ionised within a tenth of the deposit time
    Ts = np.linspace(1.0, 60, 6000)
    ok = frac1/(s['n_e']*k_HeII(Ts)) < t_dep/10
    T_lock = Ts[ok][0]
    alpha = 4*2.6e-13*(s['T']/ci._kB_/4e4)**-0.7      # He++ -> He+, hydrogenic scaling, case B
    print(f'{z:7.0f} {D0:8.1f} {D0*s["T"]:10.1f} {zeta:9.2e} {t_dep:9.2e} {t_relax:10.2e} | '
          f'{frac1:19.2e} | ' + ', '.join(f'{x:9.2e}' for x in times)
          + f' | {T_lock:22.1f} {1.25*(T_lock - s["T"])/ci._me_/zeta:21.2f} | '
          f'{1/(s["n_e"]*alpha):9.2e}')
