"""
Check of analysis.self_detuned_factor (repository, read-only import).

1. Reproduce the repository's F = eps/eps_lin at the masses of notebook 09 (I3).
2. Self-consistency of that solution: the model's own realised mean heating against the
   heating the budget requires.
3. Corrected feedback: the model parameter D is the heating WITHOUT the shift at the drive of
   the bound, D = D0 s^(2-2a) (unshifted deposit grows as eps^2), not D0 s^(-2a).
4. Sensitivity to the noise in the wings of the 16-point line profile.
"""
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an
import prerecomb_estimates as pe

GRID = (2001, 3001, 1e7)
W = pe.WINDOW
us, gs, a, f_inf = an._qs_profile()
g_mean = np.pi*f_inf/W
F0 = f_inf**-0.5
f_un = an.quasi_static_deposit(0.0, window=W, grid=GRID)['f']


def model(D, sigma, grid=GRID):
    """Repository model: deposit ratio R = f/f(0), and realised mean heating over the window
    <theta - 1>_w = K int theta^a g dx / w = D f/f_inf (same normalisation as D)."""
    out = an.quasi_static_deposit(D, sigma, window=W, grid=grid)
    R = out['f']/f_un
    D_real = D*out['f']/f_inf            # K * pi f / w, with K = D w/(pi f_inf)
    return R, D_real, out['theta_peak']


def solve(D0, zeta0, theta0, power, tol=1e-4):
    """Bound factor F with D_param = D0 s^power, sigma = sigma0 s^(-2a); bisection on log s of
    R(s) s^2 = 1 (monotone search from s = 1)."""
    sigma0 = 1.25*theta0/zeta0

    def h(ls):
        s = np.exp(ls)
        R = model(D0*s**power, sigma0*s**(-2*a))[0]
        return np.log(R) + 2*ls

    lo, hi = -0.5, 0.0
    while h(hi) < 0:
        lo, hi = hi, hi + 0.5
        if hi > 12:
            raise RuntimeError('no solution below s = e^12')
    for _ in range(40):
        mid = 0.5*(lo + hi)
        if h(mid) < 0:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol:
            break
    s = np.exp(0.5*(lo + hi))
    D, sig = D0*s**power, sigma0*s**(-2*a)
    R, D_real, th_pk = model(D, sig)
    return dict(F=F0*s, s=s, D=D, sigma=sig, R=R, D_real=D_real, theta_peak=th_pk,
                D_budget=D0*s**(-2*a), R_param=D*sig, shift_real=sig*D_real)


m_per = pe.background(0.0)[2]*pe.hbar
masses = np.array([1e-9, 3e-9, 1e-8, 3e-8, 1e-7, 3e-7, 6e-7, 1e-6, 3e-6, 1e-5, 5e-5])
zs = (masses/m_per)**(2/3) - 1
tab = pe.compton_table(f=f_inf, zs=zs)

print(f'a = {a:.4f}, f_inf = {f_inf:.4f}, f(0) = {f_un:.4f}, F0 = {F0:.3f}')
print('\n[1,2] repository solution and its self-consistency')
print(f'{"m[eV]":>8s} {"z":>9s} {"D0":>9s} {"R0":>8s} | {"F_repo":>7s} {"D_param":>9s} '
      f'{"sigma":>8s} {"R_param":>8s} {"R=f/f0":>8s} | {"D_real":>9s} {"D_budget":>9s} '
      f'{"real/budget":>11s}')
repo = []
for m, z, D0, zeta0 in zip(masses, zs, tab['dT_over_T'], tab['zeta_nl']):
    theta0 = pe.background(z)[1]/pe.me_c2
    r = an.self_detuned_factor(D0, zeta0, theta0, window=W, grid=GRID)
    R, D_real, _ = model(r['D'], r['sigma'])
    repo.append(r['F'])
    R0 = 1.25*theta0*D0/zeta0
    print(f'{m:8.0e} {z:9.3e} {D0:9.3e} {R0:8.3g} | {r["F"]:7.2f} {r["D"]:9.3e} '
          f'{r["sigma"]:8.3g} {r["shift_over_width"]:8.3g} {R:8.4f} | {D_real:9.3e} '
          f'{r["D"]:9.3e} {D_real/r["D"]:11.4f}')

print('\n[3] corrected feedback D_param = D0 s^(2-2a) (clipped 16-point profile as in the repo)')
print(f'{"m[eV]":>8s} {"z":>9s} {"R0":>8s} | {"F_repo":>7s} {"F_corr":>7s} {"ratio":>6s} | '
      f'{"D_param":>9s} {"sigma":>8s} {"R_param":>9s} {"R":>8s} {"D_real":>9s} {"D_budget":>9s} '
      f'{"shift_real/zeta":>15s} {"theta_pk":>9s}')
corr = []
for i, (m, z, D0, zeta0) in enumerate(zip(masses, zs, tab['dT_over_T'], tab['zeta_nl'])):
    theta0 = pe.background(z)[1]/pe.me_c2
    R0 = 1.25*theta0*D0/zeta0
    c = solve(D0, zeta0, theta0, 2 - 2*a)
    corr.append(c['F'])
    print(f'{m:8.0e} {z:9.3e} {R0:8.3g} | {repo[i]:7.2f} {c["F"]:7.2f} {c["F"]/repo[i]:6.2f} | '
          f'{c["D"]:9.3e} {c["sigma"]:8.3g} {c["R_param"]:9.3g} {c["R"]:8.2e} {c["D_real"]:9.3e} '
          f'{c["D_budget"]:9.3e} {c["shift_real"]:15.3g} {c["theta_peak"]:9.3g}')

# cross-check: my solver with the repository's exponent reproduces the repository's F
print('\ncross-check of my solver with the repository scaling (power = -2a):')
for i in (0, 1, 4, 6):
    theta0 = pe.background(zs[i])[1]/pe.me_c2
    c = solve(tab['dT_over_T'][i], tab['zeta_nl'][i], theta0, -2*a)
    print(f'  m = {masses[i]:.0e}: F = {c["F"]:.2f} (repo {repo[i]:.2f})')

np.savez('selfdetune_check.npz', masses=masses, zs=zs, repo=repo, corr=corr)
