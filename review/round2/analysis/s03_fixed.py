"""Fixed-resonance runs: |zeta| by window, drift, P_in by window, first-peak time, the
uncertainty of zeta from block scatter of W0, and the exponent p under alternative choices."""
import numpy as np
from load import manifest, load

rows = manifest()
fixed = [r for r in rows if float(r['wdot']) == 0]
R = {r['label']: load(r) for r in fixed}


def win(run, key, lo, hi):
    t = run['t']
    m = (t >= lo) & (t <= hi)
    return run[key][m]


def zeta(run, lo, hi):
    E = float(run['row']['E_DP'])
    return E/(2*np.sqrt(win(run, 'W0', lo, hi).mean()))


def block_err(x, n):
    b = np.array([c.mean() for c in np.array_split(x, n)])
    return b.std(ddof=1)/np.sqrt(n)


def tau_int(x):
    """Integrated autocorrelation time in samples (windowed, Sokal)."""
    x = x - x.mean()
    n = x.size
    f = np.fft.rfft(x, 2*n)
    acf = np.fft.irfft(f*np.conj(f))[:n]
    acf /= acf[0]
    tau = 0.5
    for k in range(1, n//2):
        tau += acf[k]
        if k >= 6*tau:
            break
    return tau


print('label, E, ndim, L, T_end, t_firstpeak(global argmax W0), argmax in first 20%?, '
      'zeta late half, zeta 0.3-1, zeta by quarters (q2,q3,q4), rel block err of <W0> (10, 5 '
      'blocks), tau_int(W0) [1/wp], n_eff')
Z = {}
for lab, run in R.items():
    r = run['row']
    t, W0 = run['t'], run['W0']
    T = t[-1]
    i = np.argmax(W0)
    # first local peak: first time W0 drops below half of its running max after exceeding 10x
    # its early level
    run_max = np.maximum.accumulate(W0)
    drop = np.flatnonzero(W0 < 0.5*run_max)
    t_first = t[np.argmax(W0[:drop[0] + 1])] if drop.size else np.nan
    zl = zeta(run, 0.5*T, T)
    z3 = zeta(run, 0.3*T, T)
    zq = [zeta(run, a*T, b*T) for a, b in ((0.25, 0.5), (0.5, 0.75), (0.75, 1.0))]
    w = win(run, 'W0', 0.5*T, T)
    dt_row = np.median(np.diff(t))
    tau = tau_int(w)*dt_row
    neff = (0.5*T)/(2*tau)
    e10 = block_err(w, 10)/w.mean()
    e5 = block_err(w, 5)/w.mean()
    err_acf = w.std()/np.sqrt(max(neff, 1))/w.mean()
    Z[lab] = (float(r['E_DP']), zl, 0.5*err_acf, z3, zq)
    print(f'{lab:17s} E={float(r["E_DP"]):.0e} {r["ndim"]}D L={float(r["L"]):.0f} T={T:.1e} '
          f'tpk_glob={t[i]:.3g} tpk_first={t_first:.3g} | z_late={zl:.3e} z_0.3={z3:.3e} '
          f'zq={zq[0]:.3e},{zq[1]:.3e},{zq[2]:.3e} | relerr<W0>: b10={e10:.3f} b5={e5:.3f} '
          f'acf={err_acf:.3f} tau={tau:.3g} neff={neff:.1f}')

print()
print('--- exponent p in 2D under alternative choices ---')


def fit(labels, zsel=1):
    E = np.array([Z[l][0] for l in labels])
    z = np.array([Z[l][zsel] for l in labels])
    if len(labels) > 2:
        c, cov = np.polyfit(np.log(E), np.log(z), 1, cov=True)
        return c[0], np.sqrt(cov[0, 0])
    c = np.polyfit(np.log(E), np.log(z), 1)
    return c[0], np.nan


for name, labs in [('Z1a + 3 (analysis.py)', ('Z1a', 'Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed')),
                   ('Zlong + 3', ('Zlong', 'Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed')),
                   ('3 weak only', ('Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed')),
                   ('Z1a+Zlong+3', ('Z1a', 'Zlong', 'Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed')),
                   ('+Z3d-2d-fixed(3e-4)', ('Z3d-2d-fixed', 'Z1a', 'Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed')),
                   ('all 2D default incl strong', ('Zo-fixed', 'Zstrong-fixed', 'Z3d-2d-fixed', 'Z1a', 'Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed')),
                   ('3D: Z3long, Z3e3', ('Z3long', 'Z3e3-fixed')),
                   ('3D: Z3p-fixed, Z3e3', ('Z3p-fixed', 'Z3e3-fixed'))]:
    p, e = fit(labs)
    print(f'{name:32s} p = {p:.3f} +- {e:.3f}   f=1-p/2 = {1-p/2:.3f}')

# pairwise local exponents in 2D
labs = ('Z3d-2d-fixed', 'Z1a', 'Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed')
for a, b in zip(labs[:-1], labs[1:]):
    p = np.log(Z[a][1]/Z[b][1])/np.log(Z[a][0]/Z[b][0])
    print(f'local p {a} -> {b}: {p:.3f}')
a, b = 'Zlong', 'Zw3e-5-fixed'
print('local p Zlong -> Zw3e-5:', np.log(Z[a][1]/Z[b][1])/np.log(Z[a][0]/Z[b][0]))

# Monte Carlo of p with zeta errors (from acf-based error of <W0>, zeta err = half of it)
rng = np.random.default_rng(0)
for labs in (('Z1a', 'Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed'), ('Z3long', 'Z3e3-fixed')):
    E = np.array([Z[l][0] for l in labs])
    z = np.array([Z[l][1] for l in labs])
    s = np.array([Z[l][2] for l in labs])
    ps = [np.polyfit(np.log(E), np.log(z*(1 + s*rng.standard_normal(len(labs)))), 1)[0]
          for _ in range(4000)]
    print(labs, 'rel zeta err (acf):', np.round(s, 3), 'p MC sd =', np.std(ps))
