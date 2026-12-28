import numpy as np, csv
from scipy import stats
R = '/global/u1/g/gab97/entity/dark_photon_nl_plasma/data/'
man = {r['label']: r for r in csv.DictReader(open(R + 'manifest.csv'))}
def f_of(lab):
    z = np.load(R + man[lab]['file'], allow_pickle=True)
    E, wd = float(man[lab]['E_DP']), float(man[lab]['wdot'])
    return z['Q_in'][-1]/(np.pi*E**2/(2*wd))
zh = np.array([f_of(l) for l in ('Zh', 'Zh-s1', 'Zh-s2')])
zp = np.array([f_of(l) for l in ('Zp', 'Zp-s1', 'Zp-s2')])
fH, fHc, fP = f_of('H3'), f_of('H3-cool'), f_of('P1')
print('Zh seeds', zh.round(4), 'mean', zh.mean().round(4), 'std', zh.std(ddof=1).round(4), 'rel', (zh.std(ddof=1)/zh.mean()).round(4))
print('Zp seeds', zp.round(4), 'mean', zp.mean().round(4), 'std', zp.std(ddof=1).round(4))
eff = fH/fHc - 1
rel = zh.std(ddof=1)/zh.mean()
sp = np.sqrt(2)*rel
print(f'H3 {fH:.4f}, H3-cool {fHc:.4f}: effect {eff:+.3f}; sigma_pair (fluid, 3 seeds) {sp:.3f}')
print(f'  notebook bound: effect - 2 sigma = {eff - 2*sp:+.3f};  "0 +- 15%" would give {0 - 2*0.15:+.2f}')
# sigma from n = 3 has 2 dof: chi-square 95% interval of the true sigma
lo, hi = np.sqrt(2/stats.chi2.ppf(0.975, 2)), np.sqrt(2/stats.chi2.ppf(0.025, 2))
print(f'  95% interval of sigma_true/s for n = 3: {lo:.2f} .. {hi:.2f}  -> sigma_pair between {sp*lo:.2f} and {sp*hi:.2f}')
tq = stats.t.ppf(stats.norm.cdf(2), 2)
print(f'  Student-t (2 dof) quantile equivalent to +2 sigma one-sided: {tq:.2f} -> lower bound {eff - tq*sp:+.2f}')
# kinetic vs fluid twins
for name, f, ref in (('P1', fP, zp), ('H3', fH, zh), ('H3-cool', fHc, zh)):
    zsc = (f - ref.mean())/ref.std(ddof=1)
    # prediction for one new draw given 3: t with 2 dof, scale s*sqrt(1+1/3)
    tsc = (f - ref.mean())/(ref.std(ddof=1)*np.sqrt(1 + 1/3))
    print(f'{name}: f = {f:.3f}, f/<fluid> = {f/ref.mean():.3f}, z = {zsc:+.2f}, t(2 dof) = {tsc:+.2f}, one-sided p = {stats.t.cdf(tsc, 2):.3f}')
# H3 window start
for lab in ('H3', 'H3-cool', 'Zh', 'Zh-s1', 'Zh-s2'):
    z = np.load(R + man[lab]['file'], allow_pickle=True)
    E, wd, tc = float(man[lab]['E_DP']), float(man[lab]['wdot']), float(man[lab]['t_cross'])
    Ql = np.pi*E**2/(2*wd); zeta = 1.264e-3
    t, Q = z['t'], z['Q_in']
    x = wd*(t - tc)/zeta
    vals = [Q[np.searchsorted(x, xx)]/Ql for xx in (-1.4, -1.25, -1.0, -0.75, -0.5)]
    print(lab, 'Q/Qlin at x = -1.4,-1.25,-1,-0.75,-0.5:', np.round(vals, 4), ' W0 mean first 2% of run:', z['W0'][:t.size//50].mean().round(5))
