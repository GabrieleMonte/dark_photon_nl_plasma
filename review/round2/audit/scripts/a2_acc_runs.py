"""Independent recomputation of the accumulated-heat comparison table (finding 1)."""
from pathlib import Path
import numpy as np

RC = Path('/tmp/claude-115361/s/359166081400/scratchpad/audit/rc')
OUT = RC/'review'/'out'
E_SCAN, ZR = 1e-4, 6.9e-4

# ---- line profile straight from the scan file -------------------------------------
d = np.load(RC/'data'/'detune'/'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz',
            allow_pickle=True)
res = dict(d['results'].item())
hx = np.array(sorted(x for b, x in res if b == 'hot'), dtype=float)
hP = np.array([res[('hot', x)]['P'] for x in hx])
hE = np.array([res[('hot', x)]['P_err'] for x in hx])
hg, hge = 2*ZR*hP/E_SCAN**2, 2*ZR*hE/E_SCAN**2


def profile(x_on=-0.58, x_max=2.0, clip=True, g=hg, n=20001):
    xs = np.linspace(hx[0], hx[-1], n)
    gs = np.interp(xs, hx, np.clip(g, 0, None) if clip else g)
    gs[xs < x_on] = 0
    if x_max is not None:
        gs[xs > x_max] = 0
    return xs, gs


def fR(R, xs, gs):
    return np.trapezoid(gs/(1 + R*gs/np.pi), xs)/np.pi


core, wing = profile(), profile(x_max=None)
f0c, f0w = fR(0, *core), fR(0, *wing)
print(f'f(0): core {f0c:.4f}, wing {f0w:.4f}')

# ---- stored references ---------------------------------------------------------
import csv
rows = {r['label']: r for r in csv.DictReader(open(RC/'data'/'manifest.csv'))}


def f_table(label):
    r = rows[label]
    tag = r.get('tag') or r.get('file') or ''
    cand = [p for p in (RC/'data'/'tables').glob('*.npz') if p.stem == tag]
    if not cand:
        raise FileNotFoundError(label, tag)
    t = np.load(cand[0], allow_pickle=True)
    return t, r


print('manifest columns:', list(rows['Zh'].keys()))


def load_table(label):
    t = np.load(RC/'data'/rows[label]['file'], allow_pickle=True)
    return t


t = load_table('Zh')
print('table keys:', t.files)


def fq(label):
    t = load_table(label)
    r = rows[label]
    Ql = np.pi*float(r['E_DP'])**2/(2*float(r['wdot']))
    return t['Q_in'][-1]/Ql, t['W0'].max()/Ql


print('\n--- unshifted references (stored tables) ---')
refs = {}
for point, labels in (('Zh', ('Zh', 'Zh-s1', 'Zh-s2')), ('Zw3e-5', ('Zw3e-5-A6', 'Zw3e-5-A6-s1'))):
    vals = [fq(l) for l in labels]
    fs = np.array([v[0] for v in vals])
    refs[point] = fs.mean()
    print(point, ' '.join(f'{v[0]:.4f} (peak {v[1]:.3f})' for v in vals),
          f'mean {fs.mean():.4f} std {fs.std(ddof=1):.4f} ({fs.std(ddof=1)/fs.mean()*100:.1f}%)')

print('\n--- accumulated-heat runs (own recomputation) ---')
hdr = (f'{"run":22s}{"R":>4s}{"f":>7s}{"f/ref":>7s}{"core":>7s}{"wing":>7s}{"d_core%":>8s}'
       f'{"d_wing%":>8s}{"shift":>6s}{"th-1":>7s}{"bud/Q":>9s}{"heatcl":>9s}{"last10%":>8s}'
       f'{"Pend/Ppk":>9s}{"xeff_end":>9s}{"x5":>6s}{"x95":>6s}{"xb5":>6s}{"xb95":>6s}')
print(hdr)
out = []
for path in sorted(OUT.glob('acc_*.npz')):
    with np.load(path) as a:
        point, R = str(a['point']), float(a['R'])
        Ql, z0, wd, tc = float(a['Q_lin']), float(a['zeta0']), float(a['wdot']), float(a['t_cross'])
        C, rs = float(a['heat_capacity']), float(a['rel_shift'])
        t, Q, th, P = a['t'], a['Q_in'], a['theta'], a['P_in']
        Qloss, bud = a['Q_loss'], a['budget_err']
        W0 = a['W0']
    f = Q[-1]/Ql
    if point not in refs:
        with np.load(OUT/f'acc_{point}_R0_seed0.npz') as r0:
            refs[point] = r0['Q_in'][-1]/float(r0['Q_lin'])
    rel = f/refs[point]
    mc, mw = fR(R, *core)/f0c, fR(R, *wing)/f0w
    shift = rs*(th - 1)/z0 if R > 0 else 0*th
    xb = wd*(t - tc)/z0
    xe = xb + shift
    last = (Q[-1] - np.interp(t[0] + 0.9*(t[-1] - t[0]), t, Q))/Q[-1]
    # smoothed end power against smoothed peak power
    n = max(1, t.size//50)
    Ps = np.convolve(P, np.ones(n)/n, mode='valid')
    pend = Ps[-1]/Ps.max()
    i5, i95 = np.searchsorted(Q, 0.05*Q[-1]), np.searchsorted(Q, 0.95*Q[-1])
    heatcl = C*(th[-1] - 1)/Qloss[-1] - 1 if R > 0 else 0.0
    print(f'{path.stem:22s}{R:4.0f}{f:7.3f}{rel:7.3f}{mc:7.3f}{mw:7.3f}{(rel/mc-1)*100:8.1f}'
          f'{(rel/mw-1)*100:8.1f}{shift[-1]:6.2f}{th[-1]-1:7.4f}{bud[-1]/Q[-1]:9.1e}'
          f'{heatcl:9.1e}{last*100:8.2f}{pend:9.3f}{xe[-1]:9.2f}{xe[i5]:6.2f}{xe[i95]:6.2f}'
          f'{xb[i5]:6.2f}{xb[i95]:6.2f}')
    out.append((point, R, rel, mc, mw))
print('refs', refs)
arr = [(r, c, w) for p, R, r, c, w in out if R > 0]
dc = np.array([r/c - 1 for r, c, w in arr])
dw = np.array([r/w - 1 for r, c, w in arr])
print(f'{len(arr)} shifted runs: |dev core| <= 13%: {(abs(dc) <= 0.13).sum()}, mean dev core '
      f'{dc.mean()*100:+.1f}%, wing {dw.mean()*100:+.1f}%; max |core| {abs(dc).max()*100:.1f}%')
for Rv in (1, 3, 9, 30):
    sel = [r/c - 1 for p, R, r, c, w in out if R == Rv]
    selw = [r/w - 1 for p, R, r, c, w in out if R == Rv]
    print(f'  R = {Rv:2d}: n = {len(sel)}, mean dev core {np.mean(sel)*100:+.1f}%, wing '
          f'{np.mean(selw)*100:+.1f}%')
