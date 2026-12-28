"""
What sets the deposit of a sweep: the nominal adiabaticity, or how much the pump stores before
the plasma ignites? (finding 4)

SUMMARY.md reads the fall of f from 0.70 to 0.56 along the "A ~ 6" series (E_DP = 1e-4 to
1e-6) as a mild trend with drive and extrapolates it to the bounds. This script tabulates, for
every stored 2D fluid sweep with the standard parameters and for the test sweeps of
run_sweep_start.py:

  A*          Delta_th/sqrt(wdot), Delta_th = (E_DP/8)^(2/3) the linear ignition threshold;
  start       detuning at t = 0 [Delta_th];
  ignition    detuning where the sideband energy first exceeds 1% of the pump energy [Delta_th];
  pump peak   max W0/Q_lin, the energy the pump stores before it breaks up;
  f           Q_in/Q_lin.

It then groups the runs by pump peak, lists the plateau value (pump peak below PEAK_PLATEAU)
drive by drive, and compares the kinetic runs with fluid runs of the same class.

Units: Delta [omega_p], energies [W_*]. Run from the repository root:
python review/check_deposit_classes.py
"""

import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'data'
OUT = ROOT / 'review' / 'out'


# ---- configuration --------------------------------------------------
PEAK_PLATEAU = 0.03           # pump peak [Q_lin] below which a sweep counts as slow
PEAK_FAST = 0.15              # pump peak [Q_lin] above which it counts as fast
FLUID = ('Zp', 'Zp-s1', 'Zp-s2', 'Z2d-w1e-8', 'Znum-dt2-s0', 'Znum-dt2-s1', 'Znum-dt2-s2',
         'Znum-dx3-s0', 'Znum-dx3-s1', 'Znum-dx3-s2', 'Z2d-w3e-9', 'Z2d-w1e-9', 'ZA40',
         'Zw3e-5-A6', 'Zw3e-5-A6-s1', 'Zw3e-5-A11', 'Zw1e-5-A6', 'Zw3e-6-A6', 'Zw1e-6-A6',
         'Zh', 'Zh-s1', 'Zh-s2', 'Zheat-ref', 'Zheat-ref-s1', 'ZheatL-ref')
KINETIC = ('P1', 'H3', 'H3-cool')


def summarise(t, W0, Q_in, Ws, E_DP, wdot, t_cross):
    """A*, start and ignition [Delta_th], pump peak [Q_lin] and f of one sweep; Ws may be
    None (the kinetic tables have no sideband energy), then the ignition is nan."""
    D_th = (E_DP/8)**(2/3)
    Q_lin = np.pi*E_DP**2/(2*wdot)
    x = wdot*(t - t_cross)/D_th
    ignition = np.nan
    if Ws is not None:
        lit = np.flatnonzero(Ws > 0.01*W0)
        ignition = x[lit[0]] if lit.size else np.nan
    return {'E_DP': E_DP, 'A': D_th/np.sqrt(wdot), 'start': x[0], 'ignition': ignition,
            'peak': W0.max()/Q_lin, 'f': Q_in[-1]/Q_lin}


def print_row(name, s):
    print(f'{name:36s} {s["E_DP"]:7.0e} {s["A"]:6.1f} {s["start"]:+7.2f} {s["ignition"]:+9.2f} '
          f'{s["peak"]:9.3f} {s["f"]:7.3f}')


# ---- 1. every run --------------------------------------------------------
rows = {row['label']: row for row in csv.DictReader(open(DATA / 'manifest.csv'))}
runs = {}
for label in FLUID + KINETIC:
    row = rows[label]
    with np.load(DATA / row['file']) as d:
        Ws = d['Ws'] if 'Ws' in d.files else None
        runs[label] = summarise(d['t'], d['W0'], d['Q_in'], Ws, float(row['E_DP']),
                                float(row['wdot']), float(row['t_cross']))

tests = {}
for path in sorted(OUT.glob('sweep_start*.npz')):
    with np.load(path) as d:
        s = summarise(d['t'], d['W0'], d['Q_in'], d['Ws'], float(d['E_DP']), float(d['wdot']),
                      float(d['t_cross']))
        s['Ws0'] = float(d['Ws0'])
    if s['Ws0'] > 1e-9:
        s['ignition'] = np.nan            # the seed already exceeds 1% of the pump at t = 0
    tests[path.stem] = s

header = f'{"run":36s} {"E_DP":>7s} {"A*":>6s} {"start":>7s} {"ignition":>9s} {"pump peak":>9s} {"f":>7s}'
print('stored 2D fluid sweeps, standard parameters\n' + header)
for label in FLUID:
    print_row(label, runs[label])
print('\ntest sweeps (E_DP = 1e-4, wdot = 1e-8, the Zp grid)\n' + header)
for name, s in tests.items():
    print_row(name, s)
print('\nkinetic sweeps (2D PIC)\n' + header)
for label in KINETIC:
    print_row(label, runs[label])


# ---- 2. deposit against pump peak, E_DP <= 1e-4 ------------------------
def stats(values):
    values = np.asarray(values)
    err = values.std(ddof=1) if values.size > 1 else np.nan
    return f'{values.mean():.3f} +- {err:.3f} (n = {values.size})'


weak = {name: s for name, s in {**{k: runs[k] for k in FLUID}, **tests}.items()
        if s['E_DP'] <= 1e-4}
print('\nfluid runs with E_DP <= 1e-4, grouped by pump peak [Q_lin]: mean f +- scatter')
for lo, hi in ((PEAK_FAST, 1.0), (0.10, PEAK_FAST), (PEAK_PLATEAU, 0.10), (0.0, PEAK_PLATEAU)):
    group = [s['f'] for s in weak.values() if lo <= s['peak'] < hi]
    if group:
        print(f'  pump peak {lo:.2f} to {hi:.2f}: {stats(group)}')

# ---- 3. the plateau, drive by drive ---------------------------------------
print(f'\nplateau (pump peak < {PEAK_PLATEAU} Q_lin), fluid, by drive:')
plateau = {}
for label in FLUID:
    s = runs[label]
    if s['peak'] < PEAK_PLATEAU:
        plateau.setdefault(s['E_DP'], []).append(s['f'])
for E_DP in sorted(plateau, reverse=True):
    print(f'  E_DP = {E_DP:.0e}: {stats(plateau[E_DP])}')
below = np.concatenate([plateau[E] for E in plateau if E <= 1e-4])
print(f'  all with E_DP <= 1e-4: {stats(below)}')

# ---- 4. kinetic against fluid of the same class ------------------------
print('\nkinetic runs against fluid runs of the same drive:')
for label in KINETIC:
    s = runs[label]
    same = [runs[k] for k in FLUID if runs[k]['E_DP'] == s['E_DP']]
    like = np.array([r['f'] for r in same if (r['peak'] < PEAK_PLATEAU) == (s['peak'] < PEAK_PLATEAU)])
    rate = np.array([r['f'] for r in same if abs(r['A']/s['A'] - 1) < 0.05])
    print(f'  {label:8s} f = {s["f"]:.3f}, pump peak {s["peak"]:.3f}; fluid at the same sweep '
          f'rate {stats(rate)}; fluid of the same class {stats(like)}: '
          f'{(s["f"] - like.mean())/like.std(ddof=1):+.1f} sigma')
