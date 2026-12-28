"""Inventory: manifest vs table headers, row counts, time coverage, f for every sweep."""
import numpy as np
from load import manifest, load, DATA

rows = manifest()
print('manifest rows', len(rows), 'tables on disk', len(list((DATA / 'tables').glob('*.npz'))))
files = [r['file'] for r in rows]
print('distinct files', len(set(files)))
on_disk = {('tables/' + p.name) for p in (DATA / 'tables').glob('*.npz')}
print('on disk not in manifest:', on_disk - set(files))
print('in manifest not on disk:', set(files) - on_disk)

first = True
for r in rows:
    run = load(r)
    p = run['pars']
    if first:
        print(run['hlines'])
        first = False
    t = run['t']
    E, wd = float(r['E_DP']), float(r['wdot'])
    issues = []
    for key_m, key_h in (('E_DP', 'E_DP'), ('wdot', 'wdot'), ('t_cross', 't_cross'), ('L', 'L'),
                         ('N', 'N'), ('dt', 'dt'), ('seed', 'seed'), ('T_end', 'T_end')):
        if key_h in p and r[key_m] != '':
            try:
                if not np.isclose(float(r[key_m]), float(p[key_h]), rtol=1e-6):
                    issues.append(f'{key_m}: manifest {r[key_m]} header {p[key_h]}')
            except (TypeError, ValueError):
                pass
    if int(r['n_rows']) != t.size:
        issues.append(f'n_rows {r["n_rows"]} vs {t.size}')
    dts = np.diff(t)
    if np.any(dts <= 0):
        issues.append(f'non-monotonic t ({np.sum(dts <= 0)})')
    if dts.size and (dts.max()/np.median(dts) > 1.5):
        issues.append(f'gap in t: max dt {dts.max():g} median {np.median(dts):g}')
    if not np.isclose(t[-1], float(r['T_end']), rtol=2e-3):
        issues.append(f't_end {t[-1]:g} vs T_end {r["T_end"]}')
    f = np.nan
    if wd != 0:
        f = run['Q_in'][-1]/(np.pi*E**2/(2*abs(wd)))
    print(f'{r["label"]:18s} {r["model"][:3]} {r["ndim"]}D E={E:.0e} wd={wd:9.2e} t0={t[0]:8.1f} '
          f'tend={t[-1]:10.1f} n={t.size:6d} f={f:6.3f} hdr={sorted(p)[:0]} {issues}')
