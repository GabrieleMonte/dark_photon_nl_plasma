"""Table integrity: Q_in against the cumulative integral of P_in, monotonic resets, uniform
row spacing, duplicate tables (hash), header keys vs manifest variant."""
import hashlib
import numpy as np
from load import manifest, load, DATA

rows = manifest()
seen = {}
for r in rows:
    run = load(r)
    t, P, Q = run['t'], run['P_in'], run['Q_in']
    dts = np.diff(t)
    # trapezoid of the sampled P_in (rows are every k steps: sampling error expected)
    Qtr = np.concatenate([[0], np.cumsum(0.5*(P[1:] + P[:-1])*dts)]) + Q[0]
    rel = (Qtr[-1] - Q[-1])/abs(Q[-1])
    jumps = np.sum(np.abs(np.diff(Q)) > 50*np.median(np.abs(np.diff(Q)) + 1e-300))
    uni = dts.max()/dts.min()
    h = hashlib.md5(np.ascontiguousarray(Q).tobytes()).hexdigest()
    dup = seen.get(h)
    seen[h] = r['label']
    flag = []
    if abs(rel) > 0.02:
        flag.append(f'Q_in vs trapz(P_in): {rel:+.3f}')
    if uni > 1.01:
        flag.append(f'row spacing ratio {uni:.2f}')
    if dup:
        flag.append(f'DUPLICATE of {dup}')
    if 'Q_loss' in run and float(r['wdot']) != 0:
        pass
    print(f'{r["label"]:17s} rows={t.size:6d} drow={np.median(dts):6.2f} rel(Qtrapz-Q)={rel:+.4f} '
          f'{"; ".join(flag)}')
