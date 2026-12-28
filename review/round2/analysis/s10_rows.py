import numpy as np
from load import manifest, load
for r in manifest():
    run = load(r)
    d = np.diff(run['t'])
    med = np.median(d)
    odd = np.flatnonzero(~np.isclose(d, med, rtol=1e-6))
    if odd.size:
        print(r['label'], 'median', med, 'n_odd', odd.size, 'at rows', odd[:5], 'of', d.size,
              'values', d[odd[:5]], 'max', d.max())
