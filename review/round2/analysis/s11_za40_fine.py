"""ZA40 and the box-1024 slow sweeps: P_in against absolute detuning in fine bins, to see
whether the absorption line carries the discrete Langmuir shells of the box
(Delta_n = 1.5 (2 pi/L)^2 n^2)."""
import numpy as np
from load import by_label, load

M = by_label()
for lab, L in (('ZA40', 512.0), ('Z2d-w1e-9', 1024.0), ('Z2d-w3e-9', 1024.0)):
    run = load(M[lab])
    r = M[lab]
    wd, tc = float(r['wdot']), float(r['t_cross'])
    D = wd*(run['t'] - tc)
    norm = np.pi*1e-8/2
    shell = 1.5*(2*np.pi/L)**2
    edges = np.arange(-5e-4, 13.01e-4, 5e-5)
    print(f'\n{lab}: L={L:.0f}, shell spacing 1.5 k1^2 = {shell:.3e}; shells n^2=1,2,4,5,8: '
          + ', '.join(f'{shell*n:.2e}' for n in (1, 2, 4, 5, 8)))
    line = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (D >= lo) & (D < hi)
        line.append(run['P_in'][m].mean())
    line = np.array(line)
    for (lo, hi), p in zip(zip(edges[:-1], edges[1:]), line):
        bar = '#'*int(max(p, 0)/2.5e-7)
        print(f'  {lo/1e-4:+5.1f}..{hi/1e-4:+5.1f}e-4  {p/1e-6:7.2f}  {bar}')
    c = 0.5*(edges[:-1] + edges[1:])
    print('  first moment of P over the bins [1e-4]:', np.sum(c*line)/np.sum(line)/1e-4,
          ' peak bin centre [1e-4]:', c[np.argmax(line)]/1e-4,
          ' integral/norm:', np.sum(line)*5e-5/norm)
