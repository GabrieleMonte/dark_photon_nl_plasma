"""D-dependence of the quasi-static model at fixed R_param = sigma D (repository function and
own core-only version). The G6 runs validate D = 7.18 only."""
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, '/global/u1/g/gab97/entity/dark_photon_nl_plasma/python')
import analysis as an
import prerecomb_estimates as pe
import qs_own
import selfdetune_corrected as sc

GRID = (1501, 3001, 1e12)
f0 = an.quasi_static_deposit(0.0, window=sc.W, grid=GRID)['f']
Ds = (0.1, 0.6, 7.18, 100, 2000)
print('R = f/f(0): repository function (clipped profile) / own (core-only profile)')
print(f'{"R_param":>8s} ' + ' '.join(f'{"D=" + format(D, "g"):>15s}' for D in Ds))
for Rp in (2, 10, 50):
    cells = []
    for D in Ds:
        r = an.quasi_static_deposit(D, Rp/D, window=sc.W, grid=GRID)['f']/f0
        c = qs_own.deposit(D, Rp/D, sc.us, sc.gs_core, sc.a, sc.f_inf, sc.W,
                           n_u=300001)['f']/sc.f0_core
        cells.append(f'{r:7.4f}/{c:7.4f}')
    print(f'{Rp:8.0f} ' + ' '.join(cells), flush=True)
