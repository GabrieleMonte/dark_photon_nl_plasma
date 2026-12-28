"""
Lead check of the 1D swept deposit: is it finished when the production window ends?

Repeats the production run Z2d-1D-w1e-8 with the repository's solver and its exact settings
(1D, N = 512, L = 1024 lambda_De, E_DP = 1e-4, wdot = 1e-8, t_cross = 4e5, dt = 1, seed 0,
Ws0 = 1e-12; production T_end = 8e5, i.e. Delta from -4e-3 to +4e-3 omega_p), but continues
to Delta = +1.2e-2. The stored production table is compared over the common window.
"""
import sys
import time

import numpy as np

REPO = '/global/u1/g/gab97/entity/dark_photon_nl_plasma'
sys.path.insert(0, REPO + '/python')
from zakharov import DrivenZakharov        # noqa: E402

E_DP, WDOT = 1e-4, 1e-8                    # drive v_q/v_th, sweep rate [omega_p^2]
T_CROSS, T_PROD = 4e5, 8e5                 # crossing time and production end [1/omega_p]
DELTA_END = 1.2e-2                         # extended end of the sweep [omega_p]
DT, WS0 = 1.0, 1e-12
SEED = int(sys.argv[1]) if len(sys.argv) > 1 else 0
OUT = f'/tmp/claude-115361/s/359166081400/scratchpad/lead/check_1d_window_seed{SEED}.npz'

Q_lin = np.pi*E_DP**2/(2*WDOT)
T_end = T_CROSS + DELTA_END/WDOT

model = DrivenZakharov(1, 512, 1024.0, E_DP, wdot=WDOT, t_cross=T_CROSS, use_gpu=False)
model.seed_noise(WS0, seed=SEED)
wall0 = time.time()
out = model.run(T_end, DT, diag_every=100)
np.savez(OUT, **out)
print(f'seed {SEED}: {time.time() - wall0:.0f} s, budget_err/Q_in = '
      f'{out["budget_err"][-1]/out["Q_in"][-1]:.1e}')

delta = WDOT*(out['t'] - T_CROSS)
prod = np.load(REPO + '/data/tables/zak1d_Edp1e-04_N512_L1024_nus0.5_wdot1e-08_seed0_v0.npz')
print(' Delta [omega_p]   f = Q_in/Q_lin   Q_loss/Q_lin   production f (seed 0)')
for d in np.arange(-1e-3, DELTA_END + 1e-9, 1e-3):
    i = np.argmin(np.abs(delta - d))
    t = out['t'][i]
    f_prod = np.interp(t, prod['t'], prod['Q_in'])/Q_lin if t <= T_PROD else np.nan
    print(f'   {d:+.1e}        {out["Q_in"][i]/Q_lin:.4f}         {out["Q_loss"][i]/Q_lin:.4f}'
          f'         {f_prod:.4f}')
