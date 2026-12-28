"""Repository ESPIC2D on the CPU shim: what one strong thermostat application does to the
uniform (pump) mode, to the drive's work and to the budget. Electrons are forced 20% above the
target so that the thermostat removes 20% of their thermal energy in one application."""
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, '/tmp/claude-115361/s/359166081400/scratchpad/espic/shim')
import numpy as np
from espic import ESPIC2D

def run(cool):
    pic = ESPIC2D(32, 32.0, 256, E_DP=3e-3, dt=0.1, seed=5, cool_every=100 if cool else 0)
    pic.set_uniform_field(0.05)
    pic.K_th_target = 0.8*pic.K_th_target            # first application removes 20%
    rows = []
    for i in range(400):
        d = pic.step(diag=True)
        rows.append([d[k] for k in ('t', 'W0', 'K_e', 'Q_in', 'Q_cool', 'budget_err', 'P_in')])
    return np.array(rows), pic

for cool in (False, True):
    r, pic = run(cool)
    def avg(col, a, b):
        return r[a:b, col].mean()
    print(f'cool = {cool}:  <W0> steps 20-83: {avg(1, 20, 83):.6e}   steps 120-183: {avg(1, 120, 183):.6e}   '
          f'steps 320-383: {avg(1, 320, 383):.6e}')
    print(f'            K_e before/after step 100: {r[98, 2]:.4f} / {r[102, 2]:.4f};  Q_cool = {r[-1, 4]:.4f};  '
          f'Q_in(end) = {r[-1, 3]:.6e};  budget_err(end) = {r[-1, 5]:+.2e}')
