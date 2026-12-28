"""Smoke test of the CPU shim: energy budget and timing on a tiny undriven box."""
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/tmp/claude-115361/s/359166081400/scratchpad/espic/shim')
import numpy as np
from espic import ESPIC2D
pic = ESPIC2D(32, 32.0, 64, E_DP=0.0, dt=0.1, seed=1)
t0 = time.perf_counter()
out = pic.run(20.0, diag_every=10)
print('compile+run', time.perf_counter() - t0)
t0 = time.perf_counter()
out = pic.run(120.0, diag_every=50)
w = time.perf_counter() - t0
print(f'{w/1000/(2*pic.n_part)*1e9:.1f} ns per particle-step')
for k in ('t', 'W0', 'U_grid', 'K_e', 'K_i', 'budget_err'):
    print(k, np.array(out[k])[[0, -1]])
