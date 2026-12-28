"""Dump the 2D and 3D detuning scans (raw npz, no analysis.py) and test the beat claim."""
import sys
from pathlib import Path
import numpy as np

RC = Path('/tmp/claude-115361/s/359166081400/scratchpad/audit/rc')
E = 1e-4
T_RUN = 3e4
for nd, name in ((2, 'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz'),
                 (3, 'detune_zak3d_Edp1e-04_N256_L512_nus0.5_seed1.npz')):
    d = np.load(RC/'data'/'detune'/name, allow_pickle=True)
    res = dict(d['results'].item())
    zr = float(d['zeta_ref']) if 'zeta_ref' in d.files else 6.9e-4
    print(f'--- {nd}D scan, zeta_ref = {zr:.4e}, files {d.files}')
    print(f'{"br":5s}{"x":>6s}{"P":>12s}{"P_err":>10s}{"trend":>8s}{"W0":>10s}{"nu_max":>8s}'
          f'{"g":>8s}{"beat_mean":>12s}{"W0_adiab":>10s}{"W0_sudden":>10s}')
    for key in sorted(res, key=lambda k: (k[0], k[1])):
        s = res[key]
        br, x = key
        D = x*zr
        g = 2*zr*s['P']/E**2
        # undamped linear mode, drive switched on at t = 0 at detuning D:
        # i dE/dt = (E_DP/2) exp(-i D t)  ->  P_in(t) = E^2 sin(D t)/(2 D)
        if D != 0:
            t1, t2 = 0.5*T_RUN, T_RUN
            beat = E**2*(np.cos(D*t1) - np.cos(D*t2))/(2*D**2*(t2 - t1))
            W0a, W0s = E**2/(4*D**2), E**2/(2*D**2)
        else:
            beat, W0a, W0s = np.nan, np.nan, np.nan
        print(f'{br:5s}{x:6.2f}{s["P"]:12.4e}{s["P_err"]:10.2e}{s["trend"]:8.2f}{s["W0"]:10.2e}'
              f'{s["nu_max"]:8.3f}{g:8.3f}{beat:12.4e}{W0a:10.2e}{W0s:10.2e}')
