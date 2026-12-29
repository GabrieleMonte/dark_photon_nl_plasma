"""
CPU smoke test of review/run_self_limited.py (RUN_PLAN.md L1), in a scratch copy of the
repository, on tiny grids with a shortened schedule (bare rate 1e-7 instead of 1e-8, stall time
2e4 instead of 2e5). Physics numbers from these grids mean nothing; the test checks the logic.

  1. Ignited run (N = 32, L = 128, X_SW = 0, A_eff = 1): all three stages run; stage 1 ends at
     T1 (the bare detuning reaches X_SW), the shift is zero at the switch, the bare detuning is
     held in stage 2, stage 2 ends 'reached' (Delta_eff >= 1.5 zeta0), stage 3 ends at
     Delta_eff >= 3 zeta0; the drive phase is continuous at both switches; heat closes.
  2. The same run stopped right after the switch checkpoint and again inside stage 2, resumed
     twice: same stage record; c_core, c_wing and Q_in equal to the uninterrupted run within
     the operator-rebuild tolerance (a heated resume rebuilds at the checkpoint theta, as in
     every HeatedZakharov driver).
  3. A stale part file (older than the checkpoint) stops the run with a RuntimeError.
  4. Quiet run (N = 32, L = 64, X_SW = -0.3: this box does not ignite): warning at the switch,
     stage 2 ends 'quiet' after T_STALL.
  5. stage2_stalled on synthetic block means: fires only once every block of the last T_STALL
     is below 5% of the peak.
Run: module load python/3.13-26.11.0; python next_runs/tests/test_self_limited.py  (~3 min)
"""

import os
import shutil
import tempfile
from pathlib import Path

import numpy as np

from _sandbox import Checks, make_tree, run_script, source

FILES = ['python/zakharov.py', 'review/run_self_limited.py']
CKPT_WRITE = """    t_last_ckpt = model.t
"""
STOP = (CKPT_WRITE, CKPT_WRITE + "    if os.environ.get('TEST_STOP_AT') and model.t >= "
                                 "float(os.environ['TEST_STOP_AT']):\n        os._exit(3)\n")
BASE = {'SL_GPU': '0', 'SL_WDOT_FAST': '1e-7', 'SL_T_STALL': '2e4', 'SL_T_SMOOTH': '2e3',
        'SL_T_CKPT': '1e3', 'SL_T2_MAX': '1e5', 'SL_N': '32'}
LIT = {**BASE, 'SL_L': '128', 'SL_XSW': '0', 'SL_AEFF': '1'}
QUIET = {**BASE, 'SL_L': '64', 'SL_XSW': '-0.3', 'SL_AEFF': '3.3'}
STEM_LIT = 'sl_A1_dth0.03_x+0.00_N32_L128_wf1e-07_seed0'
ZETA0, WDOT = 1.264e-3, 1e-7

check = Checks('review/run_self_limited.py: CPU smoke test')
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    script = make_tree(tmp / 'work', 'work', FILES) / 'review' / 'run_self_limited.py'
    stop_script = (make_tree(tmp / 'stop', 'work', FILES, {'review/run_self_limited.py': [STOP]})
                   / 'review' / 'run_self_limited.py')

    # ---- 1. ignited run ----
    out_ref = tmp / 'ref'
    code, out = run_script(script, {**LIT, 'SL_OUT_DIR': str(out_ref)})
    check(code == 0, 'ignited run finished', out.strip().splitlines()[-2][:150])
    with np.load(out_ref / f'{STEM_LIT}.npz') as data:
        r = {k: data[k] for k in data.files}
    t, T1, t2 = r['t'], float(r['t_sw1']), float(r['t_sw2'])
    check(str(r['stage2_end']) == 'reached' and T1 < t2 < float(r['t_end']),
          'three stages, stage 2 ends at Delta_eff >= 1.5 zeta0',
          f't_sw1 = {T1:g}, t_sw2 = {t2:g}, t_end = {float(r["t_end"]):g}, '
          f'c_core = {float(r["c_core"]):.3f}, c_wing = {float(r["c_wing"]):.3f}')
    check(abs(T1 - (0.0 - (-1.5))*ZETA0/WDOT) <= float(r['dt']),
          'stage 1 ends when the bare detuning reaches X_SW', f'T1 = {T1:g}')
    stage2 = (t > T1) & (t <= t2)
    check(np.all(r['Delta_bare'][stage2] == r['Delta_bare'][stage2][0])
          and abs(r['Delta_eff'][t == T1][0] - r['Delta_bare'][t == T1][0]) == 0,
          'bare detuning held in stage 2; no shift at the switch')
    check(r['Delta_eff'][-1] >= 3*ZETA0 and r['Delta_eff'][t <= t2][-1] >= 1.5*ZETA0,
          'Delta_eff >= 1.5 zeta0 at the end of stage 2 and >= 3 zeta0 at the end',
          f'{r["Delta_eff"][t <= t2][-1]/ZETA0:.2f}, {r["Delta_eff"][-1]/ZETA0:.2f} zeta0')
    closure = float(r['heat_capacity'])*(r['theta'][-1] - 1)/r['Q_loss'][-1] - 1
    check(abs(closure) < 1e-4, 'heat closure C (theta - 1)/Q_loss - 1', f'{closure:+.1e}')

    # Phase continuity: the solver's phase on both sides of each switch
    ns = {'__file__': str(script), '__name__': 'sl_prefix'}
    saved = dict(os.environ)
    os.environ.update({**LIT, 'SL_OUT_DIR': str(tmp / 'unused')})
    try:
        prefix = source('review/run_self_limited.py', 'work').split('# ---- set up or resume')[0]
        exec(compile(prefix, 'run_self_limited_prefix', 'exec'), ns)
    finally:
        os.environ.clear()
        os.environ.update(saved)
    model = ns['SelfLimitedZakharov'](2, 8, 16.0, 3e-4, use_gpu=False)
    model.t2 = t2
    eps = 1e-6
    jumps = [abs(model.phase(ts + eps) - model.phase(ts - eps)) for ts in (T1, t2)]
    rates = [(model.phase(ts + eps) - model.phase(ts - eps))/(2*eps) for ts in (T1, t2)]
    check(max(jumps) < 1e-8 and all(abs(rate - model.Delta_bare(ts)) < 1e-6
                                    for rate, ts in zip(rates, (T1, t2))),
          'drive phase continuous, dphi/dt = Delta_bare at both switches',
          f'jumps {jumps[0]:.1e}, {jumps[1]:.1e} rad')

    # ---- 5. stall criterion on synthetic blocks (T1 from the prefix) ----
    T1p, Tsm, Tst = ns['T1'], ns['T_SMOOTH'], ns['T_STALL']
    n_blk = int(2*Tst/Tsm)
    high = {k: [1.0, 1] for k in range(n_blk)}
    low = {**{k: [1.0, 1] for k in range(n_blk//2)},
           **{k: [0.01, 1] for k in range(n_blk//2, n_blk)}}
    t_now = T1p + n_blk*Tsm
    check(not ns['stage2_stalled'](high, t_now) and ns['stage2_stalled'](low, t_now)
          and not ns['stage2_stalled'](low, T1p + 0.5*Tst),
          'stall criterion: fires for a power drop lasting T_STALL only')

    # ---- 2-3. stop at the switch and inside stage 2, then resume ----
    out_res = tmp / 'resume'
    env = {**LIT, 'SL_OUT_DIR': str(out_res)}
    code1, _ = run_script(stop_script, {**env, 'TEST_STOP_AT': str(T1)})
    with np.load(out_res / f'{STEM_LIT}_part.npz') as part:
        rec1 = (int(part['stage']), float(part['ckpt_t']), float(part['theta_sw']))
    shutil.copy(out_res / f'{STEM_LIT}_part.npz', tmp / 'part_switch.npz')
    t_mid = T1 + 0.5*(t2 - T1)
    code2, out2 = run_script(stop_script, {**env, 'TEST_STOP_AT': str(t_mid)})
    with np.load(out_res / f'{STEM_LIT}_part.npz') as part:
        rec2 = (int(part['stage']), float(part['ckpt_t']))
    check(code1 == 3 and rec1[:2] == (2, T1) and code2 == 3 and 'resumed in stage 2' in out2
          and rec2[0] == 2 and T1 < rec2[1] < t2,
          'stopped at the switch checkpoint and inside stage 2', f'{rec1}, {rec2}')

    shutil.copy(out_res / f'{STEM_LIT}_part.npz', tmp / 'part_mid.npz')
    shutil.copy(tmp / 'part_switch.npz', out_res / f'{STEM_LIT}_part.npz')
    code, out = run_script(script, env)
    check(code == 1 and 'RuntimeError' in out and 'Delete both files' in out,
          'stale part file: RuntimeError')
    shutil.copy(tmp / 'part_mid.npz', out_res / f'{STEM_LIT}_part.npz')
    code, out = run_script(script, env)
    with np.load(out_res / f'{STEM_LIT}.npz') as data:
        s = {k: data[k] for k in data.files}
    dev = {k: abs(float(s[k])/float(r[k]) - 1) for k in ('c_core', 'c_wing', 't_sw2')}
    dev['Q_in'] = abs(s['Q_in'][-1]/r['Q_in'][-1] - 1)
    check(code == 0 and str(s['stage2_end']) == str(r['stage2_end'])
          and float(s['t_sw1']) == T1 and max(dev.values()) < 1e-2,
          'resumed run matches the uninterrupted one',
          ', '.join(f'{k} {v:.1e}' for k, v in dev.items()))

    # ---- 4. quiet run ----
    out_q = tmp / 'quiet'
    code, out = run_script(script, {**QUIET, 'SL_OUT_DIR': str(out_q)})
    stems = sorted(out_q.glob('sl_*.npz'))
    end = ''
    if stems:
        with np.load(stems[0]) as data:
            end = str(data['stage2_end'])
    check(code == 0 and 'WARNING' in out and end == 'quiet',
          'non-igniting box: warning at the switch, stage 2 ends \'quiet\'', f'{end!r}')

check.done()
