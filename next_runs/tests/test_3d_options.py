"""
Test of the 3D options of review/run_ramp_hold.py (RH_NDIM) and review/run_offresonance_long.py
(LONG_NDIM), CPU only, in scratch copies of the repository. The production grids (N = 256) are
too large for the CPU, so both copies of a comparison get the same patch to a small grid or a
shorter ramp; everything else is the script as committed (HEAD) or as edited (working tree).

  1. run_ramp_hold.py, 2D default (RH_NDIM unset), ramp start patched from -6 to -2 zeta_ref
     in both copies, RH_L = 32 (N = 16), RH_X = -1.0, RH_T = 2000: HEAD and working tree write
     the same file name with bit-identical contents.
  2. run_ramp_hold.py with RH_NDIM=3 (same patch, RH_L = 32, RH_X = -1.12): runs, writes
     rhold3d_x-1.12_L32_seed1.npz with zeta_ref = 4.64e-4, seed 1, dt = 2 spacing.
  3. run_offresonance_long.py, 2D cold branch, grid patched to N = 32, L = 64 in both copies,
     LONG_T = 3e4: HEAD and working tree bit-identical, same file name.
  4. run_offresonance_long.py with LONG_NDIM=3, grid patched to N = 16, L = 32: the hot state is
     found in next_runs/checkpoints/ when data/raw/zakharov/ lacks it (a small stand-in
     checkpoint), the run writes long3d_hot_x+0.50.npz; without any checkpoint it stops with
     FileNotFoundError naming both places.
  5. The unpatched working-tree script resolves the 3D hot state of this repository (the Z3long
     checkpoint) to an existing file.
Run: module load python/3.13-26.11.0; python next_runs/tests/test_3d_options.py  (~4 min)
"""

import os
import tempfile
from pathlib import Path

import numpy as np

from _sandbox import Checks, REPO, load_module, make_tree, run_script, source

RH = 'review/run_ramp_hold.py'
LONG = 'review/run_offresonance_long.py'
SHORT_RAMP = ('X_START, X_SLOW = -6.0, -1.5', 'X_START, X_SLOW = -2.0, -1.5')
GRID_2D = ('N, L, E_DP = 256, 512.0, 1e-4', 'N, L, E_DP = 32, 64.0, 1e-4')
GRID_3D = ('N, L, E_DP = 256, 512.0, 1e-4', 'N, L, E_DP = 16, 32.0, 1e-4')
NUMPY = ('use_gpu=True', 'use_gpu=False')


def same_npz(a, b):
    with np.load(a) as x, np.load(b) as y:
        return sorted(x.files) == sorted(y.files) and all(np.array_equal(x[k], y[k])
                                                          for k in x.files)


check = Checks('3D options of run_ramp_hold.py and run_offresonance_long.py')
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)

    # ---- 1. ramp-hold, 2D, HEAD vs working tree ----
    files = {}
    for version in ('head', 'work'):
        root = make_tree(tmp / f'rh_{version}', version, ['python/zakharov.py', RH],
                         {RH: [SHORT_RAMP, NUMPY]})
        code, out = run_script(root / RH, {'RH_L': '32', 'RH_X': '-1.0', 'RH_T': '2000'})
        files[version] = sorted((root / 'review' / 'out').glob('*.npz'))
        check(code == 0, f'run_ramp_hold 2D ({version}) finished', out.strip().splitlines()[-1])
    names = [[p.name for p in files[v]] for v in ('head', 'work')]
    check(names[0] == names[1] == ['rhold_x-1.00_L32_seed0.npz']
          and same_npz(files['head'][0], files['work'][0]),
          'run_ramp_hold 2D: same file name, bit-identical contents', names[1][0])

    # ---- 2. ramp-hold, 3D ----
    root = tmp / 'rh_work'
    code, out = run_script(root / RH, {'RH_NDIM': '3', 'RH_L': '32', 'RH_X': '-1.12',
                                       'RH_T': '2000'})
    path = root / 'review' / 'out' / 'rhold3d_x-1.12_L32_seed1.npz'
    ok = code == 0 and path.exists()
    if ok:
        with np.load(path) as data:
            ok = (float(data['zeta_ref']) == 4.64e-4 and int(data['seed']) == 1
                  and int(data['N']) == 16 and np.allclose(np.diff(data['t'])[:5], 20.0))
    check(ok, 'run_ramp_hold 3D: rhold3d file, zeta_ref 4.64e-4, seed 1, dt 2',
          out.strip().splitlines()[-2][:120])

    # ---- 3. off-resonance long, 2D cold, HEAD vs working tree ----
    outs = {}
    for version in ('head', 'work'):
        root = make_tree(tmp / f'long_{version}', version, ['python/zakharov.py', LONG],
                         {LONG: [GRID_2D, NUMPY]})
        code, out = run_script(root / LONG, {'LONG_BRANCH': 'cold', 'LONG_X': '-1.0',
                                             'LONG_T': '3e4'})
        outs[version] = sorted((root / 'review' / 'out').glob('*.npz'))
        check(code == 0, f'run_offresonance_long 2D cold ({version}) finished')
    check([p.name for p in outs['head']] == [p.name for p in outs['work']]
          == ['long_cold_x-1.00.npz'] and same_npz(outs['head'][0], outs['work'][0]),
          'run_offresonance_long 2D: same file name, bit-identical contents')

    # ---- 4. off-resonance long, 3D hot state lookup ----
    root = make_tree(tmp / 'long3d', 'work', ['python/zakharov.py', LONG], {LONG: [GRID_3D, NUMPY]})
    code, out = run_script(root / LONG, {'LONG_NDIM': '3', 'LONG_BRANCH': 'hot', 'LONG_X': '0.5',
                                         'LONG_T': '1.5e4'})
    check(code == 1 and 'FileNotFoundError' in out and 'next_runs/checkpoints' in out,
          'no 3D hot state anywhere: FileNotFoundError naming both places')
    zk = load_module(root / 'python' / 'zakharov.py', 'zakharov_long3d')
    stand_in = zk.DrivenZakharov(3, 16, 32.0, 1e-4, use_gpu=False)
    stand_in.seed_noise(1e-6, seed=1)
    stand_in.run(400, 2.0)
    ckpt_dir = root / 'next_runs' / 'checkpoints'
    ckpt_dir.mkdir(parents=True)
    stand_in.save_state(ckpt_dir / 'zak3d_Edp1e-04_N16_L32_nus0.5_wdot0e+00_seed1_v0.ckpt.npz')
    code, out = run_script(root / LONG, {'LONG_NDIM': '3', 'LONG_BRANCH': 'hot', 'LONG_X': '0.5',
                                         'LONG_T': '1.5e4'})
    path = root / 'review' / 'out' / 'long3d_hot_x+0.50.npz'
    ok = code == 0 and path.exists()
    if ok:
        with np.load(path) as data:
            ok = float(data['zeta_ref']) == 4.64e-4 and abs(data['t'][0] - 20.0) < 1e-12
    check(ok, '3D hot state found in next_runs/checkpoints/; long3d file written, clock reset',
          out.strip().splitlines()[-2][:120] if code == 0 else out[-300:])

    # ---- 5. the real script's 3D hot-state path in this repository ----
    saved = dict(os.environ)
    os.environ.update({'LONG_NDIM': '3', 'LONG_BRANCH': 'hot', 'LONG_X': '0.5'})
    try:
        ns = {'__file__': str(REPO / LONG), '__name__': 'long_prefix'}
        exec(compile(source(LONG, 'work').split('# ---- run')[0], 'long_prefix', 'exec'), ns)
    finally:
        os.environ.clear()
        os.environ.update(saved)
    hot = Path(ns['HOT_CKPT'])
    size = hot.stat().st_size if hot.exists() else 0
    check(hot.exists() and size > 1e9, 'repository: 3D hot state resolves to an existing file',
          f'{hot.relative_to(REPO)} ({size/1e9:.2f} GB)')

check.done()
