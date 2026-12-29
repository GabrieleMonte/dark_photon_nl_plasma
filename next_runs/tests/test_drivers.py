"""
Regression and safeguard tests of the run drivers, CPU only, in scratch copies of the
repository (nothing is written into the repository).

python/run_zakharov.py (two tiny cases, 2D N = 32, L = 64, E_DP = 3e-4, wdot = 1e-7, T_end = 3e4,
dt = 2, 3 chunks each: one unheated, one heated with rel_shift; GPU switched off in the copy):
  1. HEAD and working tree write bit-identical .dat tables and snapshot files.
  2. A run stopped after its first checkpoint and resumed gives the same table as the
     uninterrupted one; the part file carries ckpt_t and ckpt_chunk.
  3. A part file older than its checkpoint (the cut between the two writes) stops the case with
     a RuntimeError naming both files, and the driver exits with status 1.
  4. A part file without ckpt_t (written before this change) resumes with a warning and gives
     the same table.
  5. ZAK_LABELS with no matching case raises (exit status 1) before any case starts.
  6. The new CASES have distinct tags; the existing cases' tags are unchanged against HEAD.
review/run_accumulated_shift.py (point 'Ttest' = the Zh point on N = 32, L = 64, wdot = 1e-7):
  7. HEAD and working tree write bit-identical outputs (ACC_R = 30).
  8. Stale part file: RuntimeError. Stop after a checkpoint and resume: bit-identical to HEAD
     stopped and resumed at the same point. Against the uninterrupted run the heated resume is
     not bit-identical in either version (operators rebuilt at the checkpoint theta, then
     amplified by the turbulence); the difference is printed as INFO.
python/run_espic.py (cannot run here: the PIC needs a GPU):
  9. case_tag of every HEAD case is unchanged; the new cases have distinct, new tags.
 10. check_resume_pair: matching pair passes, stale pair raises, old part file warns.
Run: module load python/3.13-26.11.0; python next_runs/tests/test_drivers.py  (~5 min)
"""

import contextlib
import io
import shutil
import tempfile
from pathlib import Path

import numpy as np

from _sandbox import Checks, REPO, make_tree, run_script, source

ZAK_FILES = ['python/zakharov.py', 'python/run_zakharov.py']
TEST_CASES = """CASES = [
    ('Ttest', 2, 32, 64.0, 3e-4, 1e-7, 1.5e4, 3e4, 2.0),
    ('Ttest', 2, 32, 64.0, 3e-4, 1e-7, 1.5e4, 3e4, 2.0,
     {'heat_capacity': 0.05, 'relax_rate': 2e-4, 'rel_shift': 0.01}),
    ('Tsweep', 2, 32, 64.0, 3e-4, 1e-7, 1.5e4, 3e4, 2.0),
"""
# Stop the process right after the part file of the chunk ending at t >= TEST_STOP_AT
STOP_ZAK = ("""        savez_atomic(out_part, ckpt_t=model.t, ckpt_chunk=n_ckpt,
                     **{key: np.array(val) for key, val in {**diag, **snaps}.items()})
""", """        savez_atomic(out_part, ckpt_t=model.t, ckpt_chunk=n_ckpt,
                     **{key: np.array(val) for key, val in {**diag, **snaps}.items()})
        if os.environ.get('TEST_STOP_AT') and model.t >= float(os.environ['TEST_STOP_AT']):
            os._exit(3)
""")
SWEEP_TAG = 'zak2d_Edp3e-04_N32_L64_nus0.5_wdot1e-07_seed0_v0'


def zak_tree(root, version, stop=False):
    patches = [('USE_GPU = True', 'USE_GPU = False'), ('CASES = [\n', TEST_CASES)]
    if stop:
        patches.append(STOP_ZAK)
    return make_tree(root, version, ZAK_FILES, {'python/run_zakharov.py': patches})


def same_npz(a, b):
    with np.load(a) as x, np.load(b) as y:
        return sorted(x.files) == sorted(y.files) and all(np.array_equal(x[k], y[k])
                                                          for k in x.files)


def exec_until_main(text, name):
    """Module namespace of a driver without its main loop."""
    head = text.split('# ---- main loop')[0]
    namespace = {'__file__': str(REPO / 'python' / name), '__name__': name}
    exec(compile(head, name, 'exec'), namespace)
    return namespace


check = Checks('run drivers: regression and resume safeguards')
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)

    # ---- 1. run_zakharov HEAD vs working tree ----
    dirs = {}
    for version in ('head', 'work'):
        root = zak_tree(tmp / f'zak_{version}', version)
        dirs[version] = tmp / f'run_{version}'
        code, out = run_script(root / 'python' / 'run_zakharov.py',
                               {'ZAK_LABELS': 'Ttest', 'DPNL_RUN_DIR': str(dirs[version])})
        check(code == 0, f'run_zakharov ({version}) finished with status 0', out.strip()
              .splitlines()[-1])
    names = sorted(p.name for p in dirs['work'].iterdir())
    same = names == sorted(p.name for p in dirs['head'].iterdir())
    for name in names:
        a, b = dirs['head'] / name, dirs['work'] / name
        same &= a.read_bytes() == b.read_bytes() if name.endswith('.dat') else same_npz(a, b)
    check(same and len(names) == 6, 'HEAD and working tree: tables, snapshots and final '
          'checkpoints identical',
          ', '.join(names))
    reference = dirs['work'] / f'{SWEEP_TAG}.dat'

    # ---- 2. stop after the first checkpoint, then resume ----
    stop_root = zak_tree(tmp / 'zak_stop', 'work', stop=True)
    work_root = tmp / 'zak_work'
    run_dir = tmp / 'run_resume'
    env = {'ZAK_LABELS': 'Tsweep', 'DPNL_RUN_DIR': str(run_dir)}
    code, _ = run_script(stop_root / 'python' / 'run_zakharov.py', {**env, 'TEST_STOP_AT': '1e4'})
    part = run_dir / f'{SWEEP_TAG}_part.npz'
    with np.load(part) as data:
        record = (float(data['ckpt_t']), int(data['ckpt_chunk']))
    check(code == 3 and record == (1e4, 1), 'stopped after chunk 1; part file records the '
          'checkpoint', f'(ckpt_t, ckpt_chunk) = {record}')
    shutil.copy(part, tmp / 'part_chunk1.npz')
    code, out = run_script(work_root / 'python' / 'run_zakharov.py', env)
    check(code == 0 and 'resumed at t = 10000.0' in out
          and (run_dir / f'{SWEEP_TAG}.dat').read_bytes() == reference.read_bytes(),
          'resumed run gives the table of the uninterrupted run (bit-identical)')

    # ---- 3. stale part file ----
    run_dir = tmp / 'run_stale'
    env = {'ZAK_LABELS': 'Tsweep', 'DPNL_RUN_DIR': str(run_dir)}
    run_script(stop_root / 'python' / 'run_zakharov.py', {**env, 'TEST_STOP_AT': '2e4'})
    shutil.copy(tmp / 'part_chunk1.npz', run_dir / f'{SWEEP_TAG}_part.npz')
    code, out = run_script(work_root / 'python' / 'run_zakharov.py', env)
    message = [line for line in out.splitlines() if '[FAIL]' in line]
    check(code == 1 and message and 't = 20000.000000' in message[0]
          and 't = 10000.000000' in message[0] and 'Delete both files' in message[0],
          'stale part file: case fails with the mismatch, driver exits 1',
          message[0].strip()[:160] + ' ...' if message else out[-300:])
    check(not (run_dir / f'{SWEEP_TAG}.dat').exists(), 'stale pair: no table written')

    # ---- 4. part file without the record (older driver) ----
    run_dir = tmp / 'run_old'
    env = {'ZAK_LABELS': 'Tsweep', 'DPNL_RUN_DIR': str(run_dir)}
    run_script(stop_root / 'python' / 'run_zakharov.py', {**env, 'TEST_STOP_AT': '2e4'})
    part = run_dir / f'{SWEEP_TAG}_part.npz'
    with np.load(part) as data:
        arrays = {k: data[k] for k in data.files if k not in ('ckpt_t', 'ckpt_chunk')}
    np.savez(part, **arrays)
    code, out = run_script(work_root / 'python' / 'run_zakharov.py', env)
    check(code == 0 and 'WARNING' in out and 'predates the checkpoint-time record' in out
          and (run_dir / f'{SWEEP_TAG}.dat').read_bytes() == reference.read_bytes(),
          'old part file: warning, then the same table')

    # ---- 5. no matching label ----
    code, out = run_script(work_root / 'python' / 'run_zakharov.py',
                           {'ZAK_LABELS': 'NoSuchLabel', 'DPNL_RUN_DIR': str(tmp / 'run_none')})
    check(code == 1 and 'ValueError: no cases with labels' in out and 'checkpoint' not in out,
          'ZAK_LABELS=NoSuchLabel: ValueError, status 1, no case started')

    # ---- 6. tags of run_zakharov CASES ----
    ns = {v: exec_until_main(source('python/run_zakharov.py', v), 'run_zakharov.py')
          for v in ('head', 'work')}

    def tags(n):
        return [n['case_tag'](c[1], c[2], c[3], c[4], c[5], {**n['DEFAULTS'], **(c[9] if
                len(c) > 9 else {})}) for c in n['CASES']]

    head_tags, work_tags = tags(ns['head']), tags(ns['work'])
    n_old = len(head_tags)
    new = work_tags[n_old:]
    check(work_tags[:n_old] == head_tags, f'run_zakharov: tags of the {n_old} existing cases '
          'unchanged')
    check(len(set(new)) == len(new) and not set(new) & set(head_tags),
          f'run_zakharov: {len(new)} new cases with distinct, new tags', '; '.join(
              f'{c[0]}: {t}' for c, t in zip(ns['work']['CASES'][n_old:], new)))

    # ---- 7-8. run_accumulated_shift ----
    acc_point = ("    'Zh': (3e-4, 1e-8,",
                 "    'Ttest': (3e-4, 1e-7, (-1.5*ZETA_3E4, 3*ZETA_3E4), ZETA_3E4, 32, 64.0, "
                 "2.0),\n"
                 "    'Zh': (3e-4, 1e-8,")
    acc_gpu = ('use_gpu=True', 'use_gpu=False')
    print_line = "    print(f'  t = {model.t:11.1f}  Q_in/Q_lin"
    stop_acc = (print_line,
                "    if os.environ.get('TEST_STOP_AT') and model.t >= "
                "float(os.environ['TEST_STOP_AT']):\n        os._exit(3)\n" + print_line)
    acc_files = ['python/zakharov.py', 'review/run_accumulated_shift.py']
    outs = {}
    for version in ('head', 'work', 'stop', 'head-stop'):
        stop = version.endswith('stop')
        root = make_tree(tmp / f'acc_{version}', 'head' if version.startswith('head') else
                         'work', acc_files, {'review/run_accumulated_shift.py':
                                             [acc_point, acc_gpu] + ([stop_acc] if stop else [])})
        outs[version] = root / 'review' / 'run_accumulated_shift.py'
    env = {'ACC_POINT': 'Ttest', 'ACC_R': '30', 'ACC_SEED': '0'}
    res = {}
    for version in ('head', 'work'):
        res[version] = tmp / f'acc_out_{version}'
        code, out = run_script(outs[version], {**env, 'ACC_OUT_DIR': str(res[version])})
        check(code == 0, f'run_accumulated_shift ({version}) finished', out.strip()
              .splitlines()[-2][:120])
    stem = 'acc_Ttest_R30_seed0'
    check(same_npz(res['head'] / f'{stem}.npz', res['work'] / f'{stem}.npz'),
          'run_accumulated_shift: HEAD and working tree outputs bit-identical')

    acc_dir = tmp / 'acc_out_resume'
    env_r = {**env, 'ACC_OUT_DIR': str(acc_dir)}
    code, _ = run_script(outs['stop'], {**env_r, 'TEST_STOP_AT': '1e4'})
    shutil.copy(acc_dir / f'{stem}_part.npz', tmp / 'acc_part_early.npz')
    code, _ = run_script(outs['stop'], {**env_r, 'TEST_STOP_AT': '2e4'})
    shutil.copy(acc_dir / f'{stem}_part.npz', tmp / 'acc_part_late.npz')
    shutil.copy(tmp / 'acc_part_early.npz', acc_dir / f'{stem}_part.npz')
    code, out = run_script(outs['work'], env_r)
    check(code == 1 and 'RuntimeError' in out and 'Delete both files' in out,
          'run_accumulated_shift: stale part file raises RuntimeError')
    # Resume comparison: a fresh run stopped once after t = 2e4, then resumed, in both versions
    acc_dir = tmp / 'acc_out_resume_work'
    env_r = {**env, 'ACC_OUT_DIR': str(acc_dir)}
    run_script(outs['stop'], {**env_r, 'TEST_STOP_AT': '2e4'})
    code, out = run_script(outs['work'], env_r)
    # A heated resume rebuilds the operators at the checkpoint's theta, while the
    # uninterrupted run keeps those of its last rebuild (within THETA_TOL): resumed runs agree
    # to that tolerance, not bit for bit, in HEAD as well. Compare with HEAD resumed alike.
    head_dir = tmp / 'acc_out_resume_head'
    env_h = {**env, 'ACC_OUT_DIR': str(head_dir)}
    run_script(outs['head-stop'], {**env_h, 'TEST_STOP_AT': '2e4'})
    code_h, _ = run_script(outs['head'], env_h)
    check(code == 0 and code_h == 0 and 'resumed at' in out
          and same_npz(acc_dir / f'{stem}.npz', head_dir / f'{stem}.npz'),
          'run_accumulated_shift: resumed run bit-identical to HEAD resumed at the same point')
    with np.load(acc_dir / f'{stem}.npz') as a, np.load(res['work'] / f'{stem}.npz') as b:
        dev = abs(a['Q_in'][-1]/b['Q_in'][-1] - 1)
    print(f'  [INFO] run_accumulated_shift: resumed vs uninterrupted run, final Q_in differs by '
          f'{dev:.1e} (operator rebuild at the checkpoint; same in HEAD)', flush=True)

    # ---- 9-10. run_espic ----
    esp = {v: exec_until_main(source('python/run_espic.py', v), 'run_espic.py')
           for v in ('head', 'work')}

    def esp_tags(n):
        out = []
        for c in n['CASES']:
            pars = {**n['DEFAULTS'], **(c[6] if len(c) > 6 else {})}
            out.append(n['case_tag'](c[1], c[2], c[5] if len(c) > 5 else 0, pars))
        return out

    head_tags, work_tags = esp_tags(esp['head']), esp_tags(esp['work'])
    n_old = len(head_tags)
    new = work_tags[n_old:]
    check(work_tags[:n_old] == head_tags, f'run_espic: tags of the {n_old} existing cases '
          'unchanged')
    check(len(set(new)) == len(new) == 4 and not set(new) & set(head_tags),
          'run_espic: new cases with distinct, new tags', '; '.join(
              f'{c[0]}: {t}' for c, t in zip(esp['work']['CASES'][n_old:], new)))

    crp = esp['work']['check_resume_pair']
    pair = tmp / 'esp_part.npz'
    np.savez(pair, ckpt_t=1234.5, ckpt_chunk=7, t=np.zeros(3))
    with np.load(pair) as part:
        ok = crp(Path('x.ckpt.npz'), pair, part, 1234.5) == 7
        try:
            crp(Path('x.ckpt.npz'), pair, part, 2000.0)
            ok = False
        except RuntimeError:
            pass
    np.savez(pair, t=np.zeros(3))
    buf = io.StringIO()
    with np.load(pair) as part, contextlib.redirect_stdout(buf):
        ok &= crp(Path('x.ckpt.npz'), pair, part, 10.0) == 0
    check(ok and 'WARNING' in buf.getvalue(),
          'run_espic check_resume_pair: match, mismatch (raises) and old file (warns)')

check.done()
