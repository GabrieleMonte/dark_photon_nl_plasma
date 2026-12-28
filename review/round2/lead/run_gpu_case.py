"""
GPU verification runs for review/REVIEW_2.md (findings H1/M4, H2, M3).

Each case in CASES is one run of the repository's solver (python/zakharov.py, unmodified)
with the production model settings (mu, T_i/T_e, damping, seed noise 1e-12). Three groups:

  cont-*   A production 2D sweep continued from its archived final checkpoint to a detuning
           of 1.2e-2 omega_p after the crossing (H2: is the 2D deposit finished at the
           production end, where the 1D deposit is not?).
  rev-*    Reversed 2D sweeps on the grid of Zrev-2D, 3x and 10x slower (M3: does the reversed
           deposit stay near 0.34 or rise towards the slow-sweep limit?).
  heat-*   Compton-balanced heated sweeps with a relativistic shift at the settings of
           Zheat/Zrel (H1/M4: the quasi-static model at the heating and shift of the
           corrected and of the coded solution at z = 1e5, and at shift/linewidth 25).

Workflow: advance in chunks; after each chunk write a checkpoint and the diagnostics so far
to RUN_DIR, so an interrupted case resumes. A finished case leaves RUN_DIR/{case}.npz and is
skipped on rerun.

Units: x [lambda_De], t [1/omega_p], energies [W_* = n0 T_e/2], detuning [omega_p].

Usage: python run_gpu_case.py CASE [CASE ...]      (RUN_DIR from the environment: GPU_RUN_DIR)
"""
import os
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path('/global/u1/g/gab97/entity/dark_photon_nl_plasma')
sys.path.insert(0, str(REPO / 'python'))
from zakharov import DrivenZakharov, HeatedZakharov, savez_atomic        # noqa: E402

ARCHIVE = REPO / 'data' / 'raw' / 'zakharov'       # production checkpoints (read only)
RUN_DIR = Path(os.environ.get('GPU_RUN_DIR') or '.')
USE_GPU = os.environ.get('GPU_CASE_CPU', '') != '1'    # GPU_CASE_CPU=1: numpy, for smoke tests

WS0 = 1e-12                    # seed sideband energy [W_*]
THETA_TOL = 1e-4               # heated runs: operator rebuild tolerance (production value)
N_CHUNKS = 50                  # checkpoints per run
DIAG_EVERY = 20                # steps between diagnostic rows
PROGRESS_EVERY = 20000         # steps between progress lines

ZETA_ZH = 1.264e-3             # 2D linewidth at E_DP = 3e-4 [omega_p] (run_zakharov.py)
NU_R = 2e-4                    # Compton relaxation rate of the heated runs [omega_p]
HEAT_BASE = dict(ndim=2, N=768, L=1536.0, E_DP=3e-4, wdot=1e-8, t_cross=1.5*ZETA_ZH/1e-8,
                 T_end=4.5*ZETA_ZH/1e-8, dt=2.0)
REV_BASE = dict(ndim=2, N=256, L=512.0, E_DP=1e-4, dt=2.0)

# Keys: ndim, N, L [lambda_De], E_DP = v_q/v_th, wdot [omega_p^2], t_cross, T_end [1/omega_p],
# dt [1/omega_p]; optional seed, start (archived checkpoint to continue from) and heat
# (HeatedZakharov arguments: heat_capacity [W_*], relax_rate [omega_p], rel_shift [omega_p]).
CASES = {
    # --- H2: production sweeps continued to |Delta| = 1.2e-2 after the crossing ---
    'cont-Z2d-w1e-8': dict(ndim=2, N=512, L=1024.0, E_DP=1e-4, wdot=1e-8, t_cross=4e-3/1e-8,
                           T_end=1.6e-2/1e-8, dt=1.0,
                           start='zak2d_Edp1e-04_N512_L1024_nus0.5_wdot1e-08_seed0_v0.ckpt.npz'),
    'cont-Zrev-2D': dict(ndim=2, N=256, L=512.0, E_DP=1e-4, wdot=-1e-8, t_cross=2e-3/1e-8,
                         T_end=1.4e-2/1e-8, dt=1.0,
                         start='zak2d_Edp1e-04_N256_L512_nus0.5_wdot-1e-08_seed0_v0.ckpt.npz'),
    # --- M3: slower reversed sweeps, Delta from +2e-3 down to -4e-3 (3e-9) and -2e-3 (1e-9) ---
    'rev-w3e-9': dict(REV_BASE, wdot=-3e-9, t_cross=2e-3/3e-9, T_end=6e-3/3e-9),
    'rev-w1e-9': dict(REV_BASE, wdot=-1e-9, t_cross=2e-3/1e-9, T_end=4e-3/1e-9),
    # --- H1/M4: heated sweeps. D = 0.2330 f_heated/C is the mean heating without shift ---
    # heat-twin and heat-z1e5: heating and shift of the corrected solution at z = 1e5
    # (D = 1.114, sigma = 2.786); the twin has no shift and measures D.
    'heat-twin': dict(HEAT_BASE, heat=dict(heat_capacity=0.142, relax_rate=NU_R)),
    'heat-z1e5': dict(HEAT_BASE, heat=dict(heat_capacity=0.142, relax_rate=NU_R,
                                           rel_shift=2.786*ZETA_ZH)),
    # heat-coded: the point of the coded solution at z = 1e5 (D = 0.501, sigma = 3.315).
    'heat-coded': dict(HEAT_BASE, heat=dict(heat_capacity=0.290, relax_rate=NU_R,
                                            rel_shift=3.315*ZETA_ZH)),
    # heat-R25: Zheat-C10 (D = 7.29) with shift/linewidth 25, as the corrected z = 3e4 solution.
    'heat-R25': dict(HEAT_BASE, heat=dict(heat_capacity=0.025, relax_rate=NU_R,
                                          rel_shift=25.0*ZETA_ZH/7.289)),
    # --- smoke test of this driver (CPU, seconds) ---
    'smoke': dict(ndim=2, N=128, L=256.0, E_DP=3e-4, wdot=1e-6, t_cross=500.0, T_end=4000.0,
                  dt=2.0, heat=dict(heat_capacity=0.142, relax_rate=NU_R, rel_shift=3.5e-3)),
    'smoke-cont': dict(ndim=2, N=128, L=256.0, E_DP=3e-4, wdot=1e-6, t_cross=500.0,
                       T_end=4400.0, dt=2.0, start='smoke.ckpt.npz',
                       heat=dict(heat_capacity=0.142, relax_rate=NU_R, rel_shift=3.5e-3)),
}


def build_model(case):
    """Solver for one case, on the GPU unless GPU_CASE_CPU=1."""
    args = (case['ndim'], case['N'], case['L'], case['E_DP'])
    kwargs = dict(wdot=case['wdot'], t_cross=case['t_cross'], use_gpu=USE_GPU)
    if 'heat' in case:
        return HeatedZakharov(*args, theta_tol=THETA_TOL, **case['heat'], **kwargs)
    return DrivenZakharov(*args, **kwargs)


def start_checkpoint(name, case):
    """Path of the checkpoint a continued case starts from; RUN_DIR first, then the archive."""
    for folder in (RUN_DIR, ARCHIVE):
        path = folder / case['start']
        if path.exists():
            return path
    raise FileNotFoundError(f'{name}: start checkpoint {case["start"]} not in {RUN_DIR} or '
                            f'{ARCHIVE}')


def run_case(name):
    """Run one case to its T_end with chunked checkpoints; return the path of its table."""
    if name not in CASES:
        raise ValueError(f'unknown case {name!r}; cases are {sorted(CASES)}')
    case = CASES[name]
    out_table = RUN_DIR / f'{name}.npz'
    out_ckpt = RUN_DIR / f'{name}.ckpt.npz'
    out_part = RUN_DIR / f'{name}_part.npz'
    if out_table.exists():
        print(f'{name}: done already, skipping', flush=True)
        return out_table

    model = build_model(case)
    keys = model.diag_keys
    if out_ckpt.exists() and out_part.exists():
        model.load_state(out_ckpt)
        part = np.load(out_part)
        diag = {key: list(part[key]) for key in keys}
        print(f'{name}: resumed at t = {model.t:.1f}', flush=True)
    elif 'start' in case:
        path = start_checkpoint(name, case)
        model.load_state(path)
        diag = {key: [] for key in keys}
        print(f'{name}: continued from {path.name} at t = {model.t:.1f}, Q_in = '
              f'{model.Q_in:.6f}', flush=True)
    else:
        model.seed_noise(WS0, seed=case.get('seed', 0))
        diag = {key: [] for key in keys}

    T_end, dt = case['T_end'], case['dt']
    if not T_end > model.t:
        raise ValueError(f'{name}: T_end = {T_end} is not after t = {model.t}')
    t_first = model.t if not diag['t'] else None
    backend = 'numpy' if model.xp is np else 'cupy'
    chunk_steps = max(DIAG_EVERY, int(round(T_end/dt))//N_CHUNKS)
    print(f'{name}: backend = {backend}, N = {case["N"]}, dt = {dt}, steps left = '
          f'{int(round((T_end - model.t)/dt))}, heat = {case.get("heat")}', flush=True)
    wall0 = time.time()

    # --- Chunked advance with checkpoints: every step has length dt ---
    while model.t < T_end - 0.5*dt:
        steps_left = int(round((T_end - model.t)/dt))
        steps_now = min(chunk_steps, steps_left)
        chunk = model.run(model.t + steps_now*dt, dt, diag_every=DIAG_EVERY,
                          progress_every=PROGRESS_EVERY)
        for key in keys:
            diag[key].extend(chunk[key])
        model.save_state(out_ckpt)
        savez_atomic(out_part, **{key: np.array(val) for key, val in diag.items()})
        delta = case['wdot']*(model.t - case['t_cross'])               # detuning [omega_p]
        print(f'  checkpoint t = {model.t:.1f}, Delta = {delta:+.3e}, Q_in = '
              f'{diag["Q_in"][-1]:.5f}, budget_err = {diag["budget_err"][-1]:.2e} '
              f'[{time.time() - wall0:.0f} s]', flush=True)

    # --- Save: diagnostics plus every setting that defines the run ---
    settings = {key: val for key, val in case.items() if key not in ('heat', 'start')}
    settings.update(case.get('heat', {}))
    settings['seed'] = case.get('seed', 0)
    settings['start'] = case.get('start', '')
    settings['Q_lin'] = np.pi*case['E_DP']**2/(2*abs(case['wdot']))
    savez_atomic(out_table, **{key: np.array(val) for key, val in diag.items()},
                 **{f'par_{key}': val for key, val in settings.items()})
    out_part.unlink()
    f_end = diag['Q_in'][-1]/settings['Q_lin']
    print(f'{name}: wrote {out_table} in {time.time() - wall0:.0f} s; f = Q_in/Q_lin = '
          f'{f_end:.4f}, budget_err/Q_in = {diag["budget_err"][-1]/diag["Q_in"][-1]:.1e}'
          + ('' if t_first is None else f' (this session started at t = {t_first:.1f})'),
          flush=True)
    return out_table


def main():
    names = sys.argv[1:]
    if not names:
        raise SystemExit(f'usage: python run_gpu_case.py CASE [CASE ...]; cases: {sorted(CASES)}')
    RUN_DIR.mkdir(parents=True, exist_ok=True)
    n_fail = 0
    for name in names:
        try:
            run_case(name)
        except Exception as exc:        # keep going; the checkpoint lets the case resume
            print(f'  [FAIL] {name}: {type(exc).__name__}: {exc}', flush=True)
            n_fail += 1
    print(f'{len(names) - n_fail}/{len(names)} cases finished', flush=True)
    sys.exit(1 if n_fail else 0)


if __name__ == '__main__':
    main()
