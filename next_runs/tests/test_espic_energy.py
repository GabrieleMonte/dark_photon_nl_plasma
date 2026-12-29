"""
Energy accounting of the 2D electrostatic PIC (python/espic.py; RUN_PLAN.md E0): the new
diagnostics ENERGY_KEYS (U_int, Q_grid, Q_num, budget_res) against the old budget_err, and the
particle dynamics unchanged against HEAD.

CPU (default; espic.py needs cupy, so it runs here on a NumPy/numba stand-in for cupy whose
push_deposit is a line-by-line port of the CUDA kernel, the 5th accumulator included):
  1. HEAD and working tree, same settings (driven on resonance with thermostat and sorting; a
     sweep): particles, uniform mode and every old DIAG_KEYS series bit-identical.
  2. The work accounting closes: |budget_res| < 1e-3 Q_in(end) at every row, and
     budget_err = budget_res + Q_num + [U_grid - U_int](0..n) + thermostat centring.
  3. Undriven noisy box (few particles per cell, so the heating shows in 5000 steps): budget_err
     grows like Q_num (numerical heating), while budget_res stays at round-off.
  4. Checkpoint round trip mid-run: the references are restored and every key continues (to
     round-off: load_state re-deposits the density in another summation order, as in HEAD);
     a checkpoint written by HEAD loads, the old keys continue as in HEAD, and the
     accumulated Q_grid, Q_num, budget_res turn NaN.
GPU (--gpu, in the job test_espic_energy_gpu.sh; results in data/verification/e0_energy/):
  5. Pusher: from the same state, HEAD's and the working tree's kernel give bit-identical
     particles, step after step (the state is copied across before each step, since the atomic
     deposit makes GPU runs non-reproducible in the last bit).
  6. Reduced P1 (E_DP = 1e-4, P1's window +-2e-3 omega_pe, dx = 1, ppc = 256, dt = 0.1) in a
     box L = 128 swept 10x faster (wdot = 1e-7, 4e5 steps): the old residual budget_err/Q_in
     is of P1's order (the heating per unit Q_in does not depend on wdot at a fixed window),
     budget_res/Q_in << 1% (up to the time-centring term -dt^2 U_grid/2 of K = m v^- . v^+,
     which peaks with the turbulence), Q_num ~ budget_err. If the wall time allows, HEAD
     repeats the run for Q_in.
     Result, job 64160186 (2026-12-29): see data/verification/e0_energy/README.md.

Run: module load python/3.13-26.11.0; python next_runs/tests/test_espic_energy.py  (~2 min)
"""

import math
import os
import sys
import tempfile
import time
import types
from pathlib import Path

import numpy as np

from _sandbox import Checks, REPO, load_module, source

ESPIC = 'python/espic.py'
OLD_KEYS = ('t', 'W0', 'U_grid', 'K_e', 'K_i', 'P_in', 'Q_in', 'Q_cool', 'budget_err', 'nu_rms')
RES_TOL = 1e-3                # |budget_res|/Q_in(end) accepted

# GPU job: the reduced P1 sweep [omega_pe, 1/omega_pe, W_*]
GPU_CASE = {'N': 128, 'L': 128.0, 'ppc': 256, 'E_DP': 1e-4, 'wdot': 1e-7, 't_cross': 2e4,
            'dt': 0.1, 'seed': 0}
GPU_T_END = 4e4
GPU_DIAG_EVERY = 20           # as P1 (diag_every = max(10, n_total//2e5))
GPU_WALL_BUDGET = 38*60.0     # [s] of the 45 min job; HEAD repeats the sweep only within it
OUT_DIR = Path(os.environ.get('E0_OUT_DIR') or REPO/'data'/'verification'/'e0_energy')


# ---- CPU stand-in for cupy ------------------------------------------
def fake_cupy():
    """Module 'cupy' forwarding to numpy, with a numba port of push_deposit."""
    import numba as nb

    cp = types.ModuleType('cupy')

    class Arr(np.ndarray):
        def get(self):
            return np.asarray(self)

    @nb.njit(cache=False)
    def push(x, y, vx, vy, Ex, Ey, dens, acc, n, N, Ny, inv_dx, L, Ly, qm_dt, ex0, ey0, dt):
        s_vx, s_vy, s_v2, s_vv, s_ev = 0.0, 0.0, 0.0, 0.0, 0.0
        for i in range(n):
            gx, gy = x[i]*inv_dx, y[i]*inv_dx
            ix, iy = int(math.floor(gx)), int(math.floor(gy))
            fx, fy = gx - ix, gy - iy
            ix, iy = ((ix % N) + N) % N, ((iy % Ny) + Ny) % Ny
            jx, jy = (ix + 1) % N, (iy + 1) % Ny
            w00, w10, w01, w11 = (1 - fx)*(1 - fy), fx*(1 - fy), (1 - fx)*fy, fx*fy
            a, b, c, d = ix*Ny + iy, jx*Ny + iy, ix*Ny + jy, jx*Ny + jy
            exp_ = w00*Ex[a] + w10*Ex[b] + w01*Ex[c] + w11*Ex[d]
            eyp_ = w00*Ey[a] + w10*Ey[b] + w01*Ey[c] + w11*Ey[d]

            ux, uy = vx[i], vy[i]
            nx, ny = ux + qm_dt*(exp_ + ex0), uy + qm_dt*(eyp_ + ey0)
            vx[i], vy[i] = nx, ny
            xn, yn = x[i] + dt*nx, y[i] + dt*ny
            xn -= L*math.floor(xn/L)
            yn -= Ly*math.floor(yn/Ly)
            x[i], y[i] = xn, yn

            gx, gy = xn*inv_dx, yn*inv_dx
            ix, iy = int(math.floor(gx)), int(math.floor(gy))
            fx, fy = gx - ix, gy - iy
            ix, iy = ((ix % N) + N) % N, ((iy % Ny) + Ny) % Ny
            jx, jy = (ix + 1) % N, (iy + 1) % Ny
            dens[ix*Ny + iy] += (1 - fx)*(1 - fy)
            dens[jx*Ny + iy] += fx*(1 - fy)
            dens[ix*Ny + jy] += (1 - fx)*fy
            dens[jx*Ny + jy] += fx*fy

            s_vx += nx
            s_vy += ny
            s_v2 += nx*nx + ny*ny
            s_vv += ux*nx + uy*ny
            s_ev += exp_*(ux + nx) + eyp_*(uy + ny)
        acc[0] += s_vx
        acc[1] += s_vy
        acc[2] += s_v2
        acc[3] += s_vv
        if acc.shape[0] > 4:                  # HEAD's kernel has four accumulators
            acc[4] += s_ev

    class RawKernel:
        def __init__(self, src, name):
            if name != 'push_deposit':
                raise ValueError(f'no CPU port of kernel {name!r}')

        def __call__(self, grid, block, args):
            (x, y, vx, vy, Ex, Ey, dens, acc, n, N, Ny, inv_dx, L, Ly, qm_dt, ex0, ey0,
             dt) = args
            push(x, y, vx, vy, np.ascontiguousarray(Ex).reshape(-1),
                 np.ascontiguousarray(Ey).reshape(-1), dens.reshape(-1), acc, int(n), int(N),
                 int(Ny), float(inv_dx), float(L), float(Ly), float(qm_dt), float(ex0),
                 float(ey0), float(dt))

    for name in ('fft', 'random', 'float64', 'int64', 'floor', 'sqrt', 'sin', 'abs', 'argsort',
                 'bincount', 'asarray', 'ascontiguousarray'):
        setattr(cp, name, getattr(np, name))
    cp.zeros = lambda shape, dtype=np.float64: np.zeros(shape, dtype=dtype).view(Arr)
    cp.asnumpy = np.asarray
    cp.RawKernel = RawKernel
    return cp


def load_espic(tmp, version):
    """Import python/espic.py of 'head' or 'work' as its own module."""
    path = Path(tmp) / f'espic_{version}.py'
    path.write_text(source(ESPIC, version))
    return load_module(path, f'espic_{version}')


# ---- helpers ----------------------------------------------------------
def run_series(pic, n_steps, diag_every, keys):
    """Advance n_steps; return the diagnostic rows as arrays (keys present in the rows)."""
    out = {key: [] for key in keys}
    for _ in range(n_steps):
        d = pic.step(diag=(pic.step_count % diag_every == 0))
        if d is not None:
            for key in keys:
                out[key].append(d[key])
    return {key: np.array(val) for key, val in out.items()}


def state_of(pic, xp):
    """Particles, uniform mode and accumulators as numpy arrays."""
    arrays = {f'{name}_{key}': xp.asnumpy(s[key]) for name, s in pic.sp.items()
              for key in ('x', 'y', 'vx', 'vy')}
    arrays.update(E0=np.array(pic.E0), Q_in=np.array(pic.Q_in), Q_cool=np.array(pic.Q_cool))
    return arrays


def same(a, b):
    """Bitwise equality of two dicts of arrays (NaN equal to NaN)."""
    return set(a) == set(b) and all(np.array_equal(a[k], b[k], equal_nan=True) for k in a)


def closure_line(d):
    """Old and new end-of-run residuals relative to Q_in(end)."""
    Q = d['Q_in'][-1]
    return (f'Q_in = {Q:.4e}, budget_err/Q_in = {d["budget_err"][-1]/Q:+.3e}, '
            f'Q_num/Q_in = {d["Q_num"][-1]/Q:+.3e}, max|budget_res|/Q_in = '
            f'{np.abs(d["budget_res"]).max()/Q:.2e}')


# ---- CPU tests ----------------------------------------------------------
def cpu_tests(check):
    sys.modules['cupy'] = fake_cupy()
    with tempfile.TemporaryDirectory() as tmp:
        head, work = load_espic(tmp, 'head'), load_espic(tmp, 'work')
        keys_new = work.DIAG_KEYS

        # 1. HEAD vs working tree, bit for bit
        cases = {'resonant + thermostat + sort': dict(N=32, L=32.0, ppc=64, E_DP=0.01,
                                                      cool_every=20, sort_every=50, seed=3),
                 'sweep': dict(N=32, L=32.0, ppc=64, E_DP=0.01, wdot=1e-4, t_cross=100.0,
                               seed=4)}
        runs = {}
        for label, kw in cases.items():
            pics = {'head': head.ESPIC2D(**kw), 'work': work.ESPIC2D(**kw)}
            series = {'head': run_series(pics['head'], 2000, 10, OLD_KEYS),
                      'work': run_series(pics['work'], 2000, 10, keys_new)}
            runs[label] = series['work']
            old_of_work = {key: series['work'][key] for key in OLD_KEYS}
            check(same(series['head'], old_of_work)
                  and same(state_of(pics['head'], sys.modules['cupy']),
                       state_of(pics['work'], sys.modules['cupy'])),
                  f'{label}: particles, E0, Q_in, Q_cool and old DIAG_KEYS bit-identical to '
                  f'HEAD after 2000 steps')

        # 2. Closure of the work accounting, and the decomposition of budget_err
        for label, d in runs.items():
            Q = d['Q_in'][-1]
            res = np.abs(d['budget_res']).max()/Q
            split = d['budget_err'] - d['budget_res'] - d['Q_num'] \
                - ((d['U_grid'] - d['U_grid'][0]) - (d['U_int'] - d['U_int'][0]))
            check(res < RES_TOL, f'{label}: work accounting closes', closure_line(d))
            check(np.abs(split).max() < 1e-12*max(1.0, Q) + 1e-12,
                  f'{label}: budget_err = budget_res + Q_num + [U_grid - U_int](0..n)',
                  f'max deviation {np.abs(split).max():.1e}')

        # 3. Undriven: the old residual is numerical heating. At dx = 1 the heating (~1e-7 to
        #    1e-6 W_* omega_pe) is buried in the noise of a box this size within 5000 steps;
        #    dx = 4 lambda_De (finite-grid instability) heats by order one instead.
        pic = work.ESPIC2D(N=16, L=64.0, ppc=16, E_DP=0.0, seed=5)
        d = run_series(pic, 5000, 10, keys_new)
        K0 = d['K_e'][0] + d['K_i'][0]
        check(d['budget_err'][-1] > 0.01*K0
              and 0.8 < d['Q_num'][-1]/d['budget_err'][-1] < 1.25
              and np.abs(d['budget_res']).max() < 1e-2*d['Q_num'][-1],
              'undriven, dx = 4: budget_err is the numerical heating Q_num, budget_res ~ 0',
              f'budget_err = {d["budget_err"][-1]:.4f}, Q_num = {d["Q_num"][-1]:.4f}, '
              f'max|budget_res| = {np.abs(d["budget_res"]).max():.1e} W_* at t = 500; '
              f'K(0) = {K0:.3f}')

        # 4. Checkpoints
        kw = cases['resonant + thermostat + sort']
        ref = work.ESPIC2D(**kw)
        d_ref = run_series(ref, 1000, 10, keys_new)
        part = work.ESPIC2D(**kw)
        d_a = run_series(part, 500, 10, keys_new)
        ckpt = Path(tmp)/'mid.ckpt.npz'
        part.save_state(ckpt)
        resumed = work.ESPIC2D(**kw)
        resumed.load_state(ckpt)
        refs = ('Q_grid', 'Q_grid_ref', 'Q_cool_res_ref', 'U_int0', 'E_part0')
        restored = all(getattr(resumed, key) == getattr(part, key) for key in refs)
        d_b = run_series(resumed, 500, 10, keys_new)
        # load_state re-deposits the density with bincount (another summation order than the
        # kernel), so a resumed run differs in the last bit, in HEAD as here
        dev = max(np.abs(d_b[key] - d_ref[key][50:]).max() for key in keys_new)
        check(restored and dev < 1e-12*d_ref['Q_in'][-1],
              'checkpoint round trip: references restored exactly, all keys continue',
              f'largest deviation from the uninterrupted run {dev:.1e} W_* (round-off)')

        olds = {'head': head.ESPIC2D(**kw), 'work': work.ESPIC2D(**kw)}
        run_series(olds['head'], 500, 10, OLD_KEYS)
        olds['head'].save_state(ckpt)
        for pic in olds.values():
            pic.load_state(ckpt)
        d_h = run_series(olds['head'], 500, 10, OLD_KEYS)
        d_w = run_series(olds['work'], 500, 10, keys_new)
        check(same(d_h, {key: d_w[key] for key in OLD_KEYS})
              and all(np.isnan(d_w[key]).all() for key in ('Q_grid', 'Q_num', 'budget_res'))
              and np.isfinite(d_w['U_int']).all(),
              'HEAD checkpoint: old keys continue as in HEAD (bit-identical), the accumulated '
              'Q_grid, Q_num, budget_res are NaN, U_int finite')
    del sys.modules['cupy']


# ---- GPU tests ----------------------------------------------------------
def gpu_tests(check):
    import cupy as cp
    t_start = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        head, work = load_espic(tmp, 'head'), load_espic(tmp, 'work')

        # 5. Pusher: same state in, same particles out
        kw = dict(N=64, L=64.0, ppc=64, E_DP=0.01, seed=1)
        pics = {'head': head.ESPIC2D(**kw), 'work': work.ESPIC2D(**kw)}
        n_equal, dQ = 0, 0.0
        for _ in range(200):
            src, dst = pics['head'], pics['work']
            for name, s in src.sp.items():
                for key in ('x', 'y', 'vx', 'vy', 'dens'):
                    dst.sp[name][key] = s[key].copy()
            dst.E0, dst.u_mean = src.E0.copy(), {k: v.copy() for k, v in src.u_mean.items()}
            dst.t, dst.step_count, dst.Q_in = src.t, src.step_count, src.Q_in
            for pic in pics.values():
                pic.step(diag=True)
            states = {key: state_of(pic, cp) for key, pic in pics.items()}
            n_equal += same(*({k: v for k, v in st.items() if k[:2] in ('e_', 'i_')}
                              for st in states.values()))
            dQ = max(dQ, abs(pics['work'].Q_in/pics['head'].Q_in - 1))
        check(n_equal == 200, 'GPU pusher: particles bit-identical to HEAD from the same state',
              f'{n_equal}/200 steps; Q_in agrees to {dQ:.1e} (atomic sums)')
        del pics

        # 6. Reduced P1 sweep, working tree
        out = {}
        for version, module in (('work', work), ('head', head)):
            elapsed = time.time() - t_start
            if version == 'head' and elapsed + 1.1*out['wall_work'] > GPU_WALL_BUDGET:
                print(f'  INFO: HEAD repeat skipped (elapsed {elapsed:.0f} s, one run '
                      f'{out["wall_work"]:.0f} s, budget {GPU_WALL_BUDGET:.0f} s)', flush=True)
                break
            pic = module.ESPIC2D(GPU_CASE['N'], GPU_CASE['L'], GPU_CASE['ppc'],
                                 GPU_CASE['E_DP'], wdot=GPU_CASE['wdot'],
                                 t_cross=GPU_CASE['t_cross'], dt=GPU_CASE['dt'],
                                 seed=GPU_CASE['seed'])
            cp.cuda.Device().synchronize()
            t0 = time.time()
            d = pic.run(GPU_T_END, diag_every=GPU_DIAG_EVERY, progress_every=50000)
            cp.cuda.Device().synchronize()
            wall = time.time() - t0
            n_steps = int(round(GPU_T_END/GPU_CASE['dt']))
            out[f'wall_{version}'] = wall
            out[f'ns_{version}'] = wall/(n_steps*2*pic.n_part)*1e9
            for key, val in d.items():
                out[f'{version}_{key}' if version == 'head' else key] = np.array(val)
            print(f'  {version}: {wall:.0f} s, {out[f"ns_{version}"]:.3f} ns per particle-step',
                  flush=True)
            np.savez(OUT_DIR / 'e0_energy_L128_wdot1e-07_seed0.npz',
                     **{f'par_{k}': v for k, v in GPU_CASE.items()}, par_T_end=GPU_T_END,
                     par_diag_every=GPU_DIAG_EVERY, Omega_res=pic.Omega_res, **out)
            del pic
            cp.get_default_memory_pool().free_all_blocks()

    Q = out['Q_in'][-1]
    Q_lin = np.pi*GPU_CASE['E_DP']**2/(2*GPU_CASE['wdot'])
    print(f'  reduced P1: f = Q_in/Q_lin = {Q/Q_lin:.4f}; {closure_line(out)}', flush=True)
    t, err = out['t'], out['budget_err']
    pre = t < 0.25*GPU_T_END                              # before any absorption
    rate = np.polyfit(t[pre], err[pre], 1)[0]
    print(f'  heating rate before the crossing (fit of budget_err, t < {0.25*GPU_T_END:.0f}): '
          f'{rate:.3e} W_* omega_pe; P1: 1.17e-7', flush=True)
    check(0.01 < err[-1]/Q < 0.2, 'old residual budget_err/Q_in of P1\'s order (4.9%)',
          f'{err[-1]/Q:.4f}')
    # K = m v^- . v^+ lies below the mean of m |v^-|^2 and m |v^+|^2 by m <|dv|^2>/2 =
    # dt^2 <E_p^2>/2 (electrons), so budget_res carries -dt^2 U/2 (bounded, not secular)
    centred = out['budget_res'] + 0.5*GPU_CASE['dt']**2*out['U_grid']
    check(abs(out['budget_res'][-1])/Q < RES_TOL and np.abs(centred).max()/Q < RES_TOL,
          'new residual budget_res/Q_in << 1% (at the end; at every row after the time-'
          'centring term -dt^2 U_grid/2)',
          f'end {out["budget_res"][-1]/Q:+.2e}, max {np.abs(out["budget_res"]).max()/Q:.2e}, '
          f'max after centring {np.abs(centred).max()/Q:.2e}')
    check(abs(out['Q_num'][-1] - err[-1]) < 0.1*abs(err[-1]),
          'the old residual is the numerical heating Q_num',
          f'Q_num/budget_err = {out["Q_num"][-1]/err[-1]:.4f}')
    if 'head_Q_in' in out:
        dQ = out['head_Q_in'][-1]/Q - 1
        print(f'  INFO: Q_in(end) HEAD/work - 1 = {dQ:+.2e} (independent GPU runs: the atomic '
              f'deposit is not reproducible in the last bit and the turbulence amplifies it)',
              flush=True)


if __name__ == '__main__':
    check = Checks('espic energy accounting (E0)' + (' [GPU]' if '--gpu' in sys.argv else ''))
    if '--gpu' in sys.argv:
        gpu_tests(check)
    else:
        cpu_tests(check)
    check.done()
