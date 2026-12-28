"""
Extended-window 1D swept runs for finding H2 of review/REVIEW_2.md.

Repeats a production 1D sweep of the driven Zakharov model with the repository's solver and
the production settings (E_DP = 1e-4, window start at |Delta| = 4e-3 omega_p, Ws0 = 1e-12),
then continues past the production end (|Delta| = 4e-3 omega_p after the crossing) to a
chosen detuning. The sweep rate, time step, seed, grid and box are command-line arguments;
a negative sweep rate gives the reversed sweep (Zrev-1D).

Output: one .npz of diagnostic time series in OUT_DIR, rewritten after every chunk, and a
table of f = Q_in/Q_lin against detuning on stdout. Where a production table with the same
settings exists, its f is printed alongside over the common window.

Usage: python run_1d_extended.py --wdot 3e-9 --dt 2 [--seed 0] [--N 512] [--L 1024]
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path('/global/u1/g/gab97/entity/dark_photon_nl_plasma')
sys.path.insert(0, str(REPO / 'python'))
from zakharov import DrivenZakharov, savez_atomic        # noqa: E402

E_DP = 1e-4                    # drive v_q/v_th
X_START = 4e-3                 # |detuning| at the start of the window [omega_p]
X_PROD = 4e-3                  # |detuning| at the production end [omega_p]
WS0 = 1e-12                    # seed noise energy [W_*]
DIAG_EVERY = 100               # steps between diagnostic rows
N_CHUNKS = 16                  # output is rewritten after each chunk
DX_REPORT = 1e-3               # detuning spacing of the printed table [omega_p]

OUT_DIR = REPO / 'review' / 'round2' / 'lead' / 'ext1d'
TABLES = REPO / 'data' / 'tables'


def parse_args():
    """Read and validate the run settings."""
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    parser.add_argument('--wdot', type=float, required=True, help='sweep rate [omega_p^2]')
    parser.add_argument('--dt', type=float, required=True, help='time step [1/omega_p]')
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--N', type=int, default=512, help='grid points')
    parser.add_argument('--L', type=float, default=1024.0, help='box [lambda_De]')
    parser.add_argument('--delta-end', type=float, default=1.2e-2,
                        help='|detuning| at the end of the run [omega_p]')
    args = parser.parse_args()

    if not (np.isfinite(args.wdot) and args.wdot != 0):
        parser.error(f'--wdot must be finite and non-zero; got {args.wdot}')
    if not (np.isfinite(args.dt) and args.dt > 0):
        parser.error(f'--dt must be positive; got {args.dt}')
    if args.N < 8 or args.L <= 0:
        parser.error(f'--N and --L must be positive; got {args.N}, {args.L}')
    if args.delta_end <= 0:
        parser.error(f'--delta-end must be positive; got {args.delta_end}')
    return args


def run_tag(args):
    """File tag encoding every setting that changes the trajectory."""
    return (f'ext1d_wdot{args.wdot:.0e}_dt{args.dt:g}_N{args.N}_L{args.L:.0f}'
            f'_seed{args.seed}_end{args.delta_end:g}')


def production_table(args):
    """Stored production table with the same settings, or None."""
    name = (f'zak1d_Edp{E_DP:.0e}_N{args.N}_L{args.L:.0f}_nus0.5_wdot{args.wdot:.0e}'
            f'_seed{args.seed}_v0.npz')
    path = TABLES / name
    return np.load(path) if path.exists() else None


def report(out, args, t_cross, Q_lin):
    """Print f and the dissipated fraction at fixed detunings after the crossing."""
    rate = abs(args.wdot)
    x_after = rate*(out['t'] - t_cross)        # detuning swept since the crossing [omega_p]
    prod = production_table(args)
    t_prod_end = t_cross + X_PROD/rate

    print(' |Delta| after crossing   f = Q_in/Q_lin   Q_loss/Q_lin   Ws [W_*]   production f')
    for x in np.arange(-1e-3, x_after[-1] + 0.5*DX_REPORT, DX_REPORT):
        i = int(np.argmin(np.abs(x_after - x)))
        t = out['t'][i]
        if prod is not None and t <= t_prod_end:
            f_prod = f'{np.interp(t, prod["t"], prod["Q_in"])/Q_lin:.4f}'
        else:
            f_prod = '-'
        print(f'      {x:+.1e}            {out["Q_in"][i]/Q_lin:.4f}         '
              f'{out["Q_loss"][i]/Q_lin:.4f}      {out["Ws"][i]:.2e}     {f_prod}')


def main():
    args = parse_args()
    rate = abs(args.wdot)
    t_cross = X_START/rate                      # [1/omega_p]
    T_end = t_cross + args.delta_end/rate       # [1/omega_p]
    Q_lin = np.pi*E_DP**2/(2*rate)              # linear Landau-Zener deposit [W_*]
    n_steps = int(round(T_end/args.dt))
    chunk_steps = max(DIAG_EVERY, n_steps//N_CHUNKS)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / f'{run_tag(args)}.npz'
    print(f'{run_tag(args)}: {n_steps} steps, t_cross = {t_cross:.4g}, T_end = {T_end:.4g}',
          flush=True)

    model = DrivenZakharov(1, args.N, args.L, E_DP, wdot=args.wdot, t_cross=t_cross,
                           use_gpu=False)
    model.seed_noise(WS0, seed=args.seed)
    diag = {key: [] for key in model.diag_keys}
    wall0 = time.time()

    # --- Chunked advance: every step has length dt, as in production ---
    steps_done = 0
    while steps_done < n_steps:
        steps_now = min(chunk_steps, n_steps - steps_done)
        chunk = model.run(model.t + steps_now*args.dt, args.dt, diag_every=DIAG_EVERY)
        steps_done += steps_now
        for key in model.diag_keys:
            diag[key].extend(chunk[key])

        out = {key: np.array(val) for key, val in diag.items()}
        finished = steps_done == n_steps
        savez_atomic(out_path, wdot=args.wdot, dt=args.dt, seed=args.seed, N=args.N, L=args.L,
                     E_DP=E_DP, t_cross=t_cross, Q_lin=Q_lin, finished=finished, **out)
        print(f'  x = {rate*(model.t - t_cross):+.2e}  f = {out["Q_in"][-1]/Q_lin:.4f}  '
              f'loss = {out["Q_loss"][-1]/Q_lin:.4f}  [{time.time() - wall0:.0f} s]',
              flush=True)

    budget = out['budget_err'][-1]/out['Q_in'][-1]
    print(f'done in {time.time() - wall0:.0f} s; budget_err/Q_in = {budget:.1e}')
    report(out, args, t_cross, Q_lin)


if __name__ == '__main__':
    main()
