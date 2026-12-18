"""
Swept-resonance runs with the 2D electrostatic PIC (espic.py): the kinetic check of the driven
Zakharov result Q_in ~ 0.6-0.7 Q_lin in the onset-first regime (collapse starts before the
crossing, max W0 <~ 0.2 Q_lin), the regime of the cosmological sweeps (A >~ 80).

Workflow:
  1. For each case in CASES whose label is in RUN_LABELS, load the plasma (or resume from the
     last checkpoint) and advance in N_CHUNKS chunks, writing a checkpoint after each.
  2. Save the diagnostic table and ion-density / field snapshots; a case whose table is
     already in RUN_DIR or in ARCHIVE_DIR is skipped.
  The Zakharov twin of the sweep is run_zakharov.py label Zp (same E_DP, wdot, window, L).

Units: x [lambda_De], t [1/omega_pe], energies [W_* = n0 T_e/2], powers [omega_pe W_*].

Directories: RUN_DIR is where a job reads and writes (submit.sh points it to scratch through
DPNL_RUN_DIR and copies it into ARCHIVE_DIR when the job ends); ARCHIVE_DIR = data/raw/espic is
the persistent archive and the default RUN_DIR.

Output:
  RUN_DIR/{tag}.dat        diagnostics (columns DIAG_KEYS)
  RUN_DIR/{tag}_snaps.npz  snapshots (snap_t, snap_nu, snap_E2) on a SNAP_N^2 strided grid
  RUN_DIR/{tag}.ckpt.npz   last checkpoint; RUN_DIR/{tag}_part.npz diagnostics so far
"""

import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import cupy as cp
from espic import ESPIC2D, DIAG_KEYS, me_over_mp, savez_atomic


# ---- configuration --------------------------------------------------
# Cases: (label, E_DP, wdot [omega_pe^2], t_cross [1/omega_pe], T_end [1/omega_pe]
#         [, cool_every: electron thermostat period in steps, 0 = off]).
# 2D Zakharov at (1e-4, 1e-8): A = 6.3, Q_in/Q_lin = 0.673, max W0/Q_lin = 0.18 (L = 1024).
# Window +-2e-3 omega_pe (+-3 |zeta|); E = 3e-4, wdot = 1e-7 stores the full LZ energy first
# (Q_in/Q_lin = 1.46) and is not the regime under test.
ZETA_3E4 = 1.264e-3            # 2D Zakharov |zeta| at E_DP = 3e-4 [omega_pe]
CASES = [
    ('P1', 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8),               # the swept test, A ~ 6
    ('P1-fixed', 1e-4, 0.0, 0.0, 3e4),                      # PIC |zeta| and P_ss
    # Kinetic ageing test (DPDM_SWEPT_RESONANCE.md risk 0): fixed resonance to 1e6 with T_e
    # held (unheld, the absorbed ~7 W_* would heat the electrons ~4x, unlike the IGM at the
    # bound). Watch P_in(t), K_i (T_i/T_e drift) and the electron tails in the checkpoints.
    ('P1-age', 1e-4, 0.0, 0.0, 1e6, 100),
    # F2 heating test: E = 3e-4, wdot = 1e-8 (A ~ 12.6 with the 2D Zakharov |zeta| = ZETA_3E4),
    # Q_lin = 14 W_*, so ~4x the electron thermal energy is absorbed during the crossing. Window
    # -1.5 to +3 |zeta| (nothing is absorbed before -1 |zeta| in any run so far). H3 heats
    # freely; H3-cool holds T_e (thermostat), so the difference is the effect of heating.
    ('H3', 3e-4, 1e-8, 1.5*ZETA_3E4/1e-8, 4.5*ZETA_3E4/1e-8),
    ('H3-cool', 3e-4, 1e-8, 1.5*ZETA_3E4/1e-8, 4.5*ZETA_3E4/1e-8, 100),
]
RUN_LABELS = tuple((os.environ.get('ESP_LABELS') or 'P1').split(','))

L = 512.0                     # box side [lambda_De], same as the Zakharov twin Zp
DX = 1.0                      # [lambda_De]; dx = 2 fails the heating check
PPC = 256                     # macroparticles per cell per species; set from validate_espic.py
DT = 0.1                      # [1/omega_pe]
MU = me_over_mp
Ti_over_Te = 1.0
SORT_EVERY = 0                # sorting by cell measured slower (0.31 vs 0.19 ns)
SEED = 0
VERSION = 'v0'

N_CHUNKS = 20                 # checkpoints per run
DIAG_EVERY = 10               # steps between diagnostic rows (at least)
N_DIAG_MAX = 200_000          # diagnostic rows per run (at most)
N_SNAPS = 100
SNAP_N = 256
PROGRESS_EVERY = 20000        # steps

ARCHIVE_DIR = HERE.parent / 'data' / 'raw' / 'espic'          # persistent archive
RUN_DIR = Path(os.environ.get('DPNL_RUN_DIR') or ARCHIVE_DIR)  # job I/O
SNAP_KEYS = ('snap_t', 'snap_nu', 'snap_E2')


# ---- helpers --------------------------------------------------------
def case_tag(E_DP, wdot, cool_every=0):
    """File tag encoding the run parameters; the thermostat appears only when on."""
    cool = f'_cool{cool_every}' if cool_every else ''
    return (f'esp2d_Edp{E_DP:.0e}_L{L:.0f}_dx{DX:g}_ppc{PPC}_wdot{wdot:.0e}{cool}_seed{SEED}'
            f'_{VERSION}')


def snapshot(pic, snaps):
    """Append ion density perturbation and grid |E|^2 [W_*] on a strided grid."""
    stride = max(1, pic.N//SNAP_N)
    Ex, Ey, _ = pic.grid_field()
    snaps.setdefault('snap_t', []).append(pic.t)
    snaps.setdefault('snap_nu', []).append(
        cp.asnumpy(pic.sp['i']['dens'][::stride, ::stride] - 1.0).astype(np.float32))
    snaps.setdefault('snap_E2', []).append(
        cp.asnumpy((Ex**2 + Ey**2)[::stride, ::stride]).astype(np.float32))


def run_case(E_DP, wdot, t_cross, T_end, cool_every=0):
    """Run one case to T_end with chunked checkpoints; return the path of its .dat table."""
    tag = case_tag(E_DP, wdot, cool_every)
    out_dat = RUN_DIR / f'{tag}.dat'
    out_snaps = RUN_DIR / f'{tag}_snaps.npz'
    out_ckpt = RUN_DIR / f'{tag}.ckpt.npz'
    out_part = RUN_DIR / f'{tag}_part.npz'
    for done_dat in (out_dat, ARCHIVE_DIR / f'{tag}.dat'):
        if done_dat.exists():
            print(f'{tag}: done already ({done_dat.parent}), skipping', flush=True)
            return done_dat

    N = int(round(L/DX))
    pic = ESPIC2D(N, L, PPC, E_DP, mu=MU, Ti_over_Te=Ti_over_Te, wdot=wdot, t_cross=t_cross,
                  dt=DT, seed=SEED, sort_every=SORT_EVERY, cool_every=cool_every)
    if out_ckpt.exists() and out_part.exists():
        pic.load_state(out_ckpt)
        part = np.load(out_part)
        diag = {key: list(part[key]) for key in DIAG_KEYS}
        snaps = {key: list(part[key]) for key in SNAP_KEYS if key in part}
        print(f'{tag}: resumed at t = {pic.t:.1f}/omega_pe', flush=True)
    else:
        diag = {key: [] for key in DIAG_KEYS}
        snaps = {}

    n_total = int(round(T_end/DT))
    snap_every = max(1, n_total//N_SNAPS)
    diag_every = max(DIAG_EVERY, n_total//N_DIAG_MAX)
    print(f'{tag}: N = {N}, dx = {pic.dx:.3f}, {2*pic.n_part:.2e} particles, '
          f'Omega_res = {pic.Omega_res:.7f}, steps = {n_total - pic.step_count}', flush=True)

    # --- Chunked advance with checkpoints ---
    chunk_steps = int(np.ceil(n_total/N_CHUNKS))
    while pic.step_count < n_total:
        stop = min(pic.step_count + chunk_steps, n_total)
        while pic.step_count < stop:
            if pic.step_count % snap_every == 0:
                snapshot(pic, snaps)
            d = pic.step(diag=(pic.step_count % diag_every == 0))
            if d is None:
                continue
            for key in DIAG_KEYS:
                diag[key].append(d[key])
            if pic.step_count % PROGRESS_EVERY < diag_every:
                print(f'  t = {d["t"]:10.1f}  W0 = {d["W0"]:.3e}  U = {d["U_grid"]:.3e}  '
                      f'K_e = {d["K_e"]:.4f}  K_i = {d["K_i"]:.4f}  Q_in = {d["Q_in"]:.4e}  '
                      f'Q_cool = {d["Q_cool"]:.4e}  '
                      f'err = {d["budget_err"]:.2e}', flush=True)
        pic.save_state(out_ckpt)
        savez_atomic(out_part, **{key: np.array(val) for key, val in {**diag, **snaps}.items()})
        print(f'  checkpoint t = {pic.t:.1f}/omega_pe', flush=True)

    # --- Save ---
    rows = np.column_stack([np.array(diag[key]) for key in DIAG_KEYS])
    header = (f'E_DP={E_DP:.3e} wdot={wdot:.3e} t_cross={t_cross} T_end={T_end} L={L} N={N} '
              f'ppc={PPC} dt={DT} mu={MU:.6e} Ti/Te={Ti_over_Te} '
              f'Omega_res={pic.Omega_res:.9f} seed={SEED} cool_every={cool_every}\n'
              + '  '.join(DIAG_KEYS))
    np.savetxt(out_dat, rows, header=header, fmt='%.10e')
    np.savez(out_snaps, **{key: np.array(val) for key, val in snaps.items()})
    out_part.unlink()
    print(f'Wrote {out_dat}  (Q_in = {diag["Q_in"][-1]:.4e} W_*, '
          f'Q_lin = {np.pi*E_DP**2/(2*wdot) if wdot > 0 else np.nan:.4e} W_*)', flush=True)
    return out_dat


# ---- main loop ------------------------------------------------------
RUN_DIR.mkdir(parents=True, exist_ok=True)
selected = [case for case in CASES if case[0] in RUN_LABELS]
if not selected:
    raise ValueError(f'no cases with labels {RUN_LABELS}; labels are {[c[0] for c in CASES]}')

n_fail = 0
for case in selected:
    try:
        run_case(*case[1:])
    except Exception as exc:  # keep going; the checkpoint lets this case resume later
        print(f'  [FAIL] case {case}: {exc}', flush=True)
        n_fail += 1
print(f'{len(selected) - n_fail}/{len(selected)} cases finished', flush=True)
