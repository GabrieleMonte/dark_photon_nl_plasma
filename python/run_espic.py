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
  RUN_DIR/{tag}.dat        diagnostics (columns DIAG_KEYS; runs before 2026-12-29 lack the
                           energy-accounting columns ENERGY_KEYS, see espic.py)
  RUN_DIR/{tag}_snaps.npz  snapshots (snap_t, snap_nu, snap_E2) on a SNAP_N^2 strided grid
  RUN_DIR/{tag}.ckpt.npz   last checkpoint; RUN_DIR/{tag}_part.npz diagnostics so far, with
                           the time ckpt_t and count ckpt_chunk of the checkpoint written just
                           before it (a resume whose checkpoint time disagrees stops the case)

Exit status: 1 if any selected case failed (after the others have run), else 0.
"""

import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import cupy as cp
from espic import ESPIC2D, DIAG_KEYS, ENERGY_KEYS, me_over_mp, savez_atomic


# ---- configuration --------------------------------------------------
# Cases: (label, E_DP, wdot [omega_pe^2], t_cross [1/omega_pe], T_end [1/omega_pe]
#         [, cool_every: electron thermostat period in steps, 0 = off
#         [, overrides: dict replacing any of DEFAULTS below (L, Ny, ppc, dt, seed)]]).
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
    # The sweep of Hook, Huang & Shalaby (HHS, arXiv:2510.13956, app. sim-params), quasi-1D
    # against 2D with the same code. HHS: 1D1V, omega(t) = 0.8 omega_p + 0.1 omega_p t/5000,
    # v_q/v_th = 0.1, T_e = T_i, L = 40 c/omega_p = 1265 lambda_De on 1000 cells, 2.7e5
    # particles per cell. Here: wdot = 2e-5 with the crossing of this code's Omega_res at
    # t = 1e4, so Delta runs from -0.2 to +0.2 omega_pe as HHS's omega from 0.8 to 1.2 omega_p;
    # L = 1280 at the validated dx = 1. Q_lin = pi E_DP^2/(2 wdot) = 785 W_*.
    # HHS's noise criterion in these units: shot-noise field energy <= (0.02 E_DP)^2/4 =
    # 1e-6 W_*, with dx^2/(6 Ny ppc) [W_*] in 1D.
    # HHS1D: Ny = 4 (fields independent of y to 1e-11, see espic.py), Ny*ppc = 2.16e5 per
    #   x-cell: HHS's 2.13e5 per lambda_De and 2.7e8 electrons in all; noise 7.7e-7 W_*.
    # HHS2D: square box, ppc = 64 (2.1e8 particles). Noise 1.2e-3 W_* (2.95e-4 measured at
    #   ppc = 256, P1-fixed): 2% of the driven energy E_DP^2/(4 Delta^2) = 0.06 W_* at t = 0,
    #   but 1200x HHS's criterion, which no 2D run can meet (ppc ~ 7e4).
    # HHS1D-noise: quasi-1D with the shot noise of HHS2D (Ny*ppc = 144, 1.2e-3 W_*): the
    #   control that separates the number of dimensions from the noise level.
    ('HHS1D', 0.1, 2e-5, 1e4, 2e4, 0, {'L': 1280.0, 'Ny': 4, 'ppc': 54000}),
    ('HHS2D', 0.1, 2e-5, 1e4, 2e4, 0, {'L': 1280.0, 'ppc': 64}),
    ('HHS1D-noise', 0.1, 2e-5, 1e4, 2e4, 0, {'L': 1280.0, 'Ny': 4, 'ppc': 36}),
    # Cross-checks against the earlier Entity 1D1V runs (dpdm_data/: lz1p0_s, lz1p0n), which
    # agree with HHS. HHS's literal drive cos(omega(t) t) sweeps at twice the written rate
    # (crossing at t = 5000, omega = 1.2 omega_p at 1e4): wdot = 4e-5, run to 1e4 ('_n' cases).
    # v_q/v_th = 1: Ny*ppc = 2.7e3 per x-cell (HHS's N_pc at this drive); dt = 0.05, since
    # Entity's run accelerated electrons towards c (non-relativistic here: see the result).
    ('HHSv1', 1.0, 2e-5, 1e4, 2e4, 0, {'L': 1280.0, 'Ny': 4, 'ppc': 675, 'dt': 0.05}),
    ('HHSv1', 1.0, 4e-5, 5e3, 1e4, 0, {'L': 1280.0, 'Ny': 4, 'ppc': 675, 'dt': 0.05}),
    ('HHS1D-noise-n', 0.1, 4e-5, 5e3, 1e4, 0, {'L': 1280.0, 'Ny': 4, 'ppc': 36}),
    # Planned (next_runs/RUN_PLAN.md, set E), not run yet: seed scatter of P1 (E1, E2) and H3
    # (E3), and P1 with twice the particles per cell (E4, [PROVISIONAL]). Labels of their own,
    # so that a job on an empty archive does not rerun the seed-0 references.
    ('P1-s1', 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 0, {'seed': 1}),
    ('P1-s2', 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 0, {'seed': 2}),
    ('H3-s1', 3e-4, 1e-8, 1.5*ZETA_3E4/1e-8, 4.5*ZETA_3E4/1e-8, 0, {'seed': 1}),
    ('P1-ppc512', 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 0, {'ppc': 512}),
]
RUN_LABELS = tuple((os.environ.get('ESP_LABELS') or 'P1').split(','))

L = 512.0                     # box side [lambda_De], same as the Zakharov twin Zp
DX = 1.0                      # [lambda_De]; dx = 2 fails the heating check
PPC = 256                     # macroparticles per cell per species; set from validate_espic.py
DT = 0.1                      # [1/omega_pe]
SEED = 0
DEFAULTS = {'L': L,           # box side along x [lambda_De]
            'Ny': None,       # cells along y; None = square box, a few = quasi-1D
            'ppc': PPC,
            'dt': DT,
            'seed': SEED}     # particle loading; in the tag (seed0 for all earlier runs)
MU = me_over_mp
Ti_over_Te = 1.0
SORT_EVERY = 0                # sorting by cell measured slower (0.31 vs 0.19 ns)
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
def check_resume_pair(ckpt_path, part_path, part, t_ckpt):
    """Check that a partial-diagnostics file belongs to the checkpoint it resumes with, and
    return the checkpoint count stored with it (0 for an old file without one).

    The checkpoint is written first and the part file second, so a job cut between the two
    leaves a new state with old diagnostics. The part file records the checkpoint time
    (ckpt_t); a mismatch with the loaded state's t raises. Part files written before this check
    carry no ckpt_t: they resume with a warning.
    """
    if 'ckpt_t' not in part:
        print(f'  WARNING: {part_path.name} predates the checkpoint-time record; cannot check '
              f'that it matches {ckpt_path.name} (t = {t_ckpt:.1f}/omega_pe); resuming anyway',
              flush=True)
        return 0
    t_part = float(part['ckpt_t'])
    if abs(t_part - t_ckpt) > 1e-9*max(1.0, abs(t_ckpt)):
        raise RuntimeError(f'{ckpt_path.name} is at t = {t_ckpt:.6f}/omega_pe but {part_path.name}'
                           f' was written with the checkpoint at t = {t_part:.6f} (chunk '
                           f'{int(part["ckpt_chunk"])}): the job stopped between the two writes. '
                           f'Delete both files to restart the case from t = 0, or restore a '
                           f'matching pair (e.g. from the archive)')
    return int(part['ckpt_chunk'])


def case_tag(E_DP, wdot, cool_every=0, pars=None):
    """File tag encoding the run parameters; the thermostat, a thin box (Ny) and a time step
    other than DT appear only when set, and the seed of the case replaces the 0 of the earlier
    runs, so tags of the square-box seed-0 runs are unchanged."""
    pars = pars or DEFAULTS
    cool = f'_cool{cool_every}' if cool_every else ''
    thin = f'_Ny{pars["Ny"]}' if pars['Ny'] else ''
    step = f'_dt{pars["dt"]:g}' if pars['dt'] != DT else ''
    return (f'esp2d_Edp{E_DP:.0e}_L{pars["L"]:.0f}{thin}_dx{DX:g}_ppc{pars["ppc"]}'
            f'_wdot{wdot:.0e}{cool}{step}_seed{pars["seed"]}_{VERSION}')


def snapshot(pic, snaps):
    """Append ion density perturbation and grid |E|^2 [W_*] on a strided grid."""
    stride = max(1, pic.N//SNAP_N)
    Ex, Ey, _ = pic.grid_field()
    snaps.setdefault('snap_t', []).append(pic.t)
    snaps.setdefault('snap_nu', []).append(
        cp.asnumpy(pic.sp['i']['dens'][::stride, ::stride] - 1.0).astype(np.float32))
    snaps.setdefault('snap_E2', []).append(
        cp.asnumpy((Ex**2 + Ey**2)[::stride, ::stride]).astype(np.float32))


def run_case(E_DP, wdot, t_cross, T_end, cool_every=0, overrides=None):
    """Run one case to T_end with chunked checkpoints; return the path of its .dat table."""
    unknown = set(overrides or {}) - set(DEFAULTS)
    if unknown:
        raise ValueError(f'unknown overrides {sorted(unknown)}; allowed: {sorted(DEFAULTS)}')
    pars = {**DEFAULTS, **(overrides or {})}
    L, PPC, DT = pars['L'], pars['ppc'], pars['dt']      # this case's box, particles, step
    tag = case_tag(E_DP, wdot, cool_every, pars)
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
                  dt=DT, seed=pars['seed'], sort_every=SORT_EVERY, cool_every=cool_every,
                  Ny=pars['Ny'])
    if out_ckpt.exists() and out_part.exists():
        pic.load_state(out_ckpt)
        part = np.load(out_part)
        n_ckpt = check_resume_pair(out_ckpt, out_part, part, pic.t)
        # A part file from before the energy accounting (ENERGY_KEYS) gets NaN rows for it
        n_rows = len(part['t'])
        diag = {key: list(part[key]) if key in part else [np.nan]*n_rows for key in DIAG_KEYS}
        if any(key not in part for key in ENERGY_KEYS):
            print(f'  WARNING: {out_part.name} predates {ENERGY_KEYS}; their earlier rows are '
                  f'NaN', flush=True)
        snaps = {key: list(part[key]) for key in SNAP_KEYS if key in part}
        print(f'{tag}: resumed at t = {pic.t:.1f}/omega_pe', flush=True)
    else:
        diag = {key: [] for key in DIAG_KEYS}
        snaps = {}
        n_ckpt = 0

    n_total = int(round(T_end/DT))
    snap_every = max(1, n_total//N_SNAPS)
    diag_every = max(DIAG_EVERY, n_total//N_DIAG_MAX)
    print(f'{tag}: N = {N} x {pic.Ny}, dx = {pic.dx:.3f}, {2*pic.n_part:.2e} particles, '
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
                      f'err = {d["budget_err"]:.2e}  Q_num = {d["Q_num"]:.2e}  '
                      f'res = {d["budget_res"]:.1e}', flush=True)
        pic.save_state(out_ckpt)
        n_ckpt += 1
        savez_atomic(out_part, ckpt_t=pic.t, ckpt_chunk=n_ckpt,
                     **{key: np.array(val) for key, val in {**diag, **snaps}.items()})
        print(f'  checkpoint t = {pic.t:.1f}/omega_pe', flush=True)

    # --- Save ---
    rows = np.column_stack([np.array(diag[key]) for key in DIAG_KEYS])
    thin = f' Ny={pic.Ny}' if pars['Ny'] else ''          # square-box headers are unchanged
    header = (f'E_DP={E_DP:.3e} wdot={wdot:.3e} t_cross={t_cross} T_end={T_end} L={L} N={N} '
              f'ppc={PPC} dt={DT} mu={MU:.6e} Ti/Te={Ti_over_Te} '
              f'Omega_res={pic.Omega_res:.9f} seed={pars["seed"]} cool_every={cool_every}{thin}\n'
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
if n_fail:
    sys.exit(1)
