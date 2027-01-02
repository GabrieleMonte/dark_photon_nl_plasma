"""
Self-limited heating at Lyman-alpha (next_runs/RUN_PLAN.md, L1): how far does a plasma that
heats itself slide across its own line before it stops absorbing?

After reionization the heat of the crossing stays in the electrons, and the relativistic shift
lowers the plasma frequency as they heat, i.e. raises the effective detuning, along the sweep.
For a shift of R >> 1 linewidths the heating alone carries the plasma across its line, and the
heating per crossing saturates at Delta T_e = (4/5) c (|zeta0|/omega_p) m_e c^2, c the slide in
linewidths. This script measures c with a three-stage sweep at the Zh point (HeatedZakharov,
relax_rate = 0, heating on throughout):

  1. approach    bare detuning from X_START to X_SW [|zeta0|] at WDOT_FAST, shift off; the
                 plasma ignites on the way.
  2. self-sweep  bare detuning held (wdot = 0, i.e. R = infinity); the shift is switched on
                 relative to the temperature at the switch, so that
                     Delta_eff = Delta_bare + rel_shift (theta - theta_sw).
                 Ends when Delta_eff >= X_END2 |zeta0| ('reached'), when P_in (block means over
                 T_SMOOTH) has stayed below STALL_FRAC of its stage-2 peak for T_STALL
                 ('stall'), when the sideband energy Ws has stayed below WS_LIT for T_STALL
                 ('quiet': the plasma was not turbulent, or no longer is; a warning is printed
                 if it was not turbulent at the switch), or after T2_MAX ('cap', a failed run).
  3. exit        bare sweep at WDOT_FAST again until Delta_eff >= X_END3 |zeta0| (the wing).

Parameters (RUN_PLAN.md L1 table). The self-sweep rate is dDelta_eff/dt = kappa P_loss with
kappa = rel_shift/C; for a target A_eff (adiabaticity of the self-sweep),
    kappa = 2 |zeta0|^3/(A_eff^2 E_DP^2 g_max)                    [omega_p/W_*]
    C = c_guess |zeta0|/(kappa dtheta)                             [W_*]
    rel_shift = kappa C = c_guess |zeta0|/dtheta                   [omega_p per unit theta]
so that a slide of c_guess linewidths heats the plasma by dtheta.

Results:
    c_core = rel_shift (theta_end2 - theta_sw)/|zeta0|   slide during stage 2
    c_wing = rel_shift (theta_end - theta_end2)/|zeta0|  further slide from the heat of stage 3
The deposit between ignition and the switch is excluded, which biases c low (conservative); the
quasi-static profile puts it at ~0.3 linewidths. Stage 2 ends at Delta_eff = X_END2 at the
latest, so c_core <= X_END2 - X_SW (1.8 at the defaults) up to one chunk of overshoot; compare
c_core + c_wing (plus the excluded part) with the c ~ 2.3 of the accumulated-heat runs.

Stage ends depend on the state, so the run advances in chunks of T_CHUNK and switches stage
between chunks (stage 1 ends at the fixed time T1, a multiple of dt). The drive phase is
continuous across the switches. A checkpoint is written every T_CKPT and at each switch; the
part file stores the stage, the switch times and the checkpoint time (ckpt_t, ckpt_chunk), and a
resume whose checkpoint time disagrees with ckpt_t stops with a RuntimeError.

Configuration through the environment (one run per process):
  SL_AEFF       target adiabaticity A_eff of the self-sweep (default 3.3, the pilot L1-0)
  SL_DTHETA     heating dtheta over a slide of c_guess linewidths (default 0.03)
  SL_XSW        switch detuning X_SW [|zeta0|] (default -0.3)
  SL_SEED       seed of the sideband noise (default 0)
  SL_N, SL_L    grid points per side and box side [lambda_De] (default 256, 512)
  SL_DT         time step [1/omega_p] (default 2; 1 for the convergence check of L1-0)
  SL_OUT_DIR    output directory (default review/out; a Slurm job may point it to scratch)
  SL_GPU        1 (default) to use cupy when available, 0 for numpy (CPU tests)
  For short CPU tests only (defaults are the plan's values):
  SL_WDOT_FAST  bare sweep rate of stages 1 and 3 [omega_p^2] (default 1e-8)
  SL_T_STALL, SL_T_SMOOTH, SL_T_CHUNK, SL_T_CKPT, SL_T2_MAX   [1/omega_p], see below

Units: x [lambda_De], t [1/omega_p], Delta and zeta [omega_p], energies [W_*], P [omega_p W_*].

Output: SL_OUT_DIR/sl_A{A_eff:g}_dth{dtheta:g}_x{X_SW:+.2f}_N{N}_L{L:.0f}[_dt{dt:g}]
        [_wf{wdot_fast:.0e}]_seed{seed}.npz with
  the diagnostic series (HeatedZakharov.diag_keys) and Delta_bare, Delta_eff [omega_p];
  t_sw1, t_sw2, t_end [1/omega_p], theta_sw, theta_end2, theta_end, stage2_end ('reached',
  'stall', 'quiet' or 'cap'), c_core, c_wing;
  the parameters (E_DP, zeta0, A_eff, dtheta, c_guess, g_max, kappa, heat_capacity, rel_shift,
  x_start, x_sw, x_end2, x_end3, wdot_fast, dt, N, L, seed, theta_tol, t_stall, t_smooth,
  stall_frac, ws_lit, diag_every).
While running: {stem}.ckpt.npz (state) and {stem}_part.npz (series so far), removed at the end.
"""

import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'python'))

from zakharov import HeatedZakharov, me_over_mp, Gamma_c_RN, k_c_RN, nu_s_def, savez_atomic


# ---- configuration --------------------------------------------------
A_EFF = float(os.environ.get('SL_AEFF', '3.3'))
DTHETA = float(os.environ.get('SL_DTHETA', '0.03'))
X_SW = float(os.environ.get('SL_XSW', '-0.3'))                 # [|zeta0|]
SEED = int(os.environ.get('SL_SEED', '0'))
N = int(os.environ.get('SL_N', '256'))
L = float(os.environ.get('SL_L', '512'))                        # [lambda_De]
DT = float(os.environ.get('SL_DT', '2'))                        # [1/omega_p]
USE_GPU = os.environ.get('SL_GPU', '1') != '0'
OUT_DIR = Path(os.environ.get('SL_OUT_DIR') or ROOT / 'review' / 'out')

# The Zh point (run_zakharov.py label Zh; ZhA25 for dt = 2)
E_DP = 3e-4                                                     # drive v_q/v_th
ZETA0 = 1.264e-3                                                # 2D |zeta| at 3e-4 [omega_p]
G_MAX = 1.40                                                    # peak of the 2D line profile
C_GUESS = 2.5                                                   # expected slide [|zeta0|]
X_START, X_END2, X_END3 = -1.5, 1.5, 3.0                        # stage limits [|zeta0|]
WDOT_FAST = float(os.environ.get('SL_WDOT_FAST', '1e-8'))       # stages 1, 3 [omega_p^2]
STALL_FRAC = 0.05                                               # stall: P_in below 5% of peak
WS_LIT = 1e-3                  # turbulent while Ws exceeds this [W_*] (analysis.WS_IGNITED)
T_STALL = float(os.environ.get('SL_T_STALL', '2e5'))            # ... for this long [1/omega_p]
T_SMOOTH = float(os.environ.get('SL_T_SMOOTH', '1e4'))          # P_in block length [1/omega_p]
T_CHUNK = float(os.environ.get('SL_T_CHUNK', '500'))            # decision interval [1/omega_p]
T_CKPT = float(os.environ.get('SL_T_CKPT', '5e4'))              # checkpoint interval [1/omega_p]
T2_MAX = float(os.environ.get('SL_T2_MAX', '1e8'))              # stage-2 cap [1/omega_p]
THETA_TOL = 1e-5               # operators rebuilt when theta moves by 0.001% (as acc_*)
Ws0 = 1e-12                    # seed sideband energy [W_*], as run_zakharov.py
N_DIAG_MAX = 200_000           # diagnostic rows per run (at least every 10 steps)

for name, val in (('SL_AEFF', A_EFF), ('SL_DTHETA', DTHETA), ('SL_L', L), ('SL_DT', DT),
                  ('SL_WDOT_FAST', WDOT_FAST), ('SL_T_STALL', T_STALL),
                  ('SL_T_SMOOTH', T_SMOOTH), ('SL_T_CHUNK', T_CHUNK), ('SL_T_CKPT', T_CKPT),
                  ('SL_T2_MAX', T2_MAX)):
    if not (np.isfinite(val) and val > 0):
        raise ValueError(f'{name} must be positive and finite; got {val}')
if not X_START < X_SW < X_END2:
    raise ValueError(f'SL_XSW must lie between {X_START} and {X_END2}; got {X_SW}')
if T_SMOOTH > T_STALL:
    raise ValueError(f'SL_T_SMOOTH = {T_SMOOTH} must not exceed SL_T_STALL = {T_STALL}')

# ---- derived parameters (RUN_PLAN.md L1 table) ------------------------
KAPPA = 2*ZETA0**3/(A_EFF**2*E_DP**2*G_MAX)                     # [omega_p/W_*]
HEAT_CAPACITY = C_GUESS*ZETA0/(KAPPA*DTHETA)                    # [W_*0]
REL_SHIFT = KAPPA*HEAT_CAPACITY                                 # [omega_p] per unit theta
D_START = X_START*ZETA0                                         # [omega_p]
T1 = DT*round((X_SW - X_START)*ZETA0/WDOT_FAST/DT)              # end of stage 1 [1/omega_p]
D_HOLD = D_START + WDOT_FAST*T1                                 # held bare detuning [omega_p]
WDOT_EFF = (ZETA0/A_EFF)**2                                     # self-sweep rate [omega_p^2]
T_EST = T1 + C_GUESS*ZETA0/WDOT_EFF + (X_END3 - X_SW)*ZETA0/WDOT_FAST   # run length estimate
DIAG_EVERY = max(10, int(T_EST/DT/N_DIAG_MAX))                  # steps

stem = f'sl_A{A_EFF:g}_dth{DTHETA:g}_x{X_SW:+.2f}_N{N}_L{L:.0f}'
stem += f'_dt{DT:g}' if DT != 2 else ''
stem += f'_wf{WDOT_FAST:.0e}' if WDOT_FAST != 1e-8 else ''
OUT = OUT_DIR / f'{stem}_seed{SEED}.npz'
CKPT = OUT.with_name(OUT.stem + '.ckpt.npz')
PART = OUT.with_name(OUT.stem + '_part.npz')


class SelfLimitedZakharov(HeatedZakharov):
    """HeatedZakharov with the three-stage bare detuning of this script: D_START + WDOT_FAST t
    up to T1, D_HOLD from T1 to t2, then D_HOLD + WDOT_FAST (t - t2). t2 is set when stage 2
    ends (inf until then); the drive phase is continuous."""

    t2 = np.inf

    def Delta_bare(self, t):
        """Bare detuning omega_A - omega_p [omega_p] at time t (scalar)."""
        if t <= T1:
            return D_START + WDOT_FAST*t
        if t <= self.t2:
            return D_HOLD
        return D_HOLD + WDOT_FAST*(t - self.t2)

    def phase(self, t):
        phi1 = D_START*T1 + 0.5*WDOT_FAST*T1**2
        if t <= T1:
            return D_START*t + 0.5*WDOT_FAST*t**2
        if t <= self.t2:
            return phi1 + D_HOLD*(t - T1)
        s = t - self.t2
        return phi1 + D_HOLD*(self.t2 - T1) + D_HOLD*s + 0.5*WDOT_FAST*s**2


def stage2_stalled(blocks, t_now):
    """True when every complete P_in block mean of stage 2 in the last T_STALL lies below
    STALL_FRAC of the largest block mean of stage 2. blocks: {index: [sum, count]}, block k
    covering [T1 + k T_SMOOTH, T1 + (k + 1) T_SMOOTH)."""
    if t_now - T1 < T_STALL:
        return False
    n_done = int((t_now - T1)//T_SMOOTH)                         # complete blocks
    means = np.array([blocks[k][0]/blocks[k][1] if blocks.get(k, (0, 0))[1] else np.nan
                      for k in range(n_done)])
    if not np.any(np.isfinite(means)):
        return False
    peak = np.nanmax(means)
    recent = means[np.arange(n_done)*T_SMOOTH + T1 >= t_now - T_STALL]
    recent = recent[np.isfinite(recent)]
    if not recent.size:
        return False
    return peak <= 0 or bool(np.all(recent < STALL_FRAC*peak))


def last_lit(t, Ws, t_lit):
    """Latest time [1/omega_p] at which Ws exceeded WS_LIT, from t_lit and new rows."""
    lit = np.flatnonzero(np.asarray(Ws) > WS_LIT)
    return max(t_lit, float(np.asarray(t)[lit[-1]])) if lit.size else t_lit


def add_to_blocks(blocks, t, P):
    """Accumulate stage-2 rows (t > T1, t <= t2) into the P_in blocks."""
    for ti, Pi in zip(t, P):
        if T1 < ti <= model.t2:
            k = int((ti - T1)//T_SMOOTH)
            entry = blocks.setdefault(k, [0.0, 0])
            entry[0] += Pi
            entry[1] += 1


def write_checkpoint():
    """State, then the series and the stage record (with the checkpoint time and count)."""
    global n_ckpt, t_last_ckpt
    model.save_state(CKPT)
    n_ckpt += 1
    savez_atomic(PART, ckpt_t=model.t, ckpt_chunk=n_ckpt, stage=stage, t2=model.t2,
                 theta_sw=theta_sw, theta_end2=theta_end2, stage2_end=stage2_end,
                 **{key: np.array(val) for key, val in diag.items()})
    t_last_ckpt = model.t


# ---- set up or resume ---------------------------------------------------
model = SelfLimitedZakharov(2, N, L, E_DP, mu=me_over_mp, Ti_over_Te=1.0, Gamma_c=Gamma_c_RN,
                            k_c=k_c_RN, nu_s=nu_s_def, wdot=0.0, t_cross=0.0, use_gpu=USE_GPU,
                            heat_capacity=HEAT_CAPACITY, relax_rate=0.0, rel_shift=0.0,
                            theta_tol=THETA_TOL)
OUT_DIR.mkdir(parents=True, exist_ok=True)
blocks = {}
if CKPT.exists() and PART.exists():
    model.load_state(CKPT)
    with np.load(PART) as part:
        diag = {key: list(part[key]) for key in model.diag_keys}
        t_part, n_ckpt = float(part['ckpt_t']), int(part['ckpt_chunk'])
        stage, model.t2 = int(part['stage']), float(part['t2'])
        theta_sw, theta_end2 = float(part['theta_sw']), float(part['theta_end2'])
        stage2_end = str(part['stage2_end'])
    if abs(t_part - model.t) > 1e-9*max(1.0, abs(model.t)):
        raise RuntimeError(f'{CKPT.name} is at t = {model.t:.6f}/omega_p but {PART.name} was '
                           f'written with the checkpoint at t = {t_part:.6f} (chunk {n_ckpt}): '
                           f'the job stopped between the two writes. Delete both files to '
                           f'restart the run from t = 0, or restore a matching pair')
    if stage >= 2 and (model.rel_shift != REL_SHIFT or model.theta_ref != theta_sw):
        raise RuntimeError(f'{CKPT.name}: stage {stage} but the checkpoint has rel_shift = '
                           f'{model.rel_shift}, theta_ref = {model.theta_ref} (expected '
                           f'{REL_SHIFT}, {theta_sw}); delete both files to restart')
    add_to_blocks(blocks, diag['t'], diag['P_in'])
    t_lit = last_lit(diag['t'], diag['Ws'], -np.inf)
    print(f'{OUT.stem}: resumed in stage {stage} at t = {model.t:.1f}/omega_p', flush=True)
else:
    model.seed_noise(Ws0, seed=SEED)
    diag = {key: [] for key in model.diag_keys}
    stage, theta_sw, theta_end2, stage2_end, n_ckpt = 1, np.nan, np.nan, '', 0
    t_lit = -np.inf                                             # last time Ws > WS_LIT
t_last_ckpt = model.t

print(f'{OUT.stem}: A_eff = {A_EFF:g}, kappa = {KAPPA:.4g} omega_p/W_*, C = '
      f'{HEAT_CAPACITY:.4g} W_*, rel_shift = {REL_SHIFT:.4g} omega_p, T1 = {T1:.6g}, '
      f'Delta_hold = {D_HOLD/ZETA0:+.4f} zeta0, expected length ~{T_EST:.3g}/omega_p, '
      f'diag every {DIAG_EVERY} steps', flush=True)


def Delta_eff():
    """Effective detuning [omega_p] of the current state."""
    shift = REL_SHIFT*(model.theta - theta_sw) if stage >= 2 else 0.0
    return model.Delta_bare(model.t) + shift


# ---- three-stage advance ------------------------------------------------
wall0 = time.time()
while True:
    # --- stage decisions on the current state ---
    switched = False
    if stage == 1 and model.t >= T1 - 0.5*DT:
        stage, theta_sw = 2, model.theta
        model.set_shift(REL_SHIFT, theta_ref=theta_sw)
        switched = True
        Ws_sw = diag['Ws'][-1] if diag['Ws'] else np.nan
        print(f'  stage 2 at t = {model.t:.1f}: theta_sw - 1 = {theta_sw - 1:.4e}, Ws = '
              f'{Ws_sw:.3e}', flush=True)
        if not Ws_sw > WS_LIT:
            print(f'  WARNING: Ws = {Ws_sw:.2e} <= {WS_LIT:g} W_* at the switch: the plasma has '
                  f'not ignited; c measured from here is not the slide of a turbulent plasma',
                  flush=True)
    elif stage == 2:
        if Delta_eff() >= X_END2*ZETA0:
            stage2_end = 'reached'
        elif stage2_stalled(blocks, model.t):
            stage2_end = 'stall'
        elif model.t - max(T1, t_lit) >= T_STALL - 0.5*DT:
            stage2_end = 'quiet'
        elif model.t - T1 >= T2_MAX:
            stage2_end = 'cap'
        if stage2_end:
            stage, theta_end2, model.t2 = 3, model.theta, model.t
            switched = True
            print(f'  stage 3 at t = {model.t:.1f} ({stage2_end}): Delta_eff = '
                  f'{Delta_eff()/ZETA0:+.3f} zeta0, c_core = '
                  f'{REL_SHIFT*(theta_end2 - theta_sw)/ZETA0:.3f}', flush=True)
    elif stage == 3 and Delta_eff() >= X_END3*ZETA0:
        break
    if switched:
        write_checkpoint()

    # --- advance one chunk ---
    t_next = model.t + T_CHUNK
    if stage == 1:
        t_next = min(t_next, T1)
    chunk = model.run(t_next, DT, diag_every=DIAG_EVERY)
    for key in model.diag_keys:
        diag[key].extend(chunk[key])
    t_lit = last_lit(chunk['t'], chunk['Ws'], t_lit)
    if stage == 2:
        add_to_blocks(blocks, chunk['t'], chunk['P_in'])
    if model.t - t_last_ckpt >= T_CKPT - 0.5*DT:
        write_checkpoint()
        print(f'  t = {model.t:11.1f}  stage {stage}  Delta_eff = {Delta_eff()/ZETA0:+.3f} zeta0'
              f'  theta - 1 = {model.theta - 1:.4e}  Q_in = {model.Q_in:.4e}  '
              f'[{(time.time() - wall0)/60:.0f} min]', flush=True)

# ---- save and report ---------------------------------------------------
out = {key: np.array(val) for key, val in diag.items()}
theta_end = model.theta
Delta_bare = np.array([model.Delta_bare(t) for t in out['t']])
on = out['t'] > T1
Delta_eff_series = Delta_bare + np.where(on, REL_SHIFT*(out['theta'] - theta_sw), 0.0)
c_core = REL_SHIFT*(theta_end2 - theta_sw)/ZETA0
c_wing = REL_SHIFT*(theta_end - theta_end2)/ZETA0
closure = HEAT_CAPACITY*(theta_end - 1)/out['Q_loss'][-1] - 1
np.savez(OUT, E_DP=E_DP, zeta0=ZETA0, A_eff=A_EFF, dtheta=DTHETA, c_guess=C_GUESS, g_max=G_MAX,
         kappa=KAPPA, heat_capacity=HEAT_CAPACITY, rel_shift=REL_SHIFT, x_start=X_START,
         x_sw=X_SW, x_end2=X_END2, x_end3=X_END3, wdot_fast=WDOT_FAST, dt=DT, N=N, L=L,
         seed=SEED, theta_tol=THETA_TOL, t_stall=T_STALL, t_smooth=T_SMOOTH,
         stall_frac=STALL_FRAC, ws_lit=WS_LIT, diag_every=DIAG_EVERY, t_sw1=T1, t_sw2=model.t2,
         t_end=model.t, theta_sw=theta_sw, theta_end2=theta_end2, theta_end=theta_end,
         stage2_end=stage2_end, c_core=c_core, c_wing=c_wing, Delta_bare=Delta_bare,
         Delta_eff=Delta_eff_series, **out)
print(f'{OUT.stem}: c_core = {c_core:.3f}, c_wing = {c_wing:.3f} (stage 2 {stage2_end}), '
      f'theta_end - 1 = {theta_end - 1:.4e}, Q_in = {out["Q_in"][-1]:.4e} W_*, '
      f'budget_err/Q_in = {out["budget_err"][-1]/out["Q_in"][-1]:+.1e}, heat closure '
      f'{closure:+.1e}, wall {(time.time() - wall0)/3600:.2f} h', flush=True)
CKPT.unlink()
PART.unlink()
print(f'Wrote {OUT}', flush=True)
