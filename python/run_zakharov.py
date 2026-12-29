"""
Driven Zakharov runs for dark-photon resonant conversion over a registry of cases.

Workflow:
  1. For each case in CASES, build the solver (zakharov.py) and seed sideband noise.
  2. Advance in N_CHUNKS chunks; after each chunk, append the diagnostics and write a
     checkpoint, so an interrupted run resumes from the last chunk.
  3. Save the diagnostic table and the snapshots; a case whose table is already in RUN_DIR
     or in ARCHIVE_DIR is skipped on rerun.

Units: x [lambda_De], t [1/omega_p], energies [W_* = n0 T_e/2], powers [omega_p W_*].

Directories: RUN_DIR is where a job reads and writes (submit.sh points it to scratch through
DPNL_RUN_DIR and copies it into ARCHIVE_DIR when the job ends); ARCHIVE_DIR = data/raw/zakharov
is the persistent archive and the default RUN_DIR.

Output:
  RUN_DIR/{tag}.dat        diagnostics, at most N_DIAG_MAX rows
  RUN_DIR/{tag}_snaps.npz  |E|^2 and nu snapshots (keys snap_t, snap_I, snap_nu)
  RUN_DIR/{tag}.ckpt.npz   last checkpoint (state + accumulators)
  RUN_DIR/{tag}_part.npz   diagnostics and snapshots so far (removed when the case finishes),
                           with the time ckpt_t and the count ckpt_chunk of the checkpoint
                           written just before it; a resume whose checkpoint time disagrees
                           stops the case (the pair was cut between the two writes)

Exit status: 1 if any selected case failed (after the others have run), else 0.

Columns: t [1/omega_p]  W0 [W_*]  Ws [W_*]  P_in [omega_p W_*]  P_loss [omega_p W_*]
         Q_in [W_*]  Q_loss [W_*]  budget_err [W_*]  nu_rms
"""

import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from zakharov import (DrivenZakharov, HeatedZakharov, me_over_mp, Gamma_c_RN, k_c_RN, nu_s_def,
                      savez_atomic)


# ---- configuration --------------------------------------------------
# Cases: (label, ndim, N, L [lambda_De], E_DP = v_q^D/v_th, wdot [omega_p^2],
#         t_cross [1/omega_p], T_end [1/omega_p], dt [1/omega_p][, overrides]); wdot = 0 holds
#         the drive on resonance. The optional overrides dict replaces any of the defaults below
#         (nu_s, k_c, Gamma_c, Ti_over_Te, seed, tag, heating keys, theta_tol, T_on). Only cases
#         whose label is in RUN_LABELS run.
# Sweeps run Delta from -X to +X with X = 4e-3 omega_p (~6 |zeta| measured in Z1a), so
# t_cross = X/wdot and T_end = 2X/wdot. Cosmologically omega_p falls, so wdot > 0.
# dt = 2 for the slow sweeps: at fixed resonance it moves late <P_in> by -9% (1.2 sigma) and
# Q_in by -3% against dt = 1 (one-off check dt_concurrency_check.py), and halves the cost;
# label Znum repeats the comparison on the Zp sweep.
CASES = [
    ('Z1a', 2, 512, 1024.0, 1e-4, 0.0, 0.0, 1e5, 1.0),       # fixed resonance, Stage IV?
    ('Z1a', 1, 512, 1024.0, 1e-4, 0.0, 0.0, 1e5, 1.0),       # 1D control: no collapse
    ('Z2d', 1, 512, 1024.0, 1e-4, 1e-7, 4e4, 8e4, 1.0),      # |zeta| t_LZ ~ 2
    ('Z2d', 1, 512, 1024.0, 1e-4, 1e-8, 4e5, 8e5, 1.0),      # |zeta| t_LZ ~ 6
    ('Z2d', 2, 512, 1024.0, 1e-4, 1e-7, 4e4, 8e4, 1.0),      # |zeta| t_LZ ~ 2
    ('Z2d', 2, 512, 1024.0, 1e-4, 1e-8, 4e5, 8e5, 1.0),      # |zeta| t_LZ ~ 6
    ('Z2d-slow', 1, 512, 1024.0, 1e-4, 3e-9, 4e-3/3e-9, 8e-3/3e-9, 2.0),  # |zeta| t_LZ ~ 12
    ('Z2d-slow', 1, 512, 1024.0, 1e-4, 1e-9, 4e-3/1e-9, 8e-3/1e-9, 2.0),  # |zeta| t_LZ ~ 20
    ('Z2d-slow', 2, 512, 1024.0, 1e-4, 3e-9, 4e-3/3e-9, 8e-3/3e-9, 2.0),  # |zeta| t_LZ ~ 12
    ('Z2d-slow', 2, 512, 1024.0, 1e-4, 1e-9, 4e-3/1e-9, 8e-3/1e-9, 2.0),  # |zeta| t_LZ ~ 20
    # Weaker drives (2D). Li et al. Eq. (14), P_in ~ E_DP^(4/3), implies |zeta| ~ E_DP^(2/3):
    # |zeta| ~ 2.8e-4 (3e-5) and 1.4e-4 (1e-5) omega_p, so wdot = (|zeta|/A)^2 keeps
    # A = |zeta| t_LZ at 6 and 12, and X = 6.35 |zeta|. The box grows so the pump MI band
    # (k_MI ~ W0^(1/2)) keeps ~2 modes below k_MI, as at 1e-4; dx = 2 is unchanged.
    ('Zw3e-5', 2, 768, 1536.0, 3e-5, 0.0, 0.0, 3e5, 2.0),                      # zeta, P_ss
    ('Zw3e-5', 2, 768, 1536.0, 3e-5, 2.2e-9, 1.8e-3/2.2e-9, 3.6e-3/2.2e-9, 2.0),     # A ~ 6
    ('Zw3e-5', 2, 768, 1536.0, 3e-5, 5.5e-10, 1.8e-3/5.5e-10, 3.6e-3/5.5e-10, 2.0),  # A ~ 12
    ('Zw1e-5', 2, 1024, 2048.0, 1e-5, 0.0, 0.0, 6e5, 2.0),                     # zeta, P_ss
    ('Zw1e-5', 2, 1024, 2048.0, 1e-5, 5e-10, 8.6e-4/5e-10, 1.72e-3/5e-10, 2.0),      # A ~ 6
    # Sensitivity of the A ~ 6 sweep at 3e-5 (Q_in/Q_lin = 0.71 at the defaults). Each model
    # variant also gets its own fixed-resonance run, so A uses its own measured |zeta|.
    ('Zs-nus', 2, 768, 1536.0, 3e-5, 0.0, 0.0, 3e5, 2.0, {'nu_s': 0.25}),
    ('Zs-nus', 2, 768, 1536.0, 3e-5, 2.2e-9, 1.8e-3/2.2e-9, 3.6e-3/2.2e-9, 2.0, {'nu_s': 0.25}),
    ('Zs-nus', 2, 768, 1536.0, 3e-5, 0.0, 0.0, 3e5, 2.0, {'nu_s': 1.0}),
    ('Zs-nus', 2, 768, 1536.0, 3e-5, 2.2e-9, 1.8e-3/2.2e-9, 3.6e-3/2.2e-9, 2.0, {'nu_s': 1.0}),
    ('Zs-kc', 2, 768, 1536.0, 3e-5, 0.0, 0.0, 3e5, 2.0, {'k_c': 0.125}),
    ('Zs-kc', 2, 768, 1536.0, 3e-5, 2.2e-9, 1.8e-3/2.2e-9, 3.6e-3/2.2e-9, 2.0, {'k_c': 0.125}),
    ('Zs-kc', 2, 768, 1536.0, 3e-5, 0.0, 0.0, 3e5, 2.0, {'k_c': 0.5}),
    ('Zs-kc', 2, 768, 1536.0, 3e-5, 2.2e-9, 1.8e-3/2.2e-9, 3.6e-3/2.2e-9, 2.0, {'k_c': 0.5}),
    ('Zs-Gc', 2, 768, 1536.0, 3e-5, 0.0, 0.0, 3e5, 2.0, {'Gamma_c': 2.0}),
    ('Zs-Gc', 2, 768, 1536.0, 3e-5, 2.2e-9, 1.8e-3/2.2e-9, 3.6e-3/2.2e-9, 2.0, {'Gamma_c': 2.0}),
    ('Zs-Gc', 2, 768, 1536.0, 3e-5, 0.0, 0.0, 3e5, 2.0, {'Gamma_c': 8.0}),
    ('Zs-Gc', 2, 768, 1536.0, 3e-5, 2.2e-9, 1.8e-3/2.2e-9, 3.6e-3/2.2e-9, 2.0, {'Gamma_c': 8.0}),
    ('Zs-Ti', 2, 768, 1536.0, 3e-5, 0.0, 0.0, 3e5, 2.0, {'Ti_over_Te': 0.3}),
    ('Zs-Ti', 2, 768, 1536.0, 3e-5, 2.2e-9, 1.8e-3/2.2e-9, 3.6e-3/2.2e-9, 2.0, {'Ti_over_Te': 0.3}),
    ('Zs-seed', 2, 768, 1536.0, 3e-5, 2.2e-9, 1.8e-3/2.2e-9, 3.6e-3/2.2e-9, 2.0, {'seed': 1}),
    # Strong-drive 3D candidate at 1e-3, NOT run: its 2D twin peaks at W0 = 3.2 W_*, outside
    # Zakharov validity, and deposits 1.00 Q_lin (a different regime from <= 3e-4).
    ('Z3d-strong', 3, 192, 576.0, 1e-3, 0.0, 0.0, 3e4, 2.0),
    ('Z3d-strong', 3, 192, 576.0, 1e-3, 2.67e-7, 0.02/2.67e-7, 0.04/2.67e-7, 2.0),
    ('Z3d-2d-strong', 2, 192, 576.0, 1e-3, 0.0, 0.0, 3e4, 2.0),
    ('Z3d-2d-strong', 2, 192, 576.0, 1e-3, 2.67e-7, 0.02/2.67e-7, 0.04/2.67e-7, 2.0),
    # 3D point at 3e-4 and its 2D twin (dx = 3, same as dx = 2 to 3%; dt = 2, 1% from dt = 1).
    # 2D |zeta|(3e-4) = 1.264e-3 omega_p: wdot = (|zeta|/4)^2 = 1e-7 gives A ~ 4, X = 8e-3.
    # 2D A ~ 6 at 3e-4 peaks at W0 = 0.77 and deposits 0.69 Q_lin (weak-drive family).
    ('Z3d', 3, 256, 768.0, 3e-4, 0.0, 0.0, 3e4, 2.0),                          # zeta, P_ss
    ('Z3d', 3, 256, 768.0, 3e-4, 1e-7, 8e-3/1e-7, 1.6e-2/1e-7, 2.0),                # A ~ 4
    ('Z3d-2d', 2, 256, 768.0, 3e-4, 0.0, 0.0, 3e4, 2.0),
    ('Z3d-2d', 2, 256, 768.0, 3e-4, 1e-7, 8e-3/1e-7, 1.6e-2/1e-7, 2.0),
    # Zakharov twins of the 2D PIC overlap sweeps at 3e-3 (|zeta| = 6.2e-3, X = 4 |zeta|).
    ('Zo', 2, 176, 352.0, 3e-3, 0.0, 0.0, 3e4, 1.0),                           # zeta, P_ss
    ('Zo', 2, 176, 352.0, 3e-3, 9.68e-6, 0.0249/9.68e-6, 0.0498/9.68e-6, 1.0),       # A ~ 2
    ('Zo', 2, 176, 352.0, 3e-3, 2.42e-6, 0.0249/2.42e-6, 0.0498/2.42e-6, 1.0),       # A ~ 4
    # ES PIC twin at the universal point (1e-4, 1e-8; max W0/Q_lin 0.18 at L 1024): half the
    # box and a +-2e-3 window (+-3 |zeta|), against the L = 1024, +-4e-3 run above.
    ('Zp', 2, 256, 512.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 1.0),
    # 3D at the same point and grid (dx = 2), dt = 2 (moves 2D Q_in by ~-3%, see above). The
    # fixed run gives the 3D |zeta|, hence A; its 2D twin is Zp.
    ('Z3p', 3, 256, 512.0, 1e-4, 0.0, 0.0, 3e4, 2.0),                          # zeta, P_ss
    ('Z3p', 3, 256, 512.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 2.0),                  # A ~ 6
    # Risk 0 (DPDM_SWEPT_RESONANCE.md): does the fixed-resonance turbulent absorber age?
    # P_in(t) to 1e7/omega_p on the Zp grid, three decades past Z1a's 1e5 (a = -0.12 +- 0.26).
    ('Zlong', 2, 256, 512.0, 1e-4, 0.0, 0.0, 1e7, 1.0),
    # F1 confirmation: a real sweep at A ~ 40 (37 with the late |zeta| 5.2e-4, 49 with 6.9e-4)
    # against the detuning-scan limit f_inf = 0.57 +- 0.12. Zp window; dt = 2 (~-3% on Q_in).
    ('ZA40', 2, 256, 512.0, 1e-4, 2e-10, 2e-3/2e-10, 4e-3/2e-10, 2.0),
    # F2 heating test, fixed-T twin of ES PIC H3/H3-cool: window -1.5 to +3 |zeta(3e-4)|.
    ('Zh', 2, 256, 512.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 1.0),
    # 3D plateau, step 1: long 3D fixed run (settled |zeta|, ageing over a decade); its final
    # state seeds the 3D detuning scan. Seed 1 keeps the tag distinct from Z3p's 3e4 run.
    ('Z3long', 3, 256, 512.0, 1e-4, 0.0, 0.0, 3e5, 2.0, {'seed': 1}),
    # Seed scatter of the fluid model at the two ES PIC sweep points (Zp: P1; Zh: H3).
    ('Zseed', 2, 256, 512.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 1.0, {'seed': 1}),
    ('Zseed', 2, 256, 512.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 1.0, {'seed': 2}),
    ('Zseed', 2, 256, 512.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 1.0, {'seed': 1}),
    ('Zseed', 2, 256, 512.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 1.0, {'seed': 2}),
    # Weak drive, below the ion-acoustic line (W/nT ~ m_e/m_i near E_DP ~ 5e-6; the tested
    # 1e-5-1e-4 sit above it, the bounds at 2-6e-7 below). |zeta| = 5.3e-5 from the E^0.70
    # fit; wdot = (zeta/6)^2 for A ~ 6, window -1.5..+3 |zeta| as Zh. The box keeps
    # L ~ E^-0.3 from L = 2048 at 1e-5. Fixed and sweep run as separate jobs (labels).
    ('Zw3e-6f', 2, 1536, 3072.0, 3e-6, 0.0, 0.0, 1.5e6, 2.0),
    ('Zw3e-6s', 2, 1536, 3072.0, 3e-6, 7.8e-11, 1.5*5.3e-5/7.8e-11, 4.5*5.3e-5/7.8e-11, 2.0),
    # Stage 2, below the line ((W/nT)/mu ~ 0.38). Sweep only: |zeta| = 2.39e-5 from the
    # E^0.71 fit (2% accurate at 3e-6); wdot = 1.6e-11 gives A ~ 6; box L ~ E^-0.3 from 3072.
    ('Zw1e-6s', 2, 2048, 4096.0, 1e-6, 1.6e-11, 1.5*2.39e-5/1.6e-11, 4.5*2.39e-5/1.6e-11, 2.0),
    # Numerical settings at the Zp point, three seeds each, against Zp and Zseed (dt = 1,
    # dx = 2, seeds 0-2): time step 2 (dt is not in the file tag, hence the 'dt2' tag) and
    # grid spacing 3 (N = 176, L = 528: the box is 3% larger than Zp's).
    ('Znum', 2, 256, 512.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 2.0, {'seed': 0, 'tag': 'dt2'}),
    ('Znum', 2, 256, 512.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 2.0, {'seed': 1, 'tag': 'dt2'}),
    ('Znum', 2, 256, 512.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 2.0, {'seed': 2, 'tag': 'dt2'}),
    ('Znum', 2, 176, 528.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 1.0, {'seed': 0}),
    ('Znum', 2, 176, 528.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 1.0, {'seed': 1}),
    ('Znum', 2, 176, 528.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 1.0, {'seed': 2}),
    # Pre-recombination checks (HeatedZakharov), all at the Zh point: E_DP = 3e-4, wdot = 1e-8
    # (A = 12.6 with |zeta0| = 1.264e-3), window -1.5..+3 |zeta0|.
    # Collisions: damping nu_ei/2 on every Langmuir mode at nu_ei/(2|zeta0|) = 0.01 (the
    # pre-recombination value is 0.004-0.009), 0.1 and 1; T fixed. Reference: Zh and its seeds.
    *[('Zcoll', 2, 256, 512.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 1.0,
       {'nu_ei0': 2*r*1.264e-3}) for r in (0.01, 0.1, 1.0)],
    # Heating. The turbulence scale grows with T (box ~ T^0.65 in lambda_De0), so the hottest
    # runs use L = 3072 (label ZheatL); each box has an unheated reference. dt = 2.
    # (a) Compton balance: T relaxes to T0 at nu_r = 2e-4 (5e3/omega_p: slower than the
    #     turbulence, 60x faster than the deposit), so T follows the local absorbed power;
    #     C = 5e-5/(nu_r (theta_peak - 1)) aims at a peak theta of 3, 10 and 30.
    # (b) No cooling: the heat accumulates; C = 8.5 W*/(theta_end - 1) aims at theta_end = 4.6
    #     (as the heated ES PIC run H3) and 30. Hydrogen has C = 6 (theta_end ~ 2.4).
    ('Zheat', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0),
    ('ZheatL', 2, 1536, 3072.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0),
    ('Zheat', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 0.083, 'relax_rate': 2e-4}),
    ('Zheat', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 0.025, 'relax_rate': 2e-4}),
    ('ZheatL', 2, 1536, 3072.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 0.0083, 'relax_rate': 2e-4}),
    ('Zheat', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 2.4}),
    ('ZheatL', 2, 1536, 3072.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 0.29}),
    # Second seed for the two Compton-balanced runs on the medium grid and their reference.
    ('Zheat-s1', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'seed': 1}),
    ('Zheat-s1', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 0.083, 'relax_rate': 2e-4, 'seed': 1}),
    ('Zheat-s1', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 0.025, 'relax_rate': 2e-4, 'seed': 1}),
    # Relativistic detuning by heating: Zheat-C10 (Compton-balanced, mean heating D ~ 7.4 over
    # the deposit window) with rel_shift chosen so that rel_shift D/|zeta0| = 2, 10 and 50, the
    # ratio of heating-induced shift to turbulent linewidth before recombination at z ~ 1e5,
    # 3e4 and 1e4 (rel_shift = R |zeta0|/D with |zeta0| = 1.264e-3, D = 7.4).
    # Analytic f = 1 - p/2 (notebook 03): the 3D linewidth exponent p needs a second 3D drive.
    # Fixed resonance at 3e-4 on the Z3long grid; |zeta| from the late half.
    ('Z3e3', 3, 256, 512.0, 3e-4, 0.0, 0.0, 1e5, 2.0),
    # Sweep direction (notebook 03): a fold in the response makes the deposit depend on the
    # direction of the sweep. Mirror images of Z2d-1D-w1e-8 (1D, f = 0.25) and Zp (2D, 0.716)
    # with wdot < 0: 1D (shift-dominated, gamma/|zeta| = 0.07) should change, 2D (0.7-0.8) not.
    ('Zrev', 1, 512, 1024.0, 1e-4, -1e-8, 4e-3/1e-8, 8e-3/1e-8, 1.0),
    ('Zrev', 2, 256, 512.0, 1e-4, -1e-8, 2e-3/1e-8, 4e-3/1e-8, 1.0),
    *[('Zrel', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
       {'heat_capacity': 0.025, 'relax_rate': 2e-4, 'rel_shift': round(R*1.264e-3/7.4, 7)})
      for R in (2, 10, 50)],
    # ---- Planned runs of next_runs/RUN_PLAN.md (2026-12-29), not run yet ----
    # A1: seeds 1 and 2 of ZA40. A label of their own, so that a job on an empty archive does
    # not rerun ZA40 seed 0.
    ('ZA40-seeds', 2, 256, 512.0, 1e-4, 2e-10, 2e-3/2e-10, 4e-3/2e-10, 2.0, {'seed': 1}),
    ('ZA40-seeds', 2, 256, 512.0, 1e-4, 2e-10, 2e-3/2e-10, 4e-3/2e-10, 2.0, {'seed': 2}),
    # A2 [PROVISIONAL]: the Zp sweep with the drive switched on gradually over T_on = 5e4
    # (sin^2 envelope, zakharov.DrivenZakharov), seeds 0-2, against Zp, Zp-s1, Zp-s2.
    *[('Zp-Ton', 2, 256, 512.0, 1e-4, 1e-8, 2e-3/1e-8, 4e-3/1e-8, 1.0,
       {'T_on': 5e4, 'seed': seed}) for seed in (0, 1, 2)],
    # B3: one slow 3D sweep, A = 4.64e-4/sqrt(3e-9) = 8.5, window -1.5..+3 |zeta_3D|.
    ('Z3slow', 3, 256, 512.0, 1e-4, 3e-9, 1.5*4.64e-4/3e-9, 4.5*4.64e-4/3e-9, 2.0),
    # C: Zw3e-6-A6 and Zw1e-5-A6 four times slower (A ~ 12), same grid and window.
    ('Zw3e-6-A12', 2, 1536, 3072.0, 3e-6, 1.885e-11, 1.5*5.21e-5/1.885e-11,
     4.5*5.21e-5/1.885e-11, 2.0),
    ('Zw1e-5-A12', 2, 1024, 2048.0, 1e-5, 1.09e-10, 8.6e-4/1.09e-10, 1.72e-3/1.09e-10, 2.0),
    # D, step 0: convergence of the heated solver on Zrel-10 (RK4 waves, Euler temperature,
    # operators refreshed at THETA_TOL): dt = 1 instead of 2 (dt is not in the tag, hence
    # 'dt1'), and THETA_TOL = 1e-5 instead of 1e-4. Accept if f/f_ref moves by < 3%.
    ('Zrel-conv', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 1.0,
     {'heat_capacity': 0.025, 'relax_rate': 2e-4, 'rel_shift': round(10*1.264e-3/7.4, 7),
      'tag': 'dt1'}),
    ('Zrel-conv', 2, 768, 1536.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 0.025, 'relax_rate': 2e-4, 'rel_shift': round(10*1.264e-3/7.4, 7),
      'theta_tol': 1e-5}),
    # D: unshifted twins that measure the mean heating D at the Zh point (Compton-balanced,
    # nu_r = 2e-4) at the z = 3e4 points of the two FIRAS curves (REVIEW_4): C = 2.7e-3 aims at
    # D ~ 68 (McDermott-Witte), C = 1.2e-2 at D ~ 15 (Arias). The box grows with the peak
    # temperature (L ~ T^0.65). [PROVISIONAL] C and box of D1.
    # The shifted runs D2, D2-s1 and D3 are NOT here: their rel_shift = sigma |zeta0|/D
    # (sigma = 33.3 for D2, 16.7 for D3) needs the D measured by these twins.
    ('ZheatD1-twin', 2, 3584, 7168.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 2.7e-3, 'relax_rate': 2e-4}),
    ('ZheatD3-twin', 2, 1536, 3072.0, 3e-4, 1e-8, 1.5*1.264e-3/1e-8, 4.5*1.264e-3/1e-8, 2.0,
     {'heat_capacity': 1.2e-2, 'relax_rate': 2e-4}),
    # L1-5: fixed resonance at the Zh point with T_i/T_e = 0.5 (IGM-like ions, which
    # HeatedZakharov cannot follow); compare |zeta| and P_in with Z3d-2d-fixed and Zh.
    ('Zh-TiTe0.5-fixed', 2, 256, 512.0, 3e-4, 0.0, 0.0, 3e4, 2.0, {'Ti_over_Te': 0.5}),
    # L2: fixed resonance at weaker drive for the linewidth law; box L ~ E^-0.3 and settling
    # time ~ 1/|zeta|, scaled from Zw3e-6f. [PROVISIONAL] the box of L2-2.
    ('Zw1e-6f', 2, 2048, 4096.0, 1e-6, 0.0, 0.0, 4.5e6, 2.0),
    ('Zw3e-7f', 2, 3072, 6144.0, 3e-7, 0.0, 0.0, 1e7, 2.0),
]
# Finished cases are skipped; unfinished ones resume. A job script may override the labels
# with ZAK_LABELS (comma-separated) so that independent groups run as parallel jobs.
RUN_LABELS = tuple((os.environ.get('ZAK_LABELS') or 'Z2d,Z2d-slow').split(','))

MU = me_over_mp               # m_e/m_i
DELTA0 = 0.0                  # detuning at t_cross [omega_p]
Ws0 = 1e-12                   # seed sideband energy [W_*]
THETA_TOL = 1e-4              # heated runs: rebuild operators when T moves by 0.01%
DEFAULTS = {'nu_s': nu_s_def,             # Gamma_s/omega_s
            'k_c': k_c_RN,                # damping cutoff [1/lambda_De]
            'Gamma_c': Gamma_c_RN,        # damping coefficient [omega_p]
            'Ti_over_Te': 1.0,
            'seed': 0,
            'tag': '',                    # appended to the file tag after the seed when set
            # Heated plasma (zakharov.HeatedZakharov); the defaults give the base model:
            'heat_capacity': np.inf,      # C [W_*0]; 6 = hydrogen, smaller heats faster
            'relax_rate': 0.0,            # relaxation of T to T0 (Compton) [omega_p]
            'nu_ei0': 0.0,                # electron-ion collision rate at T0 [omega_p]
            'rel_shift': 0.0,             # (5/4) T0/m_e c^2: Langmuir downshift per unit theta - 1
            'theta_tol': THETA_TOL,       # heated runs: relative theta move between rebuilds
            'T_on': 0.0}                  # drive switch-on time [1/omega_p]; 0 = abrupt start
HEAT_KEYS = ('heat_capacity', 'relax_rate', 'nu_ei0', 'rel_shift')

N_CHUNKS = 50                 # checkpoints per run (at least every 1e4/omega_p)
N_DIAG_MAX = 200_000          # diagnostic rows per run (at least every 10 steps)
N_SNAPS = 200                 # |E|^2, nu snapshots per run
SNAP_N = 256
SNAP_N_3D = 64                # 3D snapshots strided to 64^3: 200 x 64^3 x 2 float32 = 0.4 GB
PROGRESS_EVERY = 10000
USE_GPU = True                # 2D/3D only; 1D runs faster on CPU (GPU is launch-bound)
VERSION = 'v0'

# Job I/O on home stalled job 62428898 (2026-12-02) and scratch purges after 8 weeks, so a
# job runs in scratch (submit.sh sets DPNL_RUN_DIR) and is copied to the archive when it ends.
ARCHIVE_DIR = HERE.parent / 'data' / 'raw' / 'zakharov'       # persistent archive
RUN_DIR = Path(os.environ.get('DPNL_RUN_DIR') or ARCHIVE_DIR)  # job I/O
SNAP_KEYS = ('snap_t', 'snap_I', 'snap_nu')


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
              f'that it matches {ckpt_path.name} (t = {t_ckpt:.1f}/omega_p); resuming anyway',
              flush=True)
        return 0
    t_part = float(part['ckpt_t'])
    if abs(t_part - t_ckpt) > 1e-9*max(1.0, abs(t_ckpt)):
        raise RuntimeError(f'{ckpt_path.name} is at t = {t_ckpt:.6f}/omega_p but {part_path.name}'
                           f' was written with the checkpoint at t = {t_part:.6f} (chunk '
                           f'{int(part["ckpt_chunk"])}): the job stopped between the two writes. '
                           f'Delete both files to restart the case from t = 0, or restore a '
                           f'matching pair (e.g. from the archive)')
    return int(part['ckpt_chunk'])


def case_tag(ndim, N, L, E_DP, wdot, pars):
    """File tag encoding the run parameters; k_c, Gamma_c, Ti/Te, the heating keys, theta_tol,
    T_on and the free 'tag' appear only when they differ from DEFAULTS, so tags of default runs
    are unchanged."""
    extra = ''.join(f'_{short}{pars[key]:g}' for key, short in
                    (('k_c', 'kc'), ('Gamma_c', 'Gc'), ('Ti_over_Te', 'TiTe'),
                     ('heat_capacity', 'C'), ('relax_rate', 'nur'), ('nu_ei0', 'nuei'),
                     ('rel_shift', 'rel'), ('theta_tol', 'ttol'), ('T_on', 'Ton'))
                    if pars[key] != DEFAULTS[key])
    suffix = f'_{pars["tag"]}' if pars['tag'] else ''
    return (f'zak{ndim}d_Edp{E_DP:.0e}_N{N}_L{L:.0f}_nus{pars["nu_s"]:g}{extra}'
            f'_wdot{wdot:.0e}_seed{pars["seed"]}{suffix}_{VERSION}')


def run_case(ndim, N, L, E_DP, wdot, t_cross, T_end, dt, overrides=None):
    """Run one case to T_end with chunked checkpoints; return the path of its .dat table."""
    unknown = set(overrides or {}) - set(DEFAULTS)
    if unknown:
        raise ValueError(f'unknown overrides {sorted(unknown)}; allowed: {sorted(DEFAULTS)}')
    pars = {**DEFAULTS, **(overrides or {})}
    T_chunk = max(1e4, T_end/N_CHUNKS)                    # [1/omega_p]
    diag_every = max(10, int(T_end/dt/N_DIAG_MAX))         # steps
    snap_every = max(1, int(T_end/dt/N_SNAPS))             # steps
    tag = case_tag(ndim, N, L, E_DP, wdot, pars)
    out_dat = RUN_DIR / f'{tag}.dat'
    out_snaps = RUN_DIR / f'{tag}_snaps.npz'
    out_ckpt = RUN_DIR / f'{tag}.ckpt.npz'
    out_part = RUN_DIR / f'{tag}_part.npz'
    for done_dat in (out_dat, ARCHIVE_DIR / f'{tag}.dat'):
        if done_dat.exists():
            print(f'{tag}: done already ({done_dat.parent}), skipping', flush=True)
            return done_dat

    heated = any(pars[key] != DEFAULTS[key] for key in HEAT_KEYS)
    model_kw = dict(mu=MU, Ti_over_Te=pars['Ti_over_Te'], Gamma_c=pars['Gamma_c'],
                    k_c=pars['k_c'], nu_s=pars['nu_s'], Delta0=DELTA0, wdot=wdot,
                    t_cross=t_cross, use_gpu=USE_GPU and ndim > 1, T_on=pars['T_on'])
    if heated:
        model = HeatedZakharov(ndim, N, L, E_DP, heat_capacity=pars['heat_capacity'],
                               relax_rate=pars['relax_rate'], nu_ei0=pars['nu_ei0'],
                               rel_shift=pars['rel_shift'],
                               theta_tol=pars['theta_tol'], **model_kw)
    else:
        model = DrivenZakharov(ndim, N, L, E_DP, **model_kw)
    keys = model.diag_keys

    if out_ckpt.exists() and out_part.exists():
        model.load_state(out_ckpt)
        part = np.load(out_part)
        n_ckpt = check_resume_pair(out_ckpt, out_part, part, model.t)
        diag = {key: list(part[key]) for key in keys}
        snaps = {key: list(part[key]) for key in SNAP_KEYS if key in part}
        print(f'{tag}: resumed at t = {model.t:.1f}/omega_p', flush=True)
    else:
        model.seed_noise(Ws0, seed=pars['seed'])
        diag = {key: [] for key in keys}
        snaps = {}
        n_ckpt = 0

    backend = 'cupy' if model.xp is not np else 'numpy'
    print(f'{tag}: backend = {backend}, dx = {model.dx:.3f} lambda_De, '
          f'kmax = {model.kmax:.3f}/lambda_De, dt = {dt}, steps = {int((T_end - model.t)/dt)}',
          flush=True)

    # --- Chunked advance with checkpoints ---
    while model.t < T_end - 0.5*dt:
        t_next = min(model.t + T_chunk, T_end)
        chunk = model.run(t_next, dt, diag_every=diag_every, snap_every=snap_every,
                          snap_N=SNAP_N if ndim < 3 else SNAP_N_3D,
                          progress_every=PROGRESS_EVERY)
        for key in keys:
            diag[key].extend(chunk[key])
        for key in SNAP_KEYS:
            if key in chunk and len(chunk[key]):
                snaps.setdefault(key, []).extend(chunk[key])

        model.save_state(out_ckpt)
        n_ckpt += 1
        savez_atomic(out_part, ckpt_t=model.t, ckpt_chunk=n_ckpt,
                     **{key: np.array(val) for key, val in {**diag, **snaps}.items()})
        print(f'  checkpoint t = {model.t:.1f}/omega_p, budget_err = '
              f'{diag["budget_err"][-1]:.2e}', flush=True)

    # --- Save ---
    rows = np.column_stack([np.array(diag[key]) for key in keys])
    header = (f'ndim={ndim} N={N} L={L} E_DP={E_DP:.3e} mu={MU:.6e} '
              f'Ti/Te={pars["Ti_over_Te"]} Gamma_c={pars["Gamma_c"]} k_c={pars["k_c"]} '
              f'nu_s={pars["nu_s"]} Delta0={DELTA0} wdot={wdot:.3e} t_cross={t_cross} '
              f'Ws0={Ws0:.1e} seed={pars["seed"]} dt={dt}'
              + ''.join(f' {key}={pars[key]:g}' for key in HEAT_KEYS
                        if heated and (key != 'rel_shift' or pars[key]))
              + ''.join(f' {key}={pars[key]:g}' for key in ('theta_tol', 'T_on')
                        if pars[key] != DEFAULTS[key]) + '\n'
              f't [1/omega_p]  W0 [W_*]  Ws [W_*]  P_in [omega_p W_*]  P_loss [omega_p W_*]  '
              f'Q_in [W_*]  Q_loss [W_*]  budget_err [W_*]  nu_rms'
              + ('  theta  Q_cool [W_*]' if heated else ''))
    np.savetxt(out_dat, rows, header=header, fmt='%.8e')
    if snaps:
        np.savez(out_snaps, **{key: np.array(val) for key, val in snaps.items()})
    out_part.unlink()
    rel_err = diag['budget_err'][-1]/max(diag['Q_in'][-1], 1e-300)
    print(f'Wrote {out_dat}  (final budget_err/Q_in = {rel_err:.1e})', flush=True)
    return out_dat


# ---- main loop ------------------------------------------------------
RUN_DIR.mkdir(parents=True, exist_ok=True)
selected = [case for case in CASES if case[0] in RUN_LABELS]
if not selected:
    labels = sorted({case[0] for case in CASES})
    raise ValueError(f'no cases with labels {RUN_LABELS}; labels are {labels}')

n_fail = 0
for i in range(len(selected)):
    try:
        run_case(*selected[i][1:])
    except Exception as exc:  # keep going; the checkpoint lets this case resume later
        print(f'  [FAIL] case {selected[i]}: {exc}', flush=True)
        n_fail += 1
print(f'{len(selected) - n_fail}/{len(selected)} cases finished', flush=True)
if n_fail:
    sys.exit(1)
