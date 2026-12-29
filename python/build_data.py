"""
Build the compact data products in data/ from the raw run archive (data/raw).

Workflow:
  1. tables   For every run in RUNS, read the raw diagnostic table data/raw/{model}/{tag}.dat,
              parse the run parameters from its header and save the full table, losslessly, as
              data/tables/{tag}.npz. Write data/manifest.csv with one row per run.
  2. fdist    For the ES PIC runs in FDIST_LABELS, read the final particle checkpoint and save
              the electron and ion velocity distributions and their tail statistics to
              data/fdist/fdist_{label}.npz.
  3. snaps    Save selected |E|^2 and density snapshot frames of the runs in SNAP_LABELS to
              data/snaps/.

Runs whose raw table does not exist yet (queued or planned) are listed in the manifest with
status 'missing' and skipped; rerun this script when they finish.

Units: x [lambda_De], t [1/omega_p], energies [W_* = n0 T_e/2], powers [omega_p W_*],
velocities [v_th,e], E_DP = v_q/v_th, wdot [omega_p^2].

Output:
  data/tables/{tag}.npz        keys = column names of the raw table, plus 'header'
  data/manifest.csv            see MANIFEST_COLUMNS
  data/fdist/fdist_{label}.npz
  data/snaps/snaps_{name}.npz

Manifest columns (one row per run of RUNS):
  label, model, ndim       run label, 'zakharov' or 'espic', spatial dimension
  E_DP, wdot, t_cross      drive, sweep rate (0 = fixed resonance), crossing time
  T_end                    end of the run: header value (ES PIC) or last table time (Zakharov)
  N, L, dx, dt, seed       grid points per side, box side, L/N, time step, noise seed
  variant                  Zakharov: parameters that differ from MODEL_DEFAULTS, e.g.
                           'nu_s=0.25' ('-' if none); ES PIC: 'ppc=256 cool_every=100'
  n_rows, file, status     table rows; table path relative to data/; 'ok', 'missing' (no raw
                           table yet) or 'invalid' (raw table failed validation)
  job, job_name            Slurm job id ('login': login-node GPU; '': not submitted), name
  job_wall_h, job_node_h   wall time [h] and charge [node-hours] of that job,
                           job_node_h = NODE_FRACTION job_wall_h. Both are PER JOB: several
                           runs can share one job, so sum them over distinct jobs, never over
                           rows.
  checks                   check IDs that use the run
For a 'missing' run ndim, E_DP, N, L, dx and seed are read from its tag; the other parameters
are left empty.

Velocity distributions (fdist_{label}.npz), species s = 'e' (electrons), 'i' (ions), from the
final checkpoint. Velocities in v_th,e = sqrt(T_e/m_e) of the initial state; the mean of each
component is removed first (v -> v - <v>); histograms are particle counts.
  n_part, t                 macroparticles per species, checkpoint time
  {s}_sigma0                initial spread per component: 1 (e), sqrt(mu Ti/Te) (i)
  {s}_mean_xy               removed means (v_x, v_y)
  {s}_v_edges               linear bin edges, +-V_PAD max(|v_x|, |v_y|), N_V_BINS bins
  {s}_vx_hist, {s}_vy_hist  counts per bin of v_x and of v_y
  {s}_speed_edges           log bin edges of |v| = sqrt(v_x^2 + v_y^2), from SPEED_MIN sigma0
                            to V_PAD max|v|, N_SPEED_BINS bins
  {s}_speed_hist            counts per bin; {s}_speed_n_below: particles below the first edge
  Shape statistics, per component ('_xy') and their mean over the two components:
  {s}_sigma[_xy]            standard deviation sigma
  {s}_kurtosis[_xy]         excess kurtosis <(v/sigma)^4> - 3
  {s}_frac_4sigma[_xy]      fraction with |v_c| > 4 sigma; maxwell_frac_4sigma = erfc(4/sqrt 2)
  Core and tails (as first computed for the electrons of P1-age and H3 on 2026-12-10):
  {s}_sigma_core            MAD width of the core, 1.4826 median|v_x|
  {s}_T_core_over_T0        (sigma_core/sigma0)^2
  tail_cuts                 (3, 5, 10) [sigma_core]
  {s}_tail_number           fraction of particles with |v| > cut sigma_core
  {s}_tail_energy           their share of the kinetic energy, sum(v^2) over them / sum(v^2)
  {s}_sigma_all, {s}_T_over_T0, {s}_v_max
                            sqrt(<v^2>/2), (sigma_all/sigma0)^2 and max |v|

Snapshots (snaps_{name}.npz), on the 256^2 strided grid of the run:
  t, t_target, stage        frame times, the times aimed at, and a stage name per frame
  E2                        |E|^2 [W_*], float32 (n_frames, 256, 256). Zakharov: the envelope
                            intensity, uniform pump included. ES PIC: the grid field (k != 0).
  nu                        density perturbation delta n/n0, float32 (ES PIC: ions, which
                            carry the shot noise of 256 particles per cell)
  W0, nu_rms                table diagnostics at the first row at or after each frame time
  label, L, dx_snap         run label, box side and spacing of the stored grid [lambda_De]
Frames are chosen from the diagnostics of the run (a fixed-resonance run), with t_peak the
time of the largest pump energy W0 and t_end the last table time:
  'smooth pump'             snapshot nearest to 0.5 t_peak
  'pump peak'               snapshot nearest to t_peak
  'first collapse'          first snapshot after W0 has fallen below half its peak
  'developed turbulence'    snapshots nearest to 0.5 t_end and to t_end
"""

import csv
import re
import sys
from math import erfc, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from analysis import parse_header


# ---- configuration --------------------------------------------------
STAGES = ('tables', 'fdist', 'snaps')         # edit to rerun a subset

DATA_DIR = HERE.parent / 'data'
RAW_DIR = DATA_DIR / 'raw'                    # link to the persistent archive on CFS
TABLE_DIR = DATA_DIR / 'tables'
MANIFEST = DATA_DIR / 'manifest.csv'

NODE_FRACTION = 0.25                          # shared GPU QOS: 1/4 node-hour per wall-hour

# Slurm jobs: id -> (job name, wall time [h]). 'login' marks runs on the login-node GPU.
JOBS = {
    '62428898': ('zak_z2d_slow', 1.621),      # failed on a home-filesystem stall; kept 1D 3e-9
    '62574983': ('zak_z2d_slow', 6.821),
    '62604198': ('zak_zw3e-5', 4.899),
    '62604199': ('zak_zw1e-5', 4.484),
    '62632138': ('zak_zs-nus', 2.393),
    '62632142': ('zak_zs-kc', 2.231),
    '62632143': ('zak_zs-Gc', 2.276),
    '62632149': ('zak_zs-Ti', 2.118),
    '62723939': ('ov_g0', 0.904),             # Entity overlap gate (entity_scripts/)
    '62732491': ('esp_P1', 18.766),
    '62732494': ('esp_P1f', 1.452),
    '62758343': ('zak_3p', 10.225),
    '62819877': ('zak_long', 10.669),
    '62819926': ('zak_detune', 1.152),        # 2D detuning scan (data/detune/)
    '62823392': ('zak_A40', 10.842),
    '62859602': ('esp_age', 47.239),
    '62884368': ('esp_H3', 26.659),
    '62884369': ('esp_H3c', 27.008),
    '62884371': ('zak_Zh', 0.630),
    '62972162': ('zak_3long', 7.133),
    '62972165': ('zak_seed', 2.206),
    '62972248': ('zak_det3d', 11.376),        # 3D detuning scan (data/detune/)
    '63396858': ('zak_w3e6f', 3.966),
    '63396859': ('zak_w3e6s', 8.076),
    '63426755': ('zak_w1e6s', 29.505),        # 1e-6 sweep, below the ion-acoustic line
    '63575850': ('zak_coll', 1.871),          # collisional damping (check G5)
    '63575851': ('zak_heat', 1.409),          # heating, medium grid (check G4)
    '63575853': ('zak_heatL', 4.634),         # heating, large grid (check G4)
    '63611750': ('zak_heat_s1', 1.006),       # heating, second seed (check G4)
    '63632693': ('esp_HHS1Dn', 0.047),        # HHS-parameter sweep, quasi-1D, noisy (check J2)
    '63632855': ('esp_HHS2D', 3.801),         # HHS-parameter sweep, 2D (check J2)
    '63632856': ('esp_HHS1D', 7.114),         # HHS-parameter sweep, quasi-1D, quiet (check J2)
    '63695756': ('esp_HHSchk', 0.373),        # v = 1 and literal-ramp cross-checks (check J3)
    '63717862': ('zak_rel', 1.021),           # relativistic self-detuning (check G6)
    '63766309': ('zak_3e3', 2.385),           # 3D linewidth at a second drive (check C7)
    '63766310': ('zak_rev', 0.569),           # reversed sweeps, 1D and 2D (check C8)
    '63433092': ('zak_Znum', 2.049),          # numerical-settings reruns (check A3)
}

# Runs: (label, model, tag, job, checks). `tag` names the raw table {tag}.dat; `job` is a key
# of JOBS, 'login', or '' for a run not yet submitted; `checks` are the check IDs of
# notebooks/00_overview.ipynb that use the run.
_Z1 = 'zak1d_Edp1e-04_N512_L1024_nus0.5'
_Z2 = 'zak2d_Edp1e-04_N512_L1024_nus0.5'
_ZP = 'zak2d_Edp1e-04_N256_L512_nus0.5'
_ZW = 'zak2d_Edp3e-05_N768_L1536'
_ZH = 'zak2d_Edp3e-04_N256_L512_nus0.5'
_ZH768 = 'zak2d_Edp3e-04_N768_L1536_nus0.5'
_ZH1536 = 'zak2d_Edp3e-04_N1536_L3072_nus0.5'
_HHS = 'esp2d_Edp1e-01_L1280'
RUNS = [
    # 1D Zakharov, E_DP = 1e-4
    ('Z1a-1D', 'zakharov', f'{_Z1}_wdot0e+00_seed0_v0', 'login', 'B2 C2'),
    ('Z2d-1D-w1e-7', 'zakharov', f'{_Z1}_wdot1e-07_seed0_v0', 'login', 'C2'),
    ('Z2d-1D-w1e-8', 'zakharov', f'{_Z1}_wdot1e-08_seed0_v0', 'login', 'C2'),
    ('Z2d-1D-w3e-9', 'zakharov', f'{_Z1}_wdot3e-09_seed0_v0', '62428898', 'C2'),
    ('Z2d-1D-w1e-9', 'zakharov', f'{_Z1}_wdot1e-09_seed0_v0', '62574983', 'C2'),
    # 2D Zakharov, E_DP = 1e-4, box 1024
    ('Z1a', 'zakharov', f'{_Z2}_wdot0e+00_seed0_v0', 'login', 'B1 B3 C1'),
    ('Z2d-w1e-7', 'zakharov', f'{_Z2}_wdot1e-07_seed0_v0', 'login', 'C1 D1 D2'),
    ('Z2d-w1e-8', 'zakharov', f'{_Z2}_wdot1e-08_seed0_v0', '62574983', 'A3 C1 C6 D2'),
    ('Z2d-w3e-9', 'zakharov', f'{_Z2}_wdot3e-09_seed0_v0', '62574983', 'C1 C6 D2'),
    ('Z2d-w1e-9', 'zakharov', f'{_Z2}_wdot1e-09_seed0_v0', '62574983', 'C1 C6 D2'),
    # 2D Zakharov, E_DP = 1e-4, box 512 (the ES PIC grid)
    ('Zlong', 'zakharov', f'{_ZP}_wdot0e+00_seed0_v0', '62819877', 'B4 F1 H1'),
    ('Zp', 'zakharov', f'{_ZP}_wdot1e-08_seed0_v0', 'login', 'A3 D2 E2 E5'),
    ('Zp-s1', 'zakharov', f'{_ZP}_wdot1e-08_seed1_v0', '62972165', 'A3 E5'),
    ('Zp-s2', 'zakharov', f'{_ZP}_wdot1e-08_seed2_v0', '62972165', 'A3 E5'),
    ('ZA40', 'zakharov', f'{_ZP}_wdot2e-10_seed0_v0', '62823392', 'C5 D2'),
    # 2D Zakharov, E_DP = 3e-5: defaults
    ('Zw3e-5-fixed', 'zakharov', f'{_ZW}_nus0.5_wdot0e+00_seed0_v0', '62604198', 'B3 C3 H1'),
    ('Zw3e-5-A6', 'zakharov', f'{_ZW}_nus0.5_wdot2e-09_seed0_v0', '62604198',
     'C3 C6 D2 E1 E5 H4'),
    ('Zw3e-5-A6-s1', 'zakharov', f'{_ZW}_nus0.5_wdot2e-09_seed1_v0', '62632149', 'E5'),
    ('Zw3e-5-A11', 'zakharov', f'{_ZW}_nus0.5_wdot5e-10_seed0_v0', '62604198', 'C3 C6 D2'),
    # 2D Zakharov, E_DP = 3e-5: model-parameter variants (fixed run + A ~ 6 sweep each)
    ('Zs-nus0.25-fixed', 'zakharov', f'{_ZW}_nus0.25_wdot0e+00_seed0_v0', '62632138', 'E1'),
    ('Zs-nus0.25', 'zakharov', f'{_ZW}_nus0.25_wdot2e-09_seed0_v0', '62632138', 'E1'),
    ('Zs-nus1-fixed', 'zakharov', f'{_ZW}_nus1_wdot0e+00_seed0_v0', '62632138', 'E1'),
    ('Zs-nus1', 'zakharov', f'{_ZW}_nus1_wdot2e-09_seed0_v0', '62632138', 'E1'),
    ('Zs-kc0.125-fixed', 'zakharov', f'{_ZW}_nus0.5_kc0.125_wdot0e+00_seed0_v0', '62632142',
     'E1'),
    ('Zs-kc0.125', 'zakharov', f'{_ZW}_nus0.5_kc0.125_wdot2e-09_seed0_v0', '62632142', 'E1'),
    ('Zs-kc0.5-fixed', 'zakharov', f'{_ZW}_nus0.5_kc0.5_wdot0e+00_seed0_v0', '62632142', 'E1'),
    ('Zs-kc0.5', 'zakharov', f'{_ZW}_nus0.5_kc0.5_wdot2e-09_seed0_v0', '62632142', 'E1'),
    ('Zs-Gc2-fixed', 'zakharov', f'{_ZW}_nus0.5_Gc2_wdot0e+00_seed0_v0', '62632143', 'E1'),
    ('Zs-Gc2', 'zakharov', f'{_ZW}_nus0.5_Gc2_wdot2e-09_seed0_v0', '62632143', 'E1'),
    ('Zs-Gc8-fixed', 'zakharov', f'{_ZW}_nus0.5_Gc8_wdot0e+00_seed0_v0', '62632143', 'E1'),
    ('Zs-Gc8', 'zakharov', f'{_ZW}_nus0.5_Gc8_wdot2e-09_seed0_v0', '62632143', 'E1'),
    ('Zs-Ti0.3-fixed', 'zakharov', f'{_ZW}_nus0.5_TiTe0.3_wdot0e+00_seed0_v0', '62632149',
     'E1'),
    ('Zs-Ti0.3', 'zakharov', f'{_ZW}_nus0.5_TiTe0.3_wdot2e-09_seed0_v0', '62632149', 'E1'),
    # 2D Zakharov, weaker drives
    ('Zw1e-5-fixed', 'zakharov', 'zak2d_Edp1e-05_N1024_L2048_nus0.5_wdot0e+00_seed0_v0',
     '62604199', 'B3 C3 H1'),
    ('Zw1e-5-A6', 'zakharov', 'zak2d_Edp1e-05_N1024_L2048_nus0.5_wdot5e-10_seed0_v0',
     '62604199', 'C3 C6 D2 H4'),
    ('Zw3e-6-fixed', 'zakharov', 'zak2d_Edp3e-06_N1536_L3072_nus0.5_wdot0e+00_seed0_v0',
     '63396858', 'B3 F4 H1 H2'),
    ('Zw3e-6-A6', 'zakharov', 'zak2d_Edp3e-06_N1536_L3072_nus0.5_wdot8e-11_seed0_v0',
     '63396859', 'D2 H2 H4'),
    ('Zw1e-6-A6', 'zakharov', 'zak2d_Edp1e-06_N2048_L4096_nus0.5_wdot2e-11_seed0_v0',
     '63426755', 'H3 H4'),
    # 2D Zakharov, E_DP = 3e-4
    ('Zh', 'zakharov', 'zak2d_Edp3e-04_N256_L512_nus0.5_wdot1e-08_seed0_v0', '62884371',
     'D2 E5 G2'),
    ('Zh-s1', 'zakharov', 'zak2d_Edp3e-04_N256_L512_nus0.5_wdot1e-08_seed1_v0', '62972165',
     'E5'),
    ('Zh-s2', 'zakharov', 'zak2d_Edp3e-04_N256_L512_nus0.5_wdot1e-08_seed2_v0', '62972165',
     'E5'),
    ('Z3d-2d-fixed', 'zakharov', 'zak2d_Edp3e-04_N256_L768_nus0.5_wdot0e+00_seed0_v0', 'login',
     'B3'),
    ('Z3d-2d-A4', 'zakharov', 'zak2d_Edp3e-04_N256_L768_nus0.5_wdot1e-07_seed0_v0', 'login',
     'D1 D2'),
    # 2D Zakharov, strong drives (collapse after the crossing; outside Zakharov validity)
    ('Zstrong-fixed', 'zakharov', 'zak2d_Edp1e-03_N192_L576_nus0.5_wdot0e+00_seed0_v0',
     'login', 'B3'),
    ('Zstrong-A6', 'zakharov', 'zak2d_Edp1e-03_N192_L576_nus0.5_wdot3e-07_seed0_v0', 'login',
     'D1 D2'),
    ('Zo-fixed', 'zakharov', 'zak2d_Edp3e-03_N176_L352_nus0.5_wdot0e+00_seed0_v0', 'login',
     'B3'),
    ('Zo-A2', 'zakharov', 'zak2d_Edp3e-03_N176_L352_nus0.5_wdot1e-05_seed0_v0', 'login',
     'D1 D2'),
    ('Zo-A4', 'zakharov', 'zak2d_Edp3e-03_N176_L352_nus0.5_wdot2e-06_seed0_v0', 'login',
     'D1 D2'),
    # 3D Zakharov, E_DP = 1e-4
    ('Z3p-fixed', 'zakharov', 'zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed0_v0', '62758343',
     'E3 E4'),
    ('Z3long', 'zakharov', 'zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed1_v0', '62972162',
     'E4 F4'),
    ('Z3p', 'zakharov', 'zak3d_Edp1e-04_N256_L512_nus0.5_wdot1e-08_seed0_v0', '62758343',
     'D2 E3'),
    # 2D electrostatic PIC
    ('P1-fixed', 'espic', 'esp2d_Edp1e-04_L512_dx1_ppc256_wdot0e+00_seed0_v0', '62732494',
     'B4'),
    ('P1', 'espic', 'esp2d_Edp1e-04_L512_dx1_ppc256_wdot1e-08_seed0_v0', '62732491', 'D2 E2'),
    ('P1-age', 'espic', 'esp2d_Edp1e-04_L512_dx1_ppc256_wdot0e+00_cool100_seed0_v0',
     '62859602', 'F2 F3'),
    ('H3', 'espic', 'esp2d_Edp3e-04_L512_dx1_ppc256_wdot1e-08_seed0_v0', '62884368', 'G2 G3'),
    ('H3-cool', 'espic', 'esp2d_Edp3e-04_L512_dx1_ppc256_wdot1e-08_cool100_seed0_v0',
     '62884369', 'G2 G3'),
    # Numerical-settings reruns of Zp (check A3): time step 2 and grid spacing 3, 3 seeds each
    ('Znum-dt2-s0', 'zakharov', f'{_ZP}_wdot1e-08_seed0_dt2_v0', '63433092', 'A3'),
    ('Znum-dt2-s1', 'zakharov', f'{_ZP}_wdot1e-08_seed1_dt2_v0', '63433092', 'A3'),
    ('Znum-dt2-s2', 'zakharov', f'{_ZP}_wdot1e-08_seed2_dt2_v0', '63433092', 'A3'),
    ('Znum-dx3-s0', 'zakharov', 'zak2d_Edp1e-04_N176_L528_nus0.5_wdot1e-08_seed0_v0', '63433092',
     'A3'),
    ('Znum-dx3-s1', 'zakharov', 'zak2d_Edp1e-04_N176_L528_nus0.5_wdot1e-08_seed1_v0', '63433092',
     'A3'),
    ('Znum-dx3-s2', 'zakharov', 'zak2d_Edp1e-04_N176_L528_nus0.5_wdot1e-08_seed2_v0', '63433092',
     'A3'),
    # Pre-recombination checks at the Zh point (HeatedZakharov). Collisions (G5): damping
    # nu_ei/2 at 0.01, 0.1 and 1 of |zeta0|. Heating (G4): unheated references per grid,
    # Compton-balanced heating (relax_rate > 0) and accumulated heating (none).
    *[(f'Zcoll-{r}', 'zakharov', f'{_ZH}_nuei{nu}_wdot1e-08_seed0_v0', '63575850', 'G5')
      for r, nu in (('0.01', '2.528e-05'), ('0.1', '0.0002528'), ('1', '0.002528'))],
    ('Zheat-ref', 'zakharov', f'{_ZH768}_wdot1e-08_seed0_v0', '63575851', 'G4'),
    ('Zheat-C3', 'zakharov', f'{_ZH768}_C0.083_nur0.0002_wdot1e-08_seed0_v0', '63575851', 'G4'),
    ('Zheat-C10', 'zakharov', f'{_ZH768}_C0.025_nur0.0002_wdot1e-08_seed0_v0', '63575851',
     'G4'),
    ('Zheat-acc5', 'zakharov', f'{_ZH768}_C2.4_wdot1e-08_seed0_v0', '63575851', 'G4'),
    ('Zheat-ref-s1', 'zakharov', f'{_ZH768}_wdot1e-08_seed1_v0', '63611750', 'G4'),
    ('Zheat-C3-s1', 'zakharov', f'{_ZH768}_C0.083_nur0.0002_wdot1e-08_seed1_v0', '63611750',
     'G4'),
    ('Zheat-C10-s1', 'zakharov', f'{_ZH768}_C0.025_nur0.0002_wdot1e-08_seed1_v0', '63611750',
     'G4'),
    ('ZheatL-ref', 'zakharov', f'{_ZH1536}_wdot1e-08_seed0_v0', '63575853', 'G4'),
    ('ZheatL-C30', 'zakharov', f'{_ZH1536}_C0.0083_nur0.0002_wdot1e-08_seed0_v0', '63575853',
     'G4'),
    ('ZheatL-acc30', 'zakharov', f'{_ZH1536}_C0.29_wdot1e-08_seed0_v0', '63575853', 'G4'),
    # Analytic f (notebook 03, C7-C8): 3D linewidth at a second drive; sweeps in reverse (wdot < 0)
    ('Z3e3-fixed', 'zakharov', 'zak3d_Edp3e-04_N256_L512_nus0.5_wdot0e+00_seed0_v0', '63766309',
     'C7'),
    ('Zrev-1D', 'zakharov', f'{_Z1}_wdot-1e-08_seed0_v0', '63766310', 'C8'),
    ('Zrev-2D', 'zakharov', f'{_ZP}_wdot-1e-08_seed0_v0', '63766310', 'C8'),
    # Relativistic self-detuning (G6): Zheat-C10 with rel_shift for shift/linewidth = 2, 10, 50
    *[(f'Zrel-{R}', 'zakharov', f'{_ZH768}_C0.025_nur0.0002_rel{rs}_wdot1e-08_seed0_v0',
       '63717862', 'G6') for R, rs in (('2', '0.0003416'), ('10', '0.0017081'),
                                       ('50', '0.0085405'))],
    # ES PIC at the sweep of Hook, Huang & Shalaby (J2, J3): v_q/v_th = 0.1 (and 1), box 1280
    # lambda_De, quasi-1D (Ny = 4) against 2D; ramp as written (wdot 2e-5) or literal (4e-5)
    ('HHS1D', 'espic', f'{_HHS}_Ny4_dx1_ppc54000_wdot2e-05_seed0_v0', '63632856', 'J2'),
    ('HHS2D', 'espic', f'{_HHS}_dx1_ppc64_wdot2e-05_seed0_v0', '63632855', 'J2'),
    ('HHS1D-noise', 'espic', f'{_HHS}_Ny4_dx1_ppc36_wdot2e-05_seed0_v0', '63632693', 'J2'),
    ('HHS1D-noise-n', 'espic', f'{_HHS}_Ny4_dx1_ppc36_wdot4e-05_seed0_v0', '63695756', 'J3'),
    ('HHSv1', 'espic', 'esp2d_Edp1e+00_L1280_Ny4_dx1_ppc675_wdot2e-05_dt0.05_seed0_v0',
     '63695756', 'J3'),
    ('HHSv1-n', 'espic', 'esp2d_Edp1e+00_L1280_Ny4_dx1_ppc675_wdot4e-05_dt0.05_seed0_v0',
     '63695756', 'J3'),
    # Planned Zakharov runs of next_runs/RUN_PLAN.md (2026-12-29), listed as 'missing' until
    # their raw tables exist; add the job and the check IDs when they run. Labels of
    # run_zakharov.py in brackets where they differ.
    *[(f'ZA40-s{s}', 'zakharov', f'{_ZP}_wdot2e-10_seed{s}_v0', '', '')    # A1 [ZA40-seeds]
      for s in (1, 2)],
    *[(f'Zp-Ton-s{s}', 'zakharov', f'{_ZP}_Ton50000_wdot1e-08_seed{s}_v0', '', '')  # A2 [Zp-Ton]
      for s in (0, 1, 2)],
    ('Z3slow', 'zakharov', 'zak3d_Edp1e-04_N256_L512_nus0.5_wdot3e-09_seed0_v0', '', ''),  # B3
    ('Zw3e-6-A12', 'zakharov', 'zak2d_Edp3e-06_N1536_L3072_nus0.5_wdot2e-11_seed0_v0', '',
     ''),                                                                               # C1
    ('Zw1e-5-A12', 'zakharov', 'zak2d_Edp1e-05_N1024_L2048_nus0.5_wdot1e-10_seed0_v0', '',
     ''),                                                                               # C2
    ('Zrel-10-dt1', 'zakharov', f'{_ZH768}_C0.025_nur0.0002_rel0.0017081_wdot1e-08_seed0_dt1_v0',
     '', ''),                                                     # D convergence [Zrel-conv]
    ('Zrel-10-ttol1e-5', 'zakharov',
     f'{_ZH768}_C0.025_nur0.0002_rel0.0017081_ttol1e-05_wdot1e-08_seed0_v0', '', ''),
    ('ZheatD1-twin', 'zakharov',
     'zak2d_Edp3e-04_N3584_L7168_nus0.5_C0.0027_nur0.0002_wdot1e-08_seed0_v0', '', ''),   # D1
    ('ZheatD3-twin', 'zakharov', f'{_ZH1536}_C0.012_nur0.0002_wdot1e-08_seed0_v0', '', ''),
    ('Zh-TiTe0.5-fixed', 'zakharov', f'{_ZH}_TiTe0.5_wdot0e+00_seed0_v0', '', ''),       # L1-5
    ('Zw1e-6-fixed', 'zakharov', 'zak2d_Edp1e-06_N2048_L4096_nus0.5_wdot0e+00_seed0_v0', '',
     ''),                                                                    # L2-1 [Zw1e-6f]
    ('Zw3e-7-fixed', 'zakharov', 'zak2d_Edp3e-07_N3072_L6144_nus0.5_wdot0e+00_seed0_v0', '',
     ''),                                                                    # L2-2 [Zw3e-7f]
    # The planned ES PIC runs (E1-E4: P1-s1, P1-s2, H3-s1, P1-ppc512 in run_espic.py) are NOT
    # listed: pars_from_tag cannot read N from an ES PIC tag, so a 'missing' ES PIC row cannot
    # be built. Add them, with their job, once their tables exist.
]

FDIST_LABELS = ('P1-age', 'H3', 'H3-cool')    # final-state velocity distributions (F3, G3)
SNAP_LABELS = {'zakharov_2d': 'Z1a', 'espic_2d': 'P1-fixed'}    # snaps_{name}.npz <- run label

FDIST_DIR = DATA_DIR / 'fdist'
SNAP_DIR = DATA_DIR / 'snaps'

MANIFEST_COLUMNS = ('label', 'model', 'ndim', 'E_DP', 'wdot', 't_cross', 'T_end', 'N', 'L',
                    'dx', 'dt', 'seed', 'variant', 'n_rows', 'file', 'status', 'job',
                    'job_name', 'job_wall_h', 'job_node_h', 'checks')

# Raw table columns per model. The first two ES PIC runs (P1, P1-fixed) predate the electron
# thermostat and have no Q_cool column.
COLUMNS = {
    'zakharov': (('t', 'W0', 'Ws', 'P_in', 'P_loss', 'Q_in', 'Q_loss', 'budget_err',
                  'nu_rms'),
                 ('t', 'W0', 'Ws', 'P_in', 'P_loss', 'Q_in', 'Q_loss', 'budget_err',
                  'nu_rms', 'theta', 'Q_cool')),          # heated runs (HeatedZakharov)
    'espic': (('t', 'W0', 'U_grid', 'K_e', 'K_i', 'P_in', 'Q_in', 'Q_cool', 'budget_err',
               'nu_rms'),
              ('t', 'W0', 'U_grid', 'K_e', 'K_i', 'P_in', 'Q_in', 'budget_err', 'nu_rms'),
              ('t', 'W0', 'U_grid', 'K_e', 'K_i', 'P_in', 'Q_in', 'Q_cool', 'budget_err',
               'nu_rms', 'U_int', 'Q_grid', 'Q_num', 'budget_res')),   # E0 accounting
}
MODEL_DEFAULTS = {'nu_s': 0.5, 'k_c': 0.25, 'Gamma_c': 4.0, 'Ti/Te': 1.0}   # Zakharov
HEAT_KEYS = ('heat_capacity', 'relax_rate', 'nu_ei0',
             'rel_shift')                     # in the header of heated runs only
DT_LEGACY = 1.0               # [1/omega_p] time step of a Zakharov table whose header has
                              # no `dt=`: such headers predate the recording of dt, and
                              # those runs used dt = 1. Every table in the archive on
                              # 2026-12-18 carries dt, so this path is not taken.

# Velocity distributions
N_V_BINS = 4000               # linear bins per velocity component
N_SPEED_BINS = 400            # log bins of the speed |v|
SPEED_MIN = 1e-3              # first speed edge [sigma0 of the species]
V_PAD = 1.001                 # histogram range / largest value, so the maximum is inside
TAIL_CUTS = (3, 5, 10)        # tail thresholds [sigma_core]
MAD_TO_SIGMA = 1.4826         # median |v| -> Gaussian sigma
SPECIES = ('e', 'i')

# Snapshot frames: (stage, reference time, fraction of it). References: 'peak', the time of
# the largest W0; 'depleted', the first later time with W0 below half that peak; 'end', the
# last table time. The 'depleted' frame is the first snapshot at or after its target, the
# others the snapshot nearest to theirs (see the module docstring).
SNAP_STAGES = (('smooth pump', 'peak', 0.5), ('pump peak', 'peak', 1.0),
               ('first collapse', 'depleted', 1.0), ('developed turbulence', 'end', 0.5),
               ('developed turbulence', 'end', 1.0))
SNAP_FIELD_KEYS = (('snap_I', 'snap_nu'), ('snap_E2', 'snap_nu'))   # Zakharov, ES PIC


# ---- helpers: tables and manifest -----------------------------------
def read_raw_table(path, model):
    """Columns, header parameters and raw header of one raw diagnostic table.

    Validates the header against the columns expected for the model, and the values: finite
    everywhere, t strictly increasing. Raises ValueError naming the file otherwise.
    """
    with open(path) as f:
        header_lines = [f.readline(), f.readline()]
    if not all(line.startswith('#') for line in header_lines):
        raise ValueError(f'{path.name}: expected a 2-line \'#\' header')
    header = ''.join(header_lines).rstrip('\n')
    pars, names = parse_header(header)
    if tuple(names) not in COLUMNS[model]:
        raise ValueError(f'{path.name}: columns {names} are not those of a {model} table, '
                         f'{COLUMNS[model]}')

    data = np.loadtxt(path, dtype=np.float64, ndmin=2)
    if data.shape[1] != len(names) or data.shape[0] < 2:
        raise ValueError(f'{path.name}: shape {data.shape} does not match columns {names}')
    if not np.all(np.isfinite(data)):
        n_bad = np.count_nonzero(~np.isfinite(data))
        raise ValueError(f'{path.name}: {n_bad} non-finite values')
    if not np.all(np.diff(data[:, 0]) > 0):
        i_bad = int(np.argmax(np.diff(data[:, 0]) <= 0))
        raise ValueError(f'{path.name}: t is not strictly increasing at row {i_bad + 1} '
                         f'(t = {data[i_bad, 0]}, then {data[i_bad + 1, 0]})')

    columns = {name: np.ascontiguousarray(data[:, i]) for i, name in enumerate(names)}
    return columns, pars, header


def variant_of(model, pars):
    """Manifest 'variant' entry: the non-default model parameters of a run."""
    if model == 'espic':
        return f'ppc={pars["ppc"]:g} cool_every={pars.get("cool_every", 0):g}'
    diffs = [f'{key}={pars[key]:g}' for key, val in MODEL_DEFAULTS.items() if pars[key] != val]
    diffs += [f'{key}={pars[key]:g}' for key in HEAT_KEYS if key in pars]   # heated runs only
    return ' '.join(diffs) or '-'


def pars_from_tag(tag):
    """Parameters that a file tag encodes exactly (ndim, E_DP, N, L, seed), for runs without a
    table. The sweep rate is rounded in the tag and is not read from it."""
    match = re.match(r'(zak|esp)(\d)d_Edp([0-9.e+-]+?)_', tag)
    if match is None:
        raise ValueError(f'cannot read the model, dimension and drive from the tag {tag!r}')
    out = {'ndim': int(match.group(2)), 'E_DP': float(match.group(3))}
    for key, pattern, kind in (('N', r'_N(\d+)_', int), ('L', r'_L(\d+)_', float),
                               ('seed', r'_seed(\d+)_', int)):
        found = re.search(pattern, tag)
        if found is None:
            raise ValueError(f'cannot read {key} from the tag {tag!r}')
        out[key] = kind(found.group(1))
    return out


def job_fields(job):
    """Manifest entries of a job: name, wall time [h] and charge [node-hours], PER JOB."""
    if job in ('', 'login'):
        return {'job_name': '', 'job_wall_h': np.nan, 'job_node_h': np.nan}
    if job not in JOBS:
        raise KeyError(f'job {job!r} is not in JOBS')
    name, wall_h = JOBS[job]
    return {'job_name': name, 'job_wall_h': wall_h, 'job_node_h': NODE_FRACTION*wall_h}


def manifest_cell(value):
    """Text of one manifest cell: floats by repr (lossless), nan and None as empty."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ''
    if isinstance(value, (float, np.floating)):
        return repr(float(value))
    return str(value)


def build_table(label, model, tag, job, checks):
    """Convert one raw table to data/tables/{tag}.npz and return its manifest row."""
    row = dict.fromkeys(MANIFEST_COLUMNS)
    row.update({'label': label, 'model': model, 'n_rows': 0, 'file': f'tables/{tag}.npz',
                'job': job, 'checks': checks, **job_fields(job)})

    raw = RAW_DIR / model / f'{tag}.dat'
    if not raw.exists():
        tag_pars = pars_from_tag(tag)
        row.update({**tag_pars, 'dx': tag_pars['L']/tag_pars['N'], 'status': 'missing'})
        return row

    try:
        columns, pars, header = read_raw_table(raw, model)
    except ValueError as exc:  # keep the build going; the manifest records the failure
        print(f'  [INVALID] {label}: {exc}', flush=True)
        tag_pars = pars_from_tag(tag)
        row.update({**tag_pars, 'dx': tag_pars['L']/tag_pars['N'], 'status': 'invalid'})
        return row

    # --- Lossless table: one float64 array per column plus the raw header ---
    out = TABLE_DIR / f'{tag}.npz'
    np.savez_compressed(out, header=np.array(header), **columns)

    # --- Manifest row ---
    t = columns['t']
    if 'dt' in pars:
        dt = pars['dt']
    else:                      # legacy Zakharov header (see DT_LEGACY): the run used dt = 1
        if model != 'zakharov':
            raise ValueError(f'{raw.name}: no dt in the header of a {model} table')
        dt = DT_LEGACY
        print(f'  {label}: no dt in the header, dt = {DT_LEGACY} assumed', flush=True)
    N, L = int(pars['N']), pars['L']
    row.update({'ndim': int(pars.get('ndim', 2)), 'E_DP': pars['E_DP'], 'wdot': pars['wdot'],
                't_cross': pars['t_cross'], 'T_end': pars.get('T_end', float(t[-1])),
                'N': N, 'L': L, 'dx': L/N, 'dt': dt, 'seed': int(pars['seed']),
                'variant': variant_of(model, pars), 'n_rows': t.size, 'status': 'ok'})
    return row


def build_tables():
    """Stage 'tables': all tables and the manifest."""
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for i in range(len(RUNS)):
        row = build_table(*RUNS[i])
        rows.append(row)
        print(f'  [{i + 1:2d}/{len(RUNS)}] {row["label"]:18s} {row["status"]:8s} '
              f'{row["n_rows"]:7d} rows', flush=True)

    with open(MANIFEST, 'w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(MANIFEST_COLUMNS)
        for row in rows:
            writer.writerow([manifest_cell(row[key]) for key in MANIFEST_COLUMNS])

    counts = {status: sum(row['status'] == status for row in rows)
              for status in ('ok', 'missing', 'invalid')}
    print(f'Wrote {MANIFEST}: {counts["ok"]} ok, {counts["missing"]} missing, '
          f'{counts["invalid"]} invalid', flush=True)


def load_table(label):
    """Table columns and header parameters of a run from data/tables (stage 'tables')."""
    tags = {run[0]: run[2] for run in RUNS}
    path = TABLE_DIR / f'{tags[label]}.npz'
    if not path.exists():
        raise FileNotFoundError(f'{path} does not exist; run the \'tables\' stage first')
    with np.load(path) as data:
        pars, _ = parse_header(str(data['header']))
        columns = {key: data[key] for key in data.files if key != 'header'}
    return columns, pars


# ---- helpers: velocity distributions --------------------------------
def load_velocity(ckpt, key):
    """One velocity array of a checkpoint with its mean removed, and that mean [v_th,e]."""
    v = ckpt[key]
    if v.ndim != 1 or not np.all(np.isfinite(v)):
        raise ValueError(f'{key}: expected a finite 1D array, got shape {v.shape}')
    mean = v.mean()
    return v - mean, mean


def component_stats(v):
    """sigma, excess kurtosis <(v/sigma)^4> - 3 and the fraction with |v| > 4 sigma of one
    centred velocity component."""
    s = v.std()
    k = np.mean((v/s)**4) - 3
    tail = np.mean(np.abs(v) > 4*s)
    return s, k, tail


def species_fdist(ckpt, sp, sigma0):
    """Histograms and statistics of one species; keys '{sp}_...' of the module docstring."""
    vx, mean_x = load_velocity(ckpt, f'{sp}_vx')
    vy, mean_y = load_velocity(ckpt, f'{sp}_vy')
    if vx.size != vy.size:
        raise ValueError(f'{sp}: v_x and v_y have {vx.size} and {vy.size} particles')
    n_part = vx.size

    # --- Shape statistics per component, averaged over x and y below ---
    stats_xy = np.array([component_stats(vx), component_stats(vy)])

    # --- Core width (MAD of v_x) and the tails beyond multiples of it ---
    v2 = vx**2 + vy**2
    sig_core = MAD_TO_SIGMA*np.median(np.abs(vx))
    E_tot = v2.mean()
    speed = np.sqrt(v2)
    tail_number, tail_energy = [], []
    for cut in TAIL_CUTS:
        m = speed > cut*sig_core
        tail_number.append(m.mean())
        tail_energy.append(v2[m].sum()/v2.sum())
    v_max = np.sqrt(v2.max())
    sigma_all = np.sqrt(E_tot/2)

    # --- Histograms ---
    v_lim = V_PAD*max(np.abs(vx).max(), np.abs(vy).max())
    vx_hist, v_edges = np.histogram(vx, bins=N_V_BINS, range=(-v_lim, v_lim))
    vy_hist, _ = np.histogram(vy, bins=N_V_BINS, range=(-v_lim, v_lim))
    speed_lo = SPEED_MIN*sigma0
    log_range = (np.log10(speed_lo), np.log10(V_PAD*v_max))
    with np.errstate(divide='ignore'):
        speed_hist, log_edges = np.histogram(np.log10(speed), bins=N_SPEED_BINS,
                                             range=log_range)
    n_below = np.count_nonzero(speed < speed_lo)
    if vx_hist.sum() != n_part or vy_hist.sum() != n_part:
        raise ValueError(f'{sp}: velocity histograms hold {vx_hist.sum()}, {vy_hist.sum()} '
                         f'of {n_part} particles')
    if speed_hist.sum() + n_below != n_part:
        raise ValueError(f'{sp}: speed histogram holds {speed_hist.sum()} + {n_below} below '
                         f'of {n_part} particles')

    out = {'sigma0': sigma0, 'mean_xy': np.array([mean_x, mean_y]),
           'v_edges': v_edges, 'vx_hist': vx_hist, 'vy_hist': vy_hist,
           'speed_edges': 10**log_edges, 'speed_hist': speed_hist, 'speed_n_below': n_below,
           'sigma_xy': stats_xy[:, 0], 'sigma': stats_xy[:, 0].mean(),
           'kurtosis_xy': stats_xy[:, 1], 'kurtosis': stats_xy[:, 1].mean(),
           'frac_4sigma_xy': stats_xy[:, 2], 'frac_4sigma': stats_xy[:, 2].mean(),
           'sigma_core': sig_core, 'T_core_over_T0': (sig_core/sigma0)**2,
           'tail_number': np.array(tail_number), 'tail_energy': np.array(tail_energy),
           'sigma_all': sigma_all, 'T_over_T0': (sigma_all/sigma0)**2, 'v_max': v_max}
    return {f'{sp}_{key}': val for key, val in out.items()}, n_part


def build_fdist(label):
    """Stage 'fdist' for one ES PIC run: data/fdist/fdist_{label}.npz."""
    model, tag = {run[0]: run[1:3] for run in RUNS}[label]
    if model != 'espic':
        raise ValueError(f'{label}: velocity distributions need an ES PIC run, not {model}')
    ckpt_path = RAW_DIR / model / f'{tag}.ckpt.npz'
    if not ckpt_path.exists():
        raise FileNotFoundError(f'{ckpt_path} does not exist')
    _, pars = load_table(label)
    sigma0s = {'e': 1.0, 'i': np.sqrt(pars['mu']*pars['Ti/Te'])}      # [v_th,e]

    save_dict = {'label': np.array(label), 'tail_cuts': np.array(TAIL_CUTS),
                 'maxwell_frac_4sigma': erfc(4/sqrt(2))}
    # np.load reads an array only when its key is asked for: two 0.5 GB arrays at a time.
    with np.load(ckpt_path) as ckpt:
        save_dict['t'] = float(ckpt['t'])
        for sp in SPECIES:
            species_dict, n_part = species_fdist(ckpt, sp, sigma0s[sp])
            save_dict.update(species_dict)
            if save_dict.setdefault('n_part', n_part) != n_part:
                raise ValueError(f'{label}: species have different particle numbers')
            print(f'  {label:8s} {sp}: sigma = {species_dict[f"{sp}_sigma"]:.4f}, kurtosis = '
                  f'{species_dict[f"{sp}_kurtosis"]:+.3f}, T_core/T0 = '
                  f'{species_dict[f"{sp}_T_core_over_T0"]:.3f}, max |v| = '
                  f'{species_dict[f"{sp}_v_max"]:.2f}', flush=True)

    out = FDIST_DIR / f'fdist_{label}.npz'
    np.savez_compressed(out, **save_dict)
    return out


# ---- helpers: snapshots ---------------------------------------------
def snap_targets(t, W0):
    """Target times of the SNAP_STAGES frames from the pump history W0(t) of a fixed run."""
    i_peak = int(np.argmax(W0))
    after = np.flatnonzero(W0[i_peak:] < 0.5*W0[i_peak])
    if i_peak == 0 or after.size == 0:
        raise ValueError(f'no pump peak followed by depletion (peak at row {i_peak})')
    times = {'peak': t[i_peak], 'depleted': t[i_peak + after[0]], 'end': t[-1]}
    return np.array([times[kind]*frac for _, kind, frac in SNAP_STAGES])


def build_snaps(name, label):
    """Stage 'snaps' for one run: data/snaps/snaps_{name}.npz."""
    model, tag = {run[0]: run[1:3] for run in RUNS}[label]
    snap_path = RAW_DIR / model / f'{tag}_snaps.npz'
    if not snap_path.exists():
        raise FileNotFoundError(f'{snap_path} does not exist')
    columns, pars = load_table(label)
    if pars['wdot'] != 0:
        raise ValueError(f'{label}: the frame rule is written for a fixed-resonance run')
    t, W0 = columns['t'], columns['W0']
    targets = snap_targets(t, W0)

    with np.load(snap_path) as snaps:
        key_E2, key_nu = next(keys for keys in SNAP_FIELD_KEYS if keys[0] in snaps.files)
        snap_t = snaps['snap_t']
        frames = []
        for (stage, kind, _), target in zip(SNAP_STAGES, targets):
            if kind == 'depleted':
                later = np.flatnonzero(snap_t >= target)
                if later.size == 0:
                    raise ValueError(f'{label}: no snapshot after t = {target:g}')
                frames.append(int(later[0]))
            else:
                frames.append(int(np.argmin(np.abs(snap_t - target))))
        if np.any(np.diff(frames) <= 0):
            raise ValueError(f'{label}: frames {frames} for targets {targets} are not '
                             f'distinct and ordered; the snapshots are too sparse')
        E2 = snaps[key_E2][frames].astype(np.float32)
        nu = snaps[key_nu][frames].astype(np.float32)

    i_rows = np.minimum(t.size - 1, np.searchsorted(t, snap_t[frames]))
    out = SNAP_DIR / f'snaps_{name}.npz'
    np.savez_compressed(
        out, label=np.array(label), t=snap_t[frames], t_target=targets,
        stage=np.array([stage for stage, _, _ in SNAP_STAGES]), E2=E2, nu=nu,
        W0=W0[i_rows], nu_rms=columns['nu_rms'][i_rows], L=pars['L'],
        dx_snap=pars['L']/E2.shape[-1])
    print(f'  {name} ({label}): frames at t = '
          + ', '.join(f'{time:.0f}' for time in snap_t[frames]), flush=True)
    return out


# ---- main -----------------------------------------------------------
unknown = set(STAGES) - {'tables', 'fdist', 'snaps'}
if unknown:
    raise ValueError(f'unknown stages {sorted(unknown)}; choose from tables, fdist, snaps')
for i, name in ((0, 'labels'), (2, 'tags')):
    values = [run[i] for run in RUNS]
    if len(set(values)) != len(values):
        raise ValueError(f'RUNS has duplicate {name}')
if not RAW_DIR.exists():
    raise FileNotFoundError(f'{RAW_DIR} (the link to the raw archive) is not reachable')

if 'tables' in STAGES:
    print(f'tables: {len(RUNS)} runs from {RAW_DIR.resolve()}', flush=True)
    build_tables()

if 'fdist' in STAGES:
    FDIST_DIR.mkdir(parents=True, exist_ok=True)
    print(f'fdist: {", ".join(FDIST_LABELS)}', flush=True)
    for label in FDIST_LABELS:
        out = build_fdist(label)
        print(f'Wrote {out}  ({out.stat().st_size/1e3:.0f} kB)', flush=True)

if 'snaps' in STAGES:
    SNAP_DIR.mkdir(parents=True, exist_ok=True)
    print(f'snaps: {", ".join(SNAP_LABELS.values())}', flush=True)
    for name, label in SNAP_LABELS.items():
        out = build_snaps(name, label)
        print(f'Wrote {out}  ({out.stat().st_size/1e6:.1f} MB)', flush=True)
