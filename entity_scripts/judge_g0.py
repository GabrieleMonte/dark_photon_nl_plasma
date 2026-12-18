"""
Gate g0 for the 2D PIC overlap test: is the s1 setup cheap enough, quiet enough and free of
numerical heating to resolve a deposit of ~0.7 Q_lin?

Workflow:
  1. Read g0's stats (energy densities in n0 m_e c^2) and its log (time per step).
  2. Energies in W_* = n0 T_e/2: electron and ion kinetic (T00 minus rest mass), field
     (E^2 + B^2)/2. Before the crossing the drive is a small off-resonance forced oscillation,
     so any secular growth of the total is numerical heating.
  3. Pass/fail:
       heating   drift rate x s1 runtime < HEAT_FRAC x Q_lin(s1)
       noise     late field energy < NOISE_MAX (Stage IV fields are ~0.06-0.2 W_*)
       drive     e_ext oscillates with amplitude A0
     and project the wall time of s0 and s1 from the measured time per step.

Output: a table on stdout; raises RuntimeError if a check fails.
"""

import re
from pathlib import Path

import numpy as np


# ---- configuration --------------------------------------------------
DATA_DIR = Path(__file__).resolve().parent.parent / 'data' / 'entity_g0'
STATS = DATA_DIR / 'g0_stats.csv'
LOG_GLOB = 'g0.o*'
LOG_DIR = DATA_DIR

Te = 1e-3                     # [m_e c^2]
W_star = 0.5*Te               # n0 T_e/2 in n0 m_e c^2
m_i = 1836.0                  # [m_e]
A0 = 9.486833e-05             # v_q^D/c in the deck
Q_lin_s1 = 5.847              # [W_*], from the s1 deck header
T_s1, T_s0 = 20578.8, 5144.7  # runtimes [1/omega_p]
dt = 0.014055                 # [1/omega_p]
TURB_FACTOR = 2.0             # per-step cost after saturation (DPDM_PIC_NOTES.md section 0g)

HEAT_FRAC = 0.05              # allowed numerical heating over s1, as a fraction of Q_lin
NOISE_MAX = 0.01              # allowed field noise [W_*]
T_SKIP = 50.0                 # ignore the loader's relaxation [1/omega_p]


# ---- helpers --------------------------------------------------------
def read_stats(path):
    """Entity stats CSV as a dict of float arrays."""
    data = np.genfromtxt(path, delimiter=',', names=True, deletechars=' ', autostrip=True)
    return {name: np.asarray(data[name], float) for name in data.dtype.names}


def step_time(log_dir):
    """Median wall time per step [s] from the 'Timestep duration' lines of the job log."""
    logs = sorted(log_dir.glob(LOG_GLOB))
    if not logs:
        raise FileNotFoundError(f'no {LOG_GLOB} in {log_dir}')
    times = []
    for line in logs[-1].read_text(errors='replace').splitlines():
        m = re.search(r'Timestep duration:\s*(?:(\d+)s\s*)?(?:(\d+)ms\s*)?(?:(\d+)µs)?', line)
        if m and any(m.groups()):
            s, ms, us = (int(g) if g else 0 for g in m.groups())
            times.append(s + 1e-3*ms + 1e-6*us)
    if not times:
        raise ValueError(f'no timing lines in {logs[-1].name}')
    return float(np.median(times))


# ---- main -----------------------------------------------------------
st = read_stats(STATS)
t = st['time']
K_e = (st['T00_1'] - 1.0)/W_star                                   # [W_*]
K_i = (st['T00_2'] - m_i)/W_star                                   # [W_*]
U_f = 0.5*sum(st[k] for k in ('E1^2', 'E2^2', 'E3^2', 'B1^2', 'B2^2', 'B3^2'))/W_star
E_tot = K_e + K_i + U_f

# --- Numerical heating: linear drift of the total after the loader relaxes ---
late = t >= T_SKIP
rate = np.polyfit(t[late], E_tot[late], 1)[0]                     # [W_* omega_p]
heat_s1 = rate*T_s1
noise = U_f[t >= 0.5*t[-1]].mean()
e_amp = np.abs(st['e_ext']).max()

# --- Cost projection ---
tau = step_time(LOG_DIR)
hours = {tag: T/dt*tau*TURB_FACTOR/3600 for tag, T in (('s0', T_s0), ('s1', T_s1))}

print(f'g0 to omega_p t = {t[-1]:.0f}', flush=True)
print(f'  electron K = {K_e[0]:.4f} -> {K_e[-1]:.4f} W_*, ion K = {K_i[0]:.4f} -> {K_i[-1]:.4f}',
      flush=True)
print(f'  heating rate {rate:.3e} W_* omega_p -> {heat_s1:.3f} W_* over s1 '
      f'({heat_s1/Q_lin_s1:.1%} of Q_lin; limit {HEAT_FRAC:.0%})', flush=True)
print(f'  late field energy {noise:.3e} W_* (limit {NOISE_MAX})', flush=True)
print(f'  max |e_ext| = {e_amp:.4e} (A0 = {A0:.4e})', flush=True)
print(f'  {tau*1e3:.1f} ms/step -> s0 ~{hours["s0"]:.1f} h, s1 ~{hours["s1"]:.1f} h '
      f'(x{TURB_FACTOR:g} after saturation)', flush=True)

failures = []
if abs(heat_s1) > HEAT_FRAC*Q_lin_s1:
    failures.append('numerical heating')
if noise > NOISE_MAX:
    failures.append('noise floor')
if not 0.5*A0 < e_amp < 2*A0:
    failures.append('drive amplitude')
if failures:
    raise RuntimeError(f'g0 FAILED: {", ".join(failures)}')
print('g0 PASSED', flush=True)
