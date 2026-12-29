"""
Shared definitions for the swept-resonance checks (../DPDM_SWEPT_RESONANCE.md).

Every notebook computes its numbers through this module, from the products that build_data.py
writes to data/ (manifest.csv, tables/, fdist/, snaps/), from the detuning scans in
data/detune/, from the validation records in data/validation/ and from the Entity runs of
data/hhs_comparison/. Nothing runs at import; plain numpy (z_of_heating and the quasi-static
model import scipy and prerecomb_estimates, closure_damping and closure_deposit import scipy,
load_entity imports tomllib, when called).

Units: t [1/omega_p], energies [W_* = n0 T_e/2], powers [omega_p W_*], linewidth zeta and
detuning Delta = wdot (t - t_cross) [omega_p], sweep rate wdot [omega_p^2], drive
E_DP = v_q/v_th.

Definitions:
  Q_lin  = pi E_DP^2/(2 wdot)        linear Landau-Zener deposit
  f      = Q_in(end)/Q_lin           deposited fraction of a sweep
  |zeta| = E_DP/(2 sqrt<W0>)         nonlinear linewidth of a fixed-resonance run, <W0> over a
                                     stated time window (default: late half of the run)
  A      = |zeta|/sqrt(wdot)         adiabaticity of a sweep
  Q_Li   = P_ss sqrt(1.5/wdot)       Li et al.'s deposit, P_ss the fixed-resonance power
  a                                  fading exponent, <P_in> ~ t^-a on log-spaced time bins

FIXED_OF lists, for every sweep, the fixed-resonance run and the time window that define its
|zeta| (and P_ss). A run is a dict from load_run; every function that takes a run also accepts
its manifest label.
"""

from __future__ import annotations

import csv
import difflib
import json
import re
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
#  Paths, constants and conventions
# ---------------------------------------------------------------------------
DATA_DIR = Path(__file__).resolve().parent.parent / 'data'
MANIFEST = DATA_DIR / 'manifest.csv'
DETUNE_DIR = DATA_DIR / 'detune'
FDIST_DIR = DATA_DIR / 'fdist'
SNAP_DIR = DATA_DIR / 'snaps'
VALIDATION_DIR = DATA_DIR / 'validation'

me_over_mp = 1/1836.15267     # mu = m_e/m_i of every run
LATE_FRAC = 0.5               # default window: t >= LATE_FRAC t_end (the late half)
N_BLOCKS = 10                 # contiguous blocks for the error on a mean power
N_FADE_BINS = 8               # log-spaced time bins of the fading-exponent fit
HISTORY_X = (-0.5, 0.0, 0.5, 1.0, 1.5, 2.0)   # default Delta/|zeta| of a deposit history

# Regime classes of a sweep (notebook 04). The linear solution holds W0 = Q_lin/4 at the
# crossing, so a sweep whose max W0/Q_lin stays at or below PEAK_SPLIT collapsed before the
# crossing ("collapse first"); above it the pump grew past the crossing first.
PEAK_SPLIT = 0.25             # class boundary in max W0/Q_lin
E_STRONG = 1e-3               # drives E_DP >= E_STRONG are outside the Zakharov model's validity

# Li et al. (arXiv:2611.40902) Eq. (14): steady absorbed power
# P_in = coefficient E_DP^exponent [omega_p W_*], per dimension.
P_LI_EQ14 = {2: (0.46, 4/3), 3: (1.22, 10/7)}

# Manifest columns by type; every other column is text.
_INT_COLUMNS = ('ndim', 'N', 'seed', 'n_rows')
_FLOAT_COLUMNS = ('E_DP', 'wdot', 't_cross', 'T_end', 'L', 'dx', 'dt', 'job_wall_h',
                  'job_node_h')
_RUN_META = ('label', 'model', 'ndim', 'E_DP', 'wdot', 't_cross', 'T_end', 'N', 'L', 'dx',
             'dt', 'seed', 'variant')

# Linewidth conventions: sweep label -> (fixed-resonance label, t_min, t_max) [1/omega_p].
# t_min = t_max = None is the late half of the fixed run. ZETA_FIT stands for the power law
# |zeta|(E_DP) fitted over ZETA_FIT_LABELS, used where no fixed run exists.
ZETA_FIT = 'fit'
ZETA_FIT_LABELS = ('Z1a', 'Zw3e-5-fixed', 'Zw1e-5-fixed', 'Zw3e-6-fixed')
_ZS_VARIANTS = ('nus0.25', 'nus1', 'kc0.125', 'kc0.5', 'Gc2', 'Gc8', 'Ti0.3')
_ZLONG_GROUP = ('Zp', 'Zp-s1', 'Zp-s2', 'ZA40', 'Znum-dt2-s0', 'Znum-dt2-s1', 'Znum-dt2-s2',
                'Znum-dx3-s0', 'Znum-dx3-s1', 'Znum-dx3-s2')
FIXED_OF = {
    # 2D and 1D at E_DP = 1e-4, box 1024
    **{f'Z2d-w{w}': ('Z1a', None, None) for w in ('1e-7', '1e-8', '3e-9', '1e-9')},
    **{f'Z2d-1D-w{w}': ('Z1a-1D', None, None) for w in ('1e-7', '1e-8', '3e-9', '1e-9')},
    # 2D at 1e-4, box 512: late half of the long fixed run on the same grid, as for every
    # other group. The note's 6.93e-4 is Z1a (box 1024) over 1.5e4-3e4; see ALT_FIXED_OF
    **{label: ('Zlong', None, None) for label in _ZLONG_GROUP},
    # 2D at 3e-5: defaults, then each model variant against its own fixed run
    **{label: ('Zw3e-5-fixed', None, None)
       for label in ('Zw3e-5-A6', 'Zw3e-5-A6-s1', 'Zw3e-5-A11')},
    **{f'Zs-{v}': (f'Zs-{v}-fixed', None, None) for v in _ZS_VARIANTS},
    # 2D, weaker drives
    'Zw1e-5-A6': ('Zw1e-5-fixed', None, None),
    'Zw3e-6-A6': ('Zw3e-6-fixed', None, None),
    'Zw1e-6-A6': (ZETA_FIT, None, None),
    # 2D at 3e-4 and the strong drives
    **{label: ('Z3d-2d-fixed', None, None) for label in ('Zh', 'Zh-s1', 'Zh-s2', 'Z3d-2d-A4')},
    'Zstrong-A6': ('Zstrong-fixed', None, None),
    'Zo-A2': ('Zo-fixed', None, None),
    'Zo-A4': ('Zo-fixed', None, None),
    # 3D at 1e-4: the long fixed run (Z3p-fixed was still spinning up)
    'Z3p': ('Z3long', None, None),
    # ES PIC: its own fixed run at 1e-4; at 3e-4 there is none, so the 2D Zakharov value
    'P1': ('P1-fixed', 1.5e4, 3e4),
    'H3': ('Z3d-2d-fixed', None, None),
    'H3-cool': ('Z3d-2d-fixed', None, None),
}
# Other conventions, sweep label -> tuple of (fixed label, t_min, t_max):
#   box-512 sweeps at 1e-4: Zlong over the early window 1.5e4-3e4 (the line is still
#     narrowing there), and the box-1024 run Z1a over the same window, the source of the
#     note's |zeta| = 6.93e-4 (ZA40: A ~ 49);
#   Z3p: its short companion run, still spinning up (|zeta| = 3.46e-4, A ~ 3.5);
#   P1: the thermostatted ES PIC fixed run to 1e6 (late half).
ALT_FIXED_OF = {
    **{label: (('Zlong', 1.5e4, 3e4), ('Z1a', 1.5e4, 3e4)) for label in _ZLONG_GROUP},
    'Z3p': (('Z3p-fixed', None, None),),
    'P1': (('P1-age', None, None),),
}

# Detuning scans (detune_scan.py): 2D and 3D at E_DP = 1e-4 on the Zp grid. The 2D file does
# not store its reference linewidth; the 3D file does.
DETUNE_FILES = {2: 'detune_zak2d_Edp1e-04_N256_L512_nus0.5_seed0.npz',
                3: 'detune_zak3d_Edp1e-04_N256_L512_nus0.5_seed1.npz'}
DETUNE_E_DP = 1e-4            # drive of both scans
ZETA_REF_2D = 6.9e-4          # 2D reference |zeta| of the scan grid [omega_p]


# ---------------------------------------------------------------------------
#  Manifest and tables
# ---------------------------------------------------------------------------
def parse_header(header: str) -> tuple[dict, list]:
    """Run parameters and column names from the two-line header of a diagnostic table.

    Parameters
    ----------
    header : str
        Line 1: `key=value` run parameters. Line 2: column names, each optionally followed by
        its unit in square brackets. Leading '#' are ignored.

    Returns
    -------
    pars : dict
        Header parameters as floats, keyed as written (e.g. 'E_DP', 'wdot', 'Ti/Te').
    columns : list of str
        Column names without units.
    """
    lines = [line.lstrip('#').strip() for line in header.strip().splitlines()]
    if len(lines) != 2:
        raise ValueError(f'expected a 2-line header, got {len(lines)} line(s): {header!r}')

    pars = {}
    for item in lines[0].split():
        key, sep, val = item.partition('=')
        if not sep:
            raise ValueError(f'header item {item!r} is not key=value')
        pars[key] = float(val)

    columns = re.sub(r'\[[^\]]*\]', ' ', lines[1]).split()
    if not columns:
        raise ValueError(f'no column names in header line {lines[1]!r}')
    return pars, columns


def load_manifest() -> dict:
    """Run manifest as {label: row}, in registry order.

    Each row is a dict of the columns of data/manifest.csv: integers for ndim, N, seed and
    n_rows; floats (nan when empty) for E_DP, wdot, t_cross, T_end, L, dx, dt, job_wall_h and
    job_node_h; a tuple of check IDs for 'checks'; text otherwise. job_wall_h and job_node_h
    describe the job, which several runs can share: do not sum them over rows.
    """
    if not MANIFEST.exists():
        raise FileNotFoundError(f'{MANIFEST} does not exist; run build_data.py first')

    manifest = {}
    with open(MANIFEST, newline='') as f:
        for row in csv.DictReader(f):
            for key in _INT_COLUMNS:
                row[key] = int(row[key])
            for key in _FLOAT_COLUMNS:
                row[key] = float(row[key]) if row[key] else np.nan
            row['checks'] = tuple(row['checks'].split())
            manifest[row['label']] = row
    return manifest


def _manifest_row(label):
    """Manifest row of one label; unknown labels raise with the closest matches."""
    manifest = load_manifest()
    if label not in manifest:
        close = difflib.get_close_matches(label, manifest, n=4)
        raise KeyError(f'unknown run label {label!r}; closest labels: {close}')
    return manifest[label]


def _require_ok(row):
    """Raise unless the run of a manifest row has a table."""
    if row['status'] != 'ok':
        job = f'job {row["job"]} ({row["job_name"]})' if row['job'] else 'not submitted'
        raise FileNotFoundError(
            f'run {row["label"]!r} has manifest status {row["status"]!r} ({job}): no table in '
            f'data/tables. Rerun build_data.py once its raw table is in data/raw.')


def is_available(label: str) -> bool:
    """True if the run has a table (manifest status 'ok')."""
    return _manifest_row(label)['status'] == 'ok'


def labels_of_check(check: str, only_available: bool = False) -> list:
    """Labels of the runs whose manifest lists the check ID (e.g. 'C1'), in registry order."""
    return [label for label, row in load_manifest().items()
            if check in row['checks'] and (row['status'] == 'ok' or not only_available)]


def load_run(label: str) -> dict:
    """Diagnostic table and parameters of one run.

    Parameters
    ----------
    label : str
        Run label of the manifest (e.g. 'Zp').

    Returns
    -------
    run : dict
        The table columns as float arrays ('t', 'W0', 'P_in', 'Q_in', 'budget_err', 'nu_rms'
        for both models; 'Ws', 'P_loss', 'Q_loss' for Zakharov; 'U_grid', 'K_e', 'K_i' and,
        in the later runs, 'Q_cool' for ES PIC), the manifest parameters ('label', 'model',
        'ndim', 'E_DP', 'wdot', 't_cross', 'T_end', 'N', 'L', 'dx', 'dt', 'seed', 'variant'),
        'mu' = m_e/m_i, 'pars' (all header parameters) and 'header' (the raw header).

    Raises
    ------
    KeyError
        If the label is not in the manifest.
    FileNotFoundError
        If the run has no table; the message names the label and its manifest status.
    """
    row = _manifest_row(label)
    _require_ok(row)
    path = DATA_DIR / row['file']
    if not path.exists():
        raise FileNotFoundError(f'run {label!r}: manifest status is \'ok\' but {path} does '
                                f'not exist; rerun build_data.py')

    with np.load(path) as data:
        header = str(data['header'])
        run = {key: data[key] for key in data.files if key != 'header'}
    pars, columns = parse_header(header)
    if set(columns) != set(run):
        raise ValueError(f'{path.name}: columns {sorted(run)} do not match its header '
                         f'{columns}')

    run.update({key: row[key] for key in _RUN_META})
    run['mu'] = pars.get('mu', me_over_mp)
    run['pars'] = pars
    run['header'] = header
    return run


def _as_run(run):
    """A run dict from a run dict or a manifest label."""
    return load_run(run) if isinstance(run, str) else run


def load_fdist(label: str) -> dict:
    """Final velocity distributions and tail statistics of an ES PIC run (build_data.py,
    stage 'fdist'), as a dict of the arrays in data/fdist/fdist_{label}.npz."""
    path = FDIST_DIR / f'fdist_{label}.npz'
    if not path.exists():
        raise FileNotFoundError(f'{path} does not exist; run the fdist stage of '
                                f'build_data.py for {label!r}')
    with np.load(path) as data:
        return {key: data[key] for key in data.files}


def _as_arrays(obj):
    """A JSON record with every list of numbers turned into a float array (dicts and other
    lists are converted recursively; booleans count as numbers)."""
    if isinstance(obj, dict):
        return {key: _as_arrays(value) for key, value in obj.items()}
    if isinstance(obj, list) and obj and all(isinstance(v, (int, float)) for v in obj):
        return np.array(obj, dtype=float)
    if isinstance(obj, list):
        return [_as_arrays(value) for value in obj]
    return obj


def load_validation(name: str) -> dict:
    """A validation record of data/validation (written by validate_zakharov.py and
    validate_espic.py), e.g. 'zakharov_validation.json', with lists of numbers as float
    arrays."""
    path = VALIDATION_DIR / name
    if not path.exists():
        raise FileNotFoundError(f'{path} does not exist; run the validation job that writes it')
    with open(path) as file:
        return _as_arrays(json.load(file))


def available_runs(labels) -> tuple:
    """The labels that have a table, in order. Each missing run is reported in one printed
    line with its manifest status and job, so a notebook skips it until build_data.py has
    its table."""
    kept = []
    for label in labels:
        if is_available(label):
            kept.append(label)
        else:
            row = _manifest_row(label)
            print(f'{label}: no table yet (status {row["status"]!r}, job {row["job"] or "-"}); '
                  f'skipped, rerun after build_data.py')
    return tuple(kept)


def load_snaps(name: str) -> dict:
    """Selected |E|^2 and density frames (build_data.py, stage 'snaps'), as a dict of the
    arrays in data/snaps/snaps_{name}.npz; name is 'zakharov_2d' or 'espic_2d'."""
    path = SNAP_DIR / f'snaps_{name}.npz'
    if not path.exists():
        raise FileNotFoundError(f'{path} does not exist; run the snaps stage of build_data.py')
    with np.load(path) as data:
        return {key: data[key] for key in data.files}


# ---------------------------------------------------------------------------
#  Sweep basics
# ---------------------------------------------------------------------------
def Q_lin(E_DP, wdot):
    """Linear Landau-Zener deposit Q_lin = pi E_DP^2/(2 wdot) [W_*]; wdot [omega_p^2] > 0."""
    if np.any(np.asarray(wdot) <= 0):
        raise ValueError(f'Q_lin needs a sweep, wdot > 0; got wdot = {wdot}')
    return np.pi*np.asarray(E_DP)**2/(2*np.asarray(wdot))


def deposit_fraction(run) -> float:
    """Deposited fraction f = Q_in(end)/Q_lin of a sweep."""
    run = _as_run(run)
    return float(run['Q_in'][-1]/Q_lin(run['E_DP'], run['wdot']))


def detuning(run) -> np.ndarray:
    """Detuning Delta(t) = Delta0 + wdot (t - t_cross) [omega_p] at the table times."""
    run = _as_run(run)
    return run['pars'].get('Delta0', 0.0) + run['wdot']*(run['t'] - run['t_cross'])


def peak_pump(run) -> float:
    """Regime indicator max(W0)/Q_lin of a sweep: the largest fraction of the linear deposit
    the pump stores (<~ 0.25 when collapse starts before the crossing)."""
    run = _as_run(run)
    return float(run['W0'].max()/Q_lin(run['E_DP'], run['wdot']))


def first_peak(run, t_max: float | None = None) -> tuple[float, float]:
    """Time [1/omega_p] and value [W_*] of the largest pump energy W0 at t <= t_max (whole run
    if None): the pump peak that precedes the first collapse of a fixed-resonance run."""
    run = _as_run(run)
    t, W0 = run['t'], run['W0']
    sel = np.ones(t.size, dtype=bool) if t_max is None else t <= t_max
    if not sel.any():
        raise ValueError(f'run {run["label"]!r}: no rows at t <= {t_max}')
    i = np.argmax(W0[sel])
    return float(t[sel][i]), float(W0[sel][i])


def deposit_history(run, zeta: float, xs) -> np.ndarray:
    """Deposit history of a sweep: Q_in/Q_lin when the detuning is Delta = xs |zeta|.

    Parameters
    ----------
    run : dict or str
        Sweep (wdot > 0).
    zeta : float
        Linewidth |zeta| [omega_p] that scales the detuning; pass 1.0 to give xs in omega_p.
    xs : array_like
        Detunings Delta/|zeta|.

    Returns
    -------
    history : ndarray
        Q_in/Q_lin at the first table row at or after t = t_cross + xs |zeta|/wdot (no
        interpolation); detunings beyond the run take its last row.
    """
    run = _as_run(run)
    Q_lin_run = Q_lin(run['E_DP'], run['wdot'])
    ts = run['t_cross'] + np.asarray(xs, dtype=float)*zeta/run['wdot']
    i_rows = np.minimum(run['t'].size - 1, np.searchsorted(run['t'], ts))
    return run['Q_in'][i_rows]/Q_lin_run


def history_xy(label: str, zeta: float, column: str = 'Q_in',
               n_max: int = 4000) -> tuple[np.ndarray, np.ndarray]:
    """A sweep history for plotting: (Delta/|zeta|, column/Q_lin), thinned to ~n_max rows.
    zeta [omega_p]; column is a table column in W_*."""
    run = load_run(label)
    step = max(1, run['t'].size//n_max)
    return (detuning(run)[::step]/zeta,
            run[column][::step]/Q_lin(run['E_DP'], run['wdot']))


# ---------------------------------------------------------------------------
#  Fixed-resonance steady state
# ---------------------------------------------------------------------------
def _window_mask(run, t_min, t_max):
    """Rows with t_min <= t <= t_max; both None selects the late half, t >= LATE_FRAC t_end.
    A single None limit is the corresponding end of the run."""
    t = run['t']
    if t_min is None and t_max is None:
        t_min = LATE_FRAC*t[-1]
    t_lo = t[0] if t_min is None else t_min
    t_hi = t[-1] if t_max is None else t_max
    mask = (t >= t_lo) & (t <= t_hi)
    if mask.sum() < 2:
        raise ValueError(f'run {run["label"]!r}: window [{t_lo:g}, {t_hi:g}] holds '
                         f'{mask.sum()} rows; the table spans [{t[0]:g}, {t[-1]:g}] /omega_p')
    return mask


def linewidth(run, t_min: float | None = None, t_max: float | None = None) -> float:
    """Nonlinear linewidth |zeta| = E_DP/(2 sqrt<W0>) [omega_p] of a fixed-resonance run.

    Parameters
    ----------
    run : dict or str
        Fixed-resonance run (wdot = 0).
    t_min, t_max : float, optional
        Window of the mean <W0> [1/omega_p], ends included. Both None: the late half of the
        run. The window is part of the definition (see FIXED_OF).
    """
    run = _as_run(run)
    if run['wdot'] != 0:
        raise ValueError(f'run {run["label"]!r} is a sweep (wdot = {run["wdot"]:g}); the '
                         f'linewidth is defined on a fixed-resonance run')
    W0_mean = run['W0'][_window_mask(run, t_min, t_max)].mean()
    if not (np.isfinite(W0_mean) and W0_mean > 0):
        raise ValueError(f'run {run["label"]!r}: <W0> = {W0_mean} is not positive')
    return float(run['E_DP']/(2*np.sqrt(W0_mean)))


def adiabaticity(zeta, wdot):
    """Adiabaticity A = |zeta|/sqrt(wdot): line crossing time over the Landau-Zener time."""
    if np.any(np.asarray(wdot) <= 0):
        raise ValueError(f'adiabaticity needs a sweep, wdot > 0; got wdot = {wdot}')
    return np.asarray(zeta)/np.sqrt(wdot)


def late_power(run, t_min: float | None = None, t_max: float | None = None,
               n_blocks: int = N_BLOCKS) -> tuple[float, float]:
    """Mean absorbed power <P_in> [omega_p W_*] over a window, and its block error.

    The error is the standard deviation (ddof = 1) of the means of n_blocks contiguous blocks
    divided by sqrt(n_blocks). Window as in linewidth (default: late half).
    """
    run = _as_run(run)
    P_in = run['P_in'][_window_mask(run, t_min, t_max)]
    if P_in.size < 2*n_blocks:
        raise ValueError(f'run {run["label"]!r}: {P_in.size} rows are too few for '
                         f'{n_blocks} blocks')
    block_means = np.array([block.mean() for block in np.array_split(P_in, n_blocks)])
    return float(P_in.mean()), float(block_means.std(ddof=1)/np.sqrt(n_blocks))


def window_mean(run, key: str, t_min: float | None = None,
                t_max: float | None = None) -> float:
    """Mean of the table column `key` over t_min <= t <= t_max [1/omega_p]; both None: the
    late half of the run, t >= LATE_FRAC t_end (the rows of late_power)."""
    run = _as_run(run)
    return float(run[key][_window_mask(run, t_min, t_max)].mean())


def pump_ratio(run, t_min: float | None = None, t_max: float | None = None) -> float:
    """Pump energy against the ion-acoustic threshold, (W/nT)/(m_e/m_i) = <W0>/2/mu, with
    <W0> [W_* = n0 T_e/2] over the window of a fixed-resonance run (default: late half)."""
    run = _as_run(run)
    W0_mean = run['W0'][_window_mask(run, t_min, t_max)].mean()
    return float(W0_mean/2/run['mu'])


def fading_exponent(run, t1: float, t2: float, n_bins: int = N_FADE_BINS) -> tuple[float, float]:
    """Fading exponent a of the absorbed power, <P_in> ~ t^-a, between t1 and t2.

    The interval is cut into n_bins log-spaced bins, edges = logspace(log10 t1, log10 t2,
    n_bins + 1); a straight line is fitted to y = ln <P_in> against x = ln sqrt(lo hi) with
    np.polyfit(x, y, 1, cov=True). Bins are [lo, hi), the last one closed at t2.

    Returns
    -------
    a : float
        Minus the fitted slope: a > 0 is a fading absorber, a = 0 a steady one.
    sigma_a : float
        sqrt(cov[0, 0]) of the fit.
    """
    run = _as_run(run)
    t, P_in = run['t'], run['P_in']
    if not (t[0] <= t1 < t2 <= run['T_end']*(1 + 1e-9)):
        raise ValueError(f'run {run["label"]!r}: window [{t1:g}, {t2:g}] is outside the run, '
                         f'[{t[0]:g}, {run["T_end"]:g}] /omega_p')

    edges = np.logspace(np.log10(t1), np.log10(t2), n_bins + 1)
    x, y = [], []
    for i in range(n_bins):
        lo, hi = edges[i], edges[i + 1]
        sel = (t >= lo) & ((t < hi) if i < n_bins - 1 else (t <= hi*(1 + 1e-12)))
        if not sel.any():
            raise ValueError(f'run {run["label"]!r}: no rows in bin [{lo:g}, {hi:g})')
        P_mean = P_in[sel].mean()
        if P_mean <= 0:
            raise ValueError(f'run {run["label"]!r}: <P_in> = {P_mean:.3e} <= 0 in bin '
                             f'[{lo:g}, {hi:g}); no power law there')
        x.append(np.log(np.sqrt(lo*hi)))
        y.append(np.log(P_mean))

    c, cov = np.polyfit(x, y, 1, cov=True)
    return float(-c[0]), float(np.sqrt(cov[0, 0]))


# ---------------------------------------------------------------------------
#  Linewidth of a sweep and the comparison with Li et al.
# ---------------------------------------------------------------------------
def fit_power_law(x, y) -> dict:
    """Least-squares power law y = amplitude x^exponent, fitted to ln y against ln x.

    Returns a dict with 'amplitude', 'exponent' and 'exponent_err' (sqrt of the fit
    covariance; nan with only 2 points, where it is not defined).
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.shape != y.shape or x.ndim != 1 or x.size < 2:
        raise ValueError(f'need two 1D arrays of equal length >= 2; got {x.shape}, {y.shape}')
    if np.any(x <= 0) or np.any(y <= 0):
        raise ValueError('a power-law fit needs x > 0 and y > 0')

    if x.size >= 3:
        c, cov = np.polyfit(np.log(x), np.log(y), 1, cov=True)
        exponent_err = float(np.sqrt(cov[0, 0]))
    else:
        c = np.polyfit(np.log(x), np.log(y), 1)
        exponent_err = np.nan
    return {'amplitude': float(np.exp(c[1])), 'exponent': float(c[0]),
            'exponent_err': exponent_err}


def zeta_power_law(labels=ZETA_FIT_LABELS) -> dict:
    """Power law |zeta| = amplitude E_DP^exponent over fixed-resonance runs (late halves).

    Returns the fit_power_law dict plus 'labels', 'E_DP' and 'zeta' (the fitted points).
    """
    runs = [load_run(label) for label in labels]
    E_DPs = np.array([run['E_DP'] for run in runs])
    zetas = np.array([linewidth(run) for run in runs])
    fit = fit_power_law(E_DPs, zetas)
    fit.update({'labels': tuple(labels), 'E_DP': E_DPs, 'zeta': zetas})
    return fit


def sweep_linewidth(label: str, convention: tuple | None = None) -> tuple[float, float]:
    """Linewidth |zeta| [omega_p] and adiabaticity A of a sweep, by the conventions table.

    Parameters
    ----------
    label : str
        Sweep label.
    convention : tuple, optional
        (fixed label, t_min, t_max) to use instead of FIXED_OF[label], e.g. an entry of
        ALT_FIXED_OF[label]; t_min = t_max = None is the late half of the fixed run.

    Returns
    -------
    zeta, A : float
        |zeta| of the fixed run over the window (or the power-law fit at the sweep's E_DP
        where the fixed label is ZETA_FIT), and A = |zeta|/sqrt(wdot).
    """
    if convention is None:
        if label not in FIXED_OF:
            raise KeyError(f'sweep {label!r} has no entry in FIXED_OF; entries: '
                           f'{sorted(FIXED_OF)}')
        convention = FIXED_OF[label]
    row = _manifest_row(label)
    _require_ok(row)

    fixed, t_min, t_max = convention
    if fixed == ZETA_FIT:
        fit = zeta_power_law()
        zeta = fit['amplitude']*row['E_DP']**fit['exponent']
    else:
        zeta = linewidth(fixed, t_min, t_max)
    return float(zeta), float(adiabaticity(zeta, row['wdot']))


def Q_Li(P_ss, wdot):
    """Li et al.'s deposit Q_Li = P_ss t_res [W_*], with t_res = (1.5/wdot)^(1/2) the linear
    Landau-Zener time [1/omega_p] and P_ss the fixed-resonance power [omega_p W_*]."""
    if np.any(np.asarray(wdot) <= 0):
        raise ValueError(f'Q_Li needs a sweep, wdot > 0; got wdot = {wdot}')
    return np.asarray(P_ss)*np.sqrt(1.5/np.asarray(wdot))


def P_Li_eq14(E_DP, ndim: int = 2):
    """Steady absorbed power of Li et al. Eq. (14) [omega_p W_*]: 0.46 E_DP^(4/3) in 2D,
    1.22 E_DP^(10/7) in 3D."""
    if ndim not in P_LI_EQ14:
        raise ValueError(f'Eq. (14) is given for ndim = 2 or 3; got {ndim}')
    coefficient, exponent = P_LI_EQ14[ndim]
    return coefficient*np.asarray(E_DP)**exponent


def sweep_summary(label: str, xs=HISTORY_X) -> dict:
    """Every derived quantity of one sweep.

    Parameters
    ----------
    label : str
        Sweep label, a key of FIXED_OF.
    xs : array_like
        Detunings Delta/|zeta| of the deposit history.

    Returns
    -------
    summary : dict
        'label', 'model', 'ndim', 'E_DP', 'wdot', 'seed', 'variant';
        'Q_lin', 'Q_in' [W_*], 'f' = Q_in/Q_lin, 'peak_pump' = max(W0)/Q_lin,
        'budget_rel' = budget_err(end)/Q_in(end);
        'fixed', 'window': fixed run and (t_min, t_max) of FIXED_OF (None = late half);
        'zeta' [omega_p], 'A';
        'alternatives': one dict {'fixed', 'window', 'zeta', 'A'} per entry of
        ALT_FIXED_OF[label] (empty tuple if none);
        'P_ss', 'P_ss_err' [omega_p W_*]: power of the fixed run over the same window
        (nan where |zeta| comes from the power-law fit);
        'Q_Li' [W_*], 'Q_in_over_Q_Li', 'two_A_f' = 2 A f;
        'history_x', 'history': Q_in/Q_lin at Delta/|zeta| = xs.
    """
    run = load_run(label)
    zeta, A = sweep_linewidth(label)
    fixed, t_min, t_max = FIXED_OF[label]

    Q_lin_run = float(Q_lin(run['E_DP'], run['wdot']))
    Q_in = float(run['Q_in'][-1])
    f = Q_in/Q_lin_run

    if fixed == ZETA_FIT:
        P_ss, P_ss_err = np.nan, np.nan
    else:
        P_ss, P_ss_err = late_power(fixed, t_min, t_max)
    Q_Li_run = float(Q_Li(P_ss, run['wdot']))

    alternatives = []
    for convention in ALT_FIXED_OF.get(label, ()):
        zeta_alt, A_alt = sweep_linewidth(label, convention)
        alternatives.append({'fixed': convention[0], 'window': convention[1:],
                             'zeta': zeta_alt, 'A': A_alt})

    xs = np.asarray(xs, dtype=float)
    summary = {key: run[key] for key in ('label', 'model', 'ndim', 'E_DP', 'wdot', 'seed',
                                         'variant')}
    summary.update({
        'Q_lin': Q_lin_run, 'Q_in': Q_in, 'f': f, 'peak_pump': peak_pump(run),
        'budget_rel': float(run['budget_err'][-1]/Q_in),
        'fixed': fixed, 'window': (t_min, t_max), 'zeta': zeta, 'A': A,
        'alternatives': tuple(alternatives),
        'P_ss': P_ss, 'P_ss_err': P_ss_err, 'Q_Li': Q_Li_run, 'Q_in_over_Q_Li': Q_in/Q_Li_run,
        'two_A_f': 2*A*f,
        'history_x': xs, 'history': deposit_history(run, zeta, xs),
    })
    return summary


def seed_stats(labels) -> dict:
    """Seed scatter of the deposited fraction over sweeps that differ only in their seed.

    Returns 'labels', 'f' (one per label), 'mean', 'std' (sample standard deviation,
    ddof = 1), 'rel_std' = std/mean and 'n'.
    """
    labels = tuple(labels)
    if len(labels) < 2:
        raise ValueError(f'seed scatter needs at least 2 runs; got {labels}')
    fs = np.array([deposit_fraction(label) for label in labels])
    mean, std = float(fs.mean()), float(fs.std(ddof=1))
    return {'labels': labels, 'f': fs, 'mean': mean, 'std': std, 'rel_std': std/mean,
            'n': fs.size}


def load_sweeps(labels) -> dict:
    """sweep_summary of each available sweep among labels, keyed by label; missing runs are
    skipped with a printed notice (available_runs)."""
    return {label: sweep_summary(label) for label in available_runs(labels)}


# ---------------------------------------------------------------------------
#  Detuning scans: the A -> infinity limit
# ---------------------------------------------------------------------------
def detune_profile(ndim: int) -> dict:
    """Steady absorbed power against detuning from the fixed-detuning scan (detune_scan.py).

    Parameters
    ----------
    ndim : int
        2 or 3.

    Returns
    -------
    profile : dict
        'ndim', 'E_DP', 'zeta_ref' [omega_p] (the scan's reference linewidth),
        'norm' = pi E_DP^2/2 (the integral of P over Delta for a linear line),
        'P_linear_peak' = E_DP^2/(2 zeta_ref) [omega_p W_*], and three profiles, each a dict
        of arrays sorted in x = Delta/zeta_ref:
          'hot'    started from the turbulent on-resonance state,
          'cold'   started from quiet plasma,
          'sweep'  sweep-like: the cold branch for Delta < 0, the hot branch for Delta >= 0,
          'reversed'  the order a sweep from above meets: cold for Delta > 0, hot for
                   Delta <= 0 (in 3D a single point, each branch was run on one side only),
        with 'x', 'P' (late-half mean P_in [omega_p W_*]), 'P_err' (block error), 'W0' (late
        <W0> [W_*]), 'trend' (last/first block mean), 'branch' (the branch of each point)
        and 'weight' (trapezoid weights in Delta [omega_p]: sum(weight P) = trapz(P, Delta),
        so sum(weight P)[branch == 'cold']/norm is the cold share of f_inf).
    """
    if ndim not in DETUNE_FILES:
        raise ValueError(f'detuning scans exist for ndim = 2 and 3; got {ndim}')
    path = DETUNE_DIR / DETUNE_FILES[ndim]
    if not path.exists():
        raise FileNotFoundError(f'{path} does not exist')

    # The scans store a dict {(branch, Delta/zeta): stats} as an object array.
    with np.load(path, allow_pickle=True) as data:
        results = dict(data['results'].item())
        zeta_ref = float(data['zeta_ref']) if 'zeta_ref' in data.files else ZETA_REF_2D
    if ndim == 2 and zeta_ref != ZETA_REF_2D:
        raise ValueError(f'2D scan stores zeta_ref = {zeta_ref}, expected {ZETA_REF_2D}')

    def branch_arrays(keys):
        keys = sorted(keys, key=lambda key: key[1])
        out = {'x': np.array([x for _, x in keys], dtype=float),
               'branch': np.array([branch for branch, _ in keys])}
        for name in ('P', 'P_err', 'W0', 'trend'):
            out[name] = np.array([float(results[key][name]) for key in keys])
        Deltas = out['x']*zeta_ref
        out['weight'] = np.zeros_like(Deltas)
        out['weight'][:-1] += np.diff(Deltas)/2
        out['weight'][1:] += np.diff(Deltas)/2
        return out

    hot = [key for key in results if key[0] == 'hot']
    cold = [key for key in results if key[0] == 'cold']
    sweep = [key for key in cold if key[1] < 0] + [key for key in hot if key[1] >= 0]
    reversed_ = [key for key in hot if key[1] <= 0] + [key for key in cold if key[1] > 0]
    if not hot or not cold:
        raise ValueError(f'{path.name}: missing branch (hot: {len(hot)}, cold: {len(cold)})')

    return {'ndim': ndim, 'E_DP': DETUNE_E_DP, 'zeta_ref': zeta_ref,
            'norm': np.pi*DETUNE_E_DP**2/2, 'P_linear_peak': DETUNE_E_DP**2/(2*zeta_ref),
            'hot': branch_arrays(hot), 'cold': branch_arrays(cold),
            'sweep': branch_arrays(sweep), 'reversed': branch_arrays(reversed_)}


def f_infinity(ndim: int, profile: str = 'sweep') -> tuple[float, float]:
    """Adiabatic limit of the deposited fraction from a detuning scan.

    f_inf = trapz(P, Delta)/(pi E_DP^2/2) over the scanned detunings (the core integral, no
    Delta^-2 tails), which is 1 for a linear line of any width.

    Parameters
    ----------
    ndim : int
        2 or 3.
    profile : str
        'sweep' (cold branch for Delta < 0, hot for Delta >= 0; the default), 'hot', 'cold'
        or 'reversed' (cold for Delta > 0, hot for Delta <= 0: a sweep from above). In 3D
        each branch was run only on its own side of the resonance.

    Returns
    -------
    f_inf, f_err : float
        The limit and its error, the per-point block errors propagated through the
        trapezoid weights.
    """
    if profile not in ('sweep', 'hot', 'cold', 'reversed'):
        raise ValueError(f'unknown profile {profile!r}; choose \'sweep\', \'hot\', \'cold\' '
                         f'or \'reversed\'')
    scan = detune_profile(ndim)
    branch = scan[profile]
    if branch['x'].size < 2:
        raise ValueError(f'{ndim}D {profile} profile has {branch["x"].size} point(s)')

    f_inf = np.sum(branch['weight']*branch['P'])/scan['norm']
    f_err = np.sqrt(np.sum((branch['weight']*branch['P_err'])**2))/scan['norm']
    return float(f_inf), float(f_err)


# ---------------------------------------------------------------------------
#  Analytic deposit of the damping closure (notebook 03, C7-C8)
# ---------------------------------------------------------------------------
# Spatially averaged pump with the closure -(i/2)<nu E>/<E> = -gamma (shift dropped) and
# gamma = g W0^q: at x = Delta/gamma0 the damping gamma/gamma0 solves gamma (gamma^2 + x^2)^q = 1,
# and a sweep that sits on this line from x_on onwards deposits
#   f(x_on) = (1/pi) int_{x_on}^inf gamma/(gamma^2 + x^2) dx,  f(-inf) = (1 + q)/(1 + 2q).
# The fixed-resonance linewidth then scales as |zeta| ~ E_DP^p, p = 2q/(1 + 2q), so f = 1 - p/2.
IGNITION_FRAC = 0.5           # the quiet branch ignites where it first reaches this share of
                              # its peak, approaching from outside the line (linear interp.)


def closure_q(p):
    """Exponent q of gamma ~ W0^q from the linewidth exponent p of |zeta| ~ E_DP^p,
    q = p/(2 (1 - p)); 0 <= p < 1."""
    p = np.asarray(p, dtype=float)
    if np.any((p < 0) | (p >= 1)):
        raise ValueError(f'the linewidth exponent must satisfy 0 <= p < 1; got {p}')
    return p/(2*(1 - p))


def closure_damping(x, q: float, K: float = 1.0) -> float:
    """Self-consistent damping gamma > 0 solving gamma (gamma^2 + x^2)^q = K at detuning x
    (any unit; with K = 1, x and gamma are in units of the line-centre damping gamma0)."""
    from scipy.optimize import brentq

    if not (q >= 0 and K > 0 and np.isfinite(x)):
        raise ValueError(f'need q >= 0, K > 0 and finite x; got q = {q}, K = {K}, x = {x}')
    gamma_hi = K**(1/(1 + 2*q))                   # the root at x = 0 bounds it from above
    if q == 0:
        return float(K)
    return float(brentq(lambda gamma: gamma*(gamma**2 + x**2)**q - K, 0.0, gamma_hi*(1 + 1e-12),
                        xtol=1e-14*gamma_hi, rtol=1e-13))


def closure_deposit(q: float, x_on: float = -np.inf, K: float = 1.0) -> float:
    """Deposited fraction f = (1/pi) int_{x_on}^inf gamma/(gamma^2 + x^2) dx on the closure
    line, gamma from closure_damping(x, q, K); x_on in the units of x (gamma0 when K = 1).
    The full line (x_on = -inf) gives (1 + q)/(1 + 2q) for any K."""
    from scipy.integrate import quad

    def integrand(x):
        gamma = closure_damping(x, q, K)
        return gamma/(gamma**2 + x**2)

    x_c = K**(1/(1 + 2*q))                        # split at the line centre and its width
    pieces = [(-np.inf, -x_c), (-x_c, 0.0), (0.0, x_c), (x_c, np.inf)]
    total = 0.0
    for lo, hi in pieces:
        lo = max(lo, x_on)
        if hi <= lo:
            continue
        value, err = quad(integrand, lo, hi, limit=200, epsabs=1e-12, epsrel=1e-10)
        if not (np.isfinite(value) and err < 1e-7):
            raise RuntimeError(f'q = {q}, K = {K}: quadrature on [{lo}, {hi}] gave {value} '
                               f'+- {err}')
        total += value
    return float(total/np.pi)


def ignition_point(branch: dict, side: int, frac: float = IGNITION_FRAC) -> float:
    """Detuning x = Delta/zeta_ref at which a scan branch first reaches frac of its peak power,
    coming from x -> -inf (side = -1, a forward sweep) or x -> +inf (side = +1, a reversed
    sweep); linear interpolation between the scan points."""
    if side not in (-1, 1):
        raise ValueError(f'side must be -1 (from below) or +1 (from above); got {side}')
    if not 0 < frac < 1:
        raise ValueError(f'frac must lie in (0, 1); got {frac}')
    order = np.argsort(side*branch['x'])[::-1]    # from the far approach side inwards
    xs, Ps = branch['x'][order], branch['P'][order]
    threshold = frac*Ps.max()
    above = np.flatnonzero(Ps >= threshold)
    if above.size == 0 or above[0] == 0:
        raise ValueError(f'branch reaches {frac} of its peak at its outermost point; the '
                         f'ignition is not bracketed')
    j = above[0]
    return float(xs[j - 1] + (threshold - Ps[j - 1])*(xs[j] - xs[j - 1])/(Ps[j] - Ps[j - 1]))


def line_centre(branch: dict, method: str = 'vertex', x_max: float = 2.0) -> float:
    """Centre x = Delta/zeta_ref of a scan line: 'vertex' of the parabola through the highest
    point and its two neighbours, 'peak' (the highest scan point) or 'moment' (first moment
    of P over |x| <= x_max with the trapezoid weights)."""
    xs, Ps = branch['x'], branch['P']
    i = int(np.argmax(Ps))
    if method == 'peak':
        return float(xs[i])
    if method == 'vertex':
        if i == 0 or i == xs.size - 1:
            raise ValueError('the highest point is at the edge of the scan; no vertex')
        c2, c1, _ = np.polyfit(xs[i - 1:i + 2], Ps[i - 1:i + 2], 2)
        return float(-c1/(2*c2))
    if method == 'moment':
        core = np.abs(xs) <= x_max
        weights = branch['weight'][core]*Ps[core]
        return float(np.sum(weights*xs[core])/np.sum(weights))
    raise ValueError(f'unknown method {method!r}; choose \'vertex\', \'peak\' or \'moment\'')


def ignition_prediction(ndim: int = 2, q: float | None = None, frac: float = IGNITION_FRAC,
                        centre: str = 'vertex', width: str = 'zeta_ref') -> dict:
    """Deposit of a sweep that ignites on the closure line, both directions, from a detuning
    scan.

    The hot (turbulent) profile gives the line centre (line_centre) and the cold profile the
    ignition points on either approach side (ignition_point). With
    x_on = (Delta_on - centre)/width, a forward sweep deposits closure_deposit(q, x_on), and a
    reversed one, igniting at x_on' above the centre, closure_deposit(q, -x_on') (the line is
    even in x).

    Parameters
    ----------
    ndim : int
        2 (the scan with both branches on both sides).
    q : float, optional
        Closure exponent; default closure_q of the 2D linewidth exponent (zeta_power_law).
    frac, centre : as in ignition_point and line_centre.
    width : str
        'zeta_ref' (the scan's reference linewidth) or 'peak' (E_DP^2/(2 P_peak) of the hot
        profile, the line-centre damping of the closure line with the same peak).

    Returns
    -------
    dict with 'q', 'centre', 'width' (both in zeta_ref), 'on_forward', 'on_reversed' (ignition
    points in zeta_ref), 'x_on', 'x_on_rev' (in line widths, from the centre), 'f_forward',
    'f_reversed'.
    """
    scan = detune_profile(ndim)
    hot, cold = scan['hot'], scan['cold']
    if cold['x'].min() >= 0 or cold['x'].max() <= 0:
        raise ValueError(f'{ndim}D scan: the cold branch does not cover both sides')
    if q is None:
        q = float(closure_q(zeta_power_law()['exponent']))

    x_c = line_centre(hot, centre)
    if width == 'zeta_ref':
        w = 1.0
    elif width == 'peak':
        w = float(scan['E_DP']**2/(2*hot['P'].max())/scan['zeta_ref'])
    else:
        raise ValueError(f'unknown width {width!r}; choose \'zeta_ref\' or \'peak\'')
    on_forward, on_reversed = ignition_point(cold, -1, frac), ignition_point(cold, +1, frac)
    x_on, x_on_rev = (on_forward - x_c)/w, (on_reversed - x_c)/w
    return {'q': q, 'centre': x_c, 'width': w, 'on_forward': on_forward,
            'on_reversed': on_reversed, 'x_on': x_on, 'x_on_rev': x_on_rev,
            'f_forward': closure_deposit(q, x_on), 'f_reversed': closure_deposit(q, -x_on_rev)}


# ---------------------------------------------------------------------------
#  Velocity distributions (ES PIC, data/fdist)
# ---------------------------------------------------------------------------
# x = v/sigma0 or |v|/sigma0, with sigma0 the initial thermal speed of the species; T in
# units of its initial temperature T_0. The PIC runs are 2D.
def velocity_density(fdist: dict, s: str, comp: str,
                     rebin: int = 1) -> tuple[np.ndarray, np.ndarray]:
    """Probability density of one velocity component of species s ('e' or 'i').

    Returns the bin centres x = v/sigma0 and the density per unit x, so that the Maxwellian
    at the initial temperature is exp(-x^2/2)/sqrt(2 pi). comp is 'vx' or 'vy'; rebin merges
    that many histogram bins. Empty bins are nan: a log axis then shows gaps, not spikes.
    """
    counts = fdist[f'{s}_{comp}_hist']
    if counts.size % rebin:
        raise ValueError(f'{counts.size} bins cannot be merged in groups of {rebin}')
    edges = fdist[f'{s}_v_edges'][::rebin]/fdist[f'{s}_sigma0']
    counts = counts.reshape(-1, rebin).sum(axis=1).astype(float)
    density = counts/(fdist['n_part']*np.diff(edges))
    density[counts == 0] = np.nan
    return 0.5*(edges[:-1] + edges[1:]), density


def energy_per_log_speed(fdist: dict, s: str = 'e') -> tuple[np.ndarray, np.ndarray]:
    """Kinetic energy of species s per unit ln|v|, from the speed histogram.

    Returns the geometric bin centres x = |v|/sigma0 and the energy per ln|v| in units of the
    initial kinetic energy of the species, N sigma0^2 in 2D; its integral over ln|v| is T/T_0.
    """
    edges = fdist[f'{s}_speed_edges']/fdist[f'{s}_sigma0']
    speeds = np.sqrt(edges[:-1]*edges[1:])
    energy = fdist[f'{s}_speed_hist']*speeds**2/(2*fdist['n_part'])
    return speeds, energy/np.diff(np.log(edges))


def maxwellian(x, T=1.0):
    """1D Maxwellian density exp(-x^2/2T)/sqrt(2 pi T) per unit x = v/sigma0, T [T_0]."""
    return np.exp(-x**2/(2*T))/np.sqrt(2*np.pi*T)


def maxwellian_energy_per_log_speed(x, T=1.0):
    """Energy per unit ln|v| of a 2D Maxwellian at temperature T [T_0], x = |v|/sigma0, in
    units of the kinetic energy at T_0: x^4 exp(-x^2/2T)/(2T), with integral T."""
    return x**4*np.exp(-x**2/(2*T))/(2*T)


def maxwellian_tail(cut):
    """Fractions of the particles and of the energy of a 2D Maxwellian at |v| > cut sigma:
    exp(-cut^2/2) and (1 + cut^2/2) exp(-cut^2/2)."""
    return np.exp(-cut**2/2), (1 + cut**2/2)*np.exp(-cut**2/2)


# ---------------------------------------------------------------------------
#  Pre-recombination: Compton heating
# ---------------------------------------------------------------------------
def z_of_heating(dT_over_T: float = 1.0, z_lo: float | None = None,
                 z_hi: float | None = None) -> float:
    """Redshift at which the Compton estimate (prerecomb_estimates.compton_table) gives
    Delta T_e/T_gamma = dT_over_T, by brentq on log10 z between z_lo and z_hi (default: the
    range of prerecomb_estimates.Z_LIST)."""
    from scipy.optimize import brentq

    import prerecomb_estimates as pe

    z_lo = min(pe.Z_LIST) if z_lo is None else z_lo
    z_hi = max(pe.Z_LIST) if z_hi is None else z_hi

    def target(log_z):
        return np.log10(pe.compton_table(zs=[10**log_z])['dT_over_T'][0]/dT_over_T)

    if target(np.log10(z_lo))*target(np.log10(z_hi)) > 0:
        raise ValueError(f'Delta T_e/T = {dT_over_T} is not reached between z = {z_lo:g} and '
                         f'{z_hi:g}')
    return 10**brentq(target, np.log10(z_lo), np.log10(z_hi))


# ---------------------------------------------------------------------------
#  Quasi-static heating model with relativistic self-detuning (notebooks 07, 09)
# ---------------------------------------------------------------------------
# The Compton-balance model of notebook 07 (G4) on the 2D sweep-like line profile, with the
# Langmuir frequency lowered by the heating: x_eff = x + sigma (theta - 1), x = Delta/|zeta0|.
QS_GRID = (2001, 2001, 1e8)     # model grid: points in x, points in theta - 1, largest theta
QS_Y_DECADES = 8.0              # decades of theta - 1 searched below its largest possible root
ZETA_EXP_TOL = 5e-4             # largest |2D fit - prerecomb_estimates.ZETA_EXP| accepted
_QS_CACHE = {}


def _qs_profile():
    """Clipped 2D line profile (u = Delta/zeta_ref, g = 2 zeta_ref P/E^2 >= 0), the exponent
    a = ZETA_EXP/2 of |zeta| ~ theta^-a and f_inf of the 2D scan; computed once.

    The linewidth exponent is prerecomb_estimates.ZETA_EXP, the one value used by every
    calculation; it must reproduce the 2D fit zeta_power_law() within ZETA_EXP_TOL.
    """
    if '_qs' not in _QS_CACHE:
        import prerecomb_estimates as pe

        p_fit = zeta_power_law()['exponent']
        if abs(p_fit - pe.ZETA_EXP) > ZETA_EXP_TOL:
            raise ValueError(f'prerecomb_estimates.ZETA_EXP = {pe.ZETA_EXP} differs from the 2D '
                             f'fit {p_fit:.4f} (zeta_power_law) by more than {ZETA_EXP_TOL}')
        profile = detune_profile(2)
        gs = np.clip(profile['sweep']['P']*2*ZETA_REF_2D/profile['E_DP']**2, 0, None)
        _QS_CACHE['_qs'] = (profile['sweep']['x'], gs, pe.ZETA_EXP/2, f_infinity(2)[0])
    return _QS_CACHE['_qs']


def quasi_static_deposit(D: float, sigma: float = 0.0, *, window: float,
                         grid: tuple = QS_GRID) -> dict:
    """Deposited fraction of the quasi-static Compton-balance model with a relativistic shift.

    At each x = Delta/|zeta0| the heating y = theta - 1 (theta = T/T0) solves h(y) = 0,
        h(y) = K theta^a g(x_eff theta^a) - y,   x_eff = x + sigma y,
    with g the clipped 2D line profile, |zeta| ~ theta^-a, K = D/g_mean and
    g_mean = pi f_inf/window (the calibration of notebook 07, G4). Every root lies in
    [0, y_max] with y_max = K g_max (1 + y_max)^a.

    Roots: at each x they are bracketed by the sign changes of h on y = 0 and grid[1] - 1
    log-spaced values over QS_Y_DECADES decades below 1.01 y_max, and every bracket is refined
    to machine precision (scipy.optimize.elementwise.find_root: Chandrupatla's bracketing
    method, the vectorized counterpart of brentq). Branch: the temperature follows the sweep
    as x increases, as dtheta/dt ~ h implies: from the previous root it moves to the nearest
    root above if h > 0 there and below if h < 0. A step that passes an unstable root of the
    previous x is a fold (a jump between branches) and is reported in 'x_folds'.

    The deposit is f = (1/pi) int theta^a g(x_eff theta^a) dx.

    Parameters
    ----------
    D : float
        Mean heating Delta T/T0 over the deposit window without shift, >= 0.
    sigma : float
        Relativistic shift per unit (theta - 1), (5/4) T0/(m_e c^2), in units of |zeta0|, >= 0.
    window : float
        Detunings over which the deposit is spread [|zeta0|] (prerecomb_estimates.WINDOW).
    grid : tuple
        (points in x, points in theta - 1, largest theta allowed); the x range is that of the
        scan.

    Returns
    -------
    dict with 'f', 'theta_peak', 'xs' and 'thetas' (theta at xs); 'n_roots_max' (most roots
    at one x), 'n_multi' (x points with more than one root) and 'x_folds' (x at which the
    followed branch jumped across an unstable root).

    Raises
    ------
    RuntimeError
        If y_max exceeds grid[2] - 1, a bracket fails to converge or the grid misses the
        root that the branch moves to.
    """
    for name, value in (('D', D), ('sigma', sigma), ('window', window)):
        if not (np.isfinite(value) and value >= 0):
            raise ValueError(f'{name} must be finite and >= 0; got {value}')
    from scipy.optimize import brentq
    from scipy.optimize.elementwise import find_root

    us, gs, a, f_inf = _qs_profile()
    n_x, n_y, theta_max = int(grid[0]), int(grid[1]), grid[2]
    if n_x < 2 or n_y < 3 or not theta_max > 1:
        raise ValueError(f'grid = {grid}: need >= 2 points in x, >= 3 in theta and theta_max > 1')
    xs = np.linspace(us[0], us[-1], n_x)
    K = D/(np.pi*f_inf/window)

    def balance(ys, x):
        """Heating minus cooling h(y) at x (both broadcast)."""
        thetas_a = (1 + ys)**a
        return K*thetas_a*np.interp((x + sigma*ys)*thetas_a, us, gs, left=0.0, right=0.0) - ys

    if K == 0:                                     # no heating: theta = 1 everywhere
        ys_root = np.zeros_like(xs)
        n_roots_max, n_multi, x_folds = 1, 0, []
    else:
        # --- Largest possible root and the bracketing grid in y = theta - 1 ---
        Kg = K*gs.max()
        y_max = brentq(lambda y: Kg*(1 + y)**a - y, 0.0, 2*max(1.0, (2**a*Kg)**(1/(1 - a))))
        if 1 + y_max > theta_max:
            raise RuntimeError(f'D = {D}, sigma = {sigma}: roots up to theta = {1 + y_max:.3g} '
                               f'exceed grid[2] = {theta_max:.0e}; raise it')
        ys_grid = np.concatenate([[0.0], np.logspace(np.log10(y_max) - QS_Y_DECADES,
                                                     np.log10(1.01*y_max), n_y - 1)])

        # --- Brackets of every root at every x, refined together ---
        i_brs, los, his, i_exs, y_exs = [], [], [], [], []
        block = 256                                # x points per vectorised balance
        for i0 in range(0, n_x, block):
            hs = balance(ys_grid, xs[i0:i0 + block, None])
            i, j = np.nonzero(hs[:, :-1]*hs[:, 1:] < 0)
            i_brs.append(i + i0)
            los.append(ys_grid[j])
            his.append(ys_grid[j + 1])
            i, j = np.nonzero(hs == 0)             # exact roots (y = 0 where g(x) = 0)
            i_exs.append(i + i0)
            y_exs.append(ys_grid[j])
        i_br = np.concatenate(i_brs)
        refined = find_root(balance, (np.concatenate(los), np.concatenate(his)),
                            args=(xs[i_br],))
        if not np.all(refined.success):
            bad = np.flatnonzero(~refined.success)[0]
            raise RuntimeError(f'D = {D}, sigma = {sigma}: root refinement failed at x = '
                               f'{xs[i_br[bad]]:.4g} (status {refined.status[bad]})')
        i_all = np.concatenate([i_br, *i_exs])
        y_all = np.concatenate([refined.x, *y_exs])
        order = np.lexsort((y_all, i_all))
        i_all, y_all = i_all[order], y_all[order]
        starts = np.searchsorted(i_all, np.arange(n_x + 1))
        counts = np.diff(starts)

        def local_root(y_prev, x, upwards):
            """Root next to y_prev in one direction when the grid shows none (narrow dip)."""
            hs = balance(ys_grid, x)
            side = ys_grid > y_prev if upwards else ys_grid < y_prev
            flip = side & (np.sign(hs) != np.sign(balance(y_prev, x)))
            if not flip.any():
                where = 'above' if upwards else 'below'
                raise RuntimeError(f'D = {D}, sigma = {sigma}: no root {where} theta = '
                                   f'{1 + y_prev:.6g} at x = {x:.4g}; refine grid[1]')
            y_end = ys_grid[flip][0] if upwards else ys_grid[flip][-1]
            return brentq(balance, *sorted((y_prev, y_end)), args=(x,), xtol=1e-14, rtol=1e-12)

        # --- Follow the branch in x ---
        ys_root = np.empty_like(xs)
        y_prev, roots_prev, x_folds = 0.0, np.array([0.0]), []
        for i in range(n_x):
            roots = y_all[starts[i]:starts[i + 1]]
            h_prev = balance(y_prev, xs[i])
            if h_prev > 0:
                k = np.searchsorted(roots, y_prev, side='right')
                y_new = roots[k] if k < roots.size else local_root(y_prev, xs[i], True)
            elif h_prev < 0:
                k = np.searchsorted(roots, y_prev, side='left') - 1
                y_new = roots[k] if k >= 0 else local_root(y_prev, xs[i], False)
            else:
                y_new = y_prev
            lo, hi = sorted((y_prev, y_new))
            if np.any((roots_prev > lo*(1 + 1e-9)) & (roots_prev < hi*(1 - 1e-9))):
                x_folds.append(float(xs[i]))
            ys_root[i] = y_prev = y_new
            roots_prev = roots
        n_roots_max, n_multi = int(counts.max()), int(np.sum(counts > 1))

    thetas = 1 + ys_root
    thetas_a = thetas**a
    g_eff = np.interp((xs + sigma*ys_root)*thetas_a, us, gs, left=0.0, right=0.0)
    deposit = np.trapezoid(thetas_a*g_eff, xs)/np.pi
    return {'f': float(deposit), 'theta_peak': float(thetas.max()), 'xs': xs, 'thetas': thetas,
            'n_roots_max': n_roots_max, 'n_multi': n_multi, 'x_folds': np.array(x_folds)}


QS_D_TESTED = 7.3               # largest mean heating D at which the shifted model meets a run
QS_SHIFT_TESTED = 50.0          # largest shift/linewidth sigma D tested (Zrel-*: 48)
QS_F_MAX = 300.0                # largest eps/eps_lin searched by self_detuned_factor
QS_F_STEP = 1.5                 # ratio of successive trial F in the bracket search


def self_detuned_factor(D0: float, zeta0: float, theta0: float, *, window: float,
                        f_inf: float | None = None, tol: float = 1e-3,
                        F_max: float = QS_F_MAX, grid: tuple = QS_GRID,
                        D_tested: float = QS_D_TESTED,
                        shift_tested: float = QS_SHIFT_TESTED,
                        F_start: float | None = None) -> dict:
    """Self-consistent weakening eps/eps_lin of a bound with relativistic self-detuning.

    With F = eps/eps_lin and F0 = f_inf^-1/2 (the bound at f = f_inf), s = F/F0 scales the
    drive: E_DP ~ s, |zeta| = zeta0 s^(2a), the shift per unit heating sigma = sigma0 s^(-2a)
    with sigma0 = (5/4) theta0/zeta0, and the mean heating without shift
    D = D0 s^(2 - 2a). quasi_static_deposit defines D through K = D/g_mean ~ E^2/|zeta|, so
    D carries the drive energy s^2 as well as the wider line s^(-2a) (REVIEW_2 H1; the
    earlier D0 s^(-2a) held the deposit fixed and was low by s^2). The bound solves
    f_inf R(D, sigma) F^2 = 1 with R = f(D, sigma)/f(0, 0), by brentq on log10 F after a
    geometric bracket search from F_start (default F0/2).

    D0 and zeta0 fix the normalization: they must be evaluated at eps = F0 eps_lin of the
    bound being rescaled (self_detuned_bound). A bound eps_lin' = k eps_lin of another curve
    needs D0 k^(2 - 2a) and zeta0 k^(2a); F is not transferable between curves.

    The model is tested against runs up to D = D_tested and shift/linewidth sigma D =
    shift_tested (notebook 07 G6 and REVIEW_2's heat-* runs). Where the solution lies outside,
    a clipped-model estimate F_clip is also solved, with the inputs clipped to that range,
    D -> min(D, D_tested) and sigma D -> min(sigma D, shift_tested). F_clip is conditional on
    the clipped model; it is NOT a lower bound on F in general: at negligible shift heating
    can raise the deposit (D0 = 20, zeta0 = 1e-3, theta0 = 1e-12 give F_clip > F,
    suggestions.md section 3), and six tested points do not certify the response beyond them.
    Whether F_clip <= F holds must be checked along the path used (notebook 09, I3).

    Parameters
    ----------
    D0, zeta0 : float
        Mean heating Delta T/T and turbulent linewidth [omega_p] at eps = F0 eps_lin, the
        deposit Q_lin(eps_lin) of the bound being rescaled
        (prerecomb_estimates.compton_table(f=f_inf, eps_lin=...)).
    theta0 : float
        T/(m_e c^2) of the plasma at the resonance.
    window : float
        Detunings over which the deposit is spread [|zeta|] (prerecomb_estimates.WINDOW).
    f_inf : float or None
        Absolute slow-sweep deposit of the unheated bound, used for F0 = f_inf^-1/2 and the
        root f_inf R F^2 = 1. None takes the adiabatic holds value adiabatic_f_infinity()['f']
        (first review, #3). The line profile inside quasi_static_deposit keeps its own scan
        normalisation; R is a ratio and does not depend on it.
    tol : float
        Tolerance on log10 F.
    F_max : float
        Largest F searched; no solution below it gives F = nan.
    grid : tuple
        Model grid (quasi_static_deposit).
    D_tested, shift_tested : float
        Tested range of the model: mean heating and shift/linewidth.
    F_start : float or None
        First trial F of the bracket search (a neighbouring solution speeds up a scan); the
        search walks down from it if the deposit there already exceeds the budget.

    Returns
    -------
    dict with
        'F' (eps/eps_lin of the model, nan if not found below F_max or if the model has no
        balance on the grid), 'f' = F^-2;
        'D', 'sigma', 'shift_over_width' = sigma D at F (nan with F);
        'in_tested_range': D <= D_tested and sigma D <= shift_tested at F;
        'F_clip': F if in the tested range, else the clipped-model estimate;
        'n_eval': model evaluations; 'message'.
    """
    for name, value in (('D0', D0), ('zeta0', zeta0), ('theta0', theta0), ('F_max', F_max),
                        ('D_tested', D_tested), ('shift_tested', shift_tested)):
        if not (np.isfinite(value) and value > 0):
            raise ValueError(f'{name} must be finite and > 0; got {value}')
    from scipy.optimize import brentq

    if f_inf is None:
        f_inf = adiabatic_f_infinity()['f']
    if not (np.isfinite(f_inf) and 0 < f_inf <= 1):
        raise ValueError(f'f_inf must be finite and in (0, 1]; got {f_inf}')
    a = _qs_profile()[2]
    f_unheated = quasi_static_deposit(0.0, window=window, grid=grid)['f']
    sigma0 = 1.25*theta0/zeta0
    F0 = f_inf**-0.5
    if F_start is None:
        F_start = F0/2
    if not (np.isfinite(F_start) and 0 < F_start < F_max):
        raise ValueError(f'F_start must be finite and in (0, F_max = {F_max}); got {F_start}')
    n_eval = [0]

    def inputs(F, clip):
        """(D, sigma) at trial F; clipped to the tested range if clip."""
        s = F/F0
        D, sigma = D0*s**(2 - 2*a), sigma0*s**(-2*a)
        if clip:
            shift = min(sigma*D, shift_tested)
            D = min(D, D_tested)
            sigma = shift/D
        return D, sigma

    def excess(log_F, clip):
        """log10 of deposit over budget at F = 10^log_F; nan where the model has no balance."""
        n_eval[0] += 1
        D, sigma = inputs(10**log_F, clip)
        try:
            R = quasi_static_deposit(D, sigma, window=window, grid=grid)['f']/f_unheated
        except RuntimeError:
            return np.nan
        return np.log10(f_inf*R) + 2*log_F

    def solve(clip):
        """log10 F at which the deposit meets the budget, or nan and a message."""
        step, lo_min = np.log10(QS_F_STEP), np.log10(F0/2)
        lo = max(np.log10(F_start), lo_min)
        h_lo, hi = excess(lo, clip), None
        while not h_lo < 0 and lo > lo_min:         # walk down to a deposit below the budget
            hi = lo if h_lo >= 0 else hi
            lo = max(lo - step, lo_min)
            h_lo = excess(lo, clip)
        if not h_lo < 0:
            return np.nan, f'deposit at F = {10**lo:.3g} is not below the budget'
        if hi is not None:
            return brentq(excess, lo, hi, args=(clip,), xtol=tol), 'converged'
        while lo < np.log10(F_max):
            hi = min(lo + step, np.log10(F_max))
            h_hi = excess(hi, clip)
            if np.isnan(h_hi):
                return np.nan, f'no model balance at F = {10**hi:.3g} (raise grid[2])'
            if h_hi >= 0:
                return brentq(excess, lo, hi, args=(clip,), xtol=tol), 'converged'
            lo = hi
        return np.nan, f'deposit below the budget up to F_max = {F_max:g}'

    log_F, message = solve(clip=False)
    if np.isfinite(log_F):
        F = 10**log_F
        D, sigma = inputs(F, clip=False)
        in_range = bool(D <= D_tested and sigma*D <= shift_tested)
    else:
        F, D, sigma, in_range = np.nan, np.nan, np.nan, False

    if in_range:
        F_clip = F
    else:
        log_F_clip, message_clip = solve(clip=True)
        F_clip = 10**log_F_clip
        message += f'; outside the tested range, clipped model {message_clip}'
    return {'F': float(F), 'f': float(F**-2), 'D': float(D), 'sigma': float(sigma),
            'shift_over_width': float(sigma*D), 'in_tested_range': in_range,
            'F_clip': float(F_clip), 'n_eval': n_eval[0], 'message': message}


def self_detuned_bound(ms, eps_lins, *, window: float | None = None,
                       f_inf: float | None = None, grid: tuple = QS_GRID, **kwargs) -> dict:
    """A published linear bound eps_lin(m) rescaled with relativistic self-detuning, solved at
    its own normalization.

    A published curve maps the energy deposited at the resonance redshift, Q_lin(eps_lin),
    into its observable; the crossing (~1e-7 Hubble times) leaves the redshift unchanged. The
    nonlinear plasma deposits f Q_lin, and with self-detuning f depends on the drive, so the
    bound solves f(eps) eps^2 = eps_lin^2 at each curve's own eps_lin, not at a common budget.
    At each mass: z_res from m = hbar omega_p(z) (prerecomb_estimates.background), the mean
    heating D0 and the linewidth zeta0 at eps = eps_lin f_inf^-1/2 from
    prerecomb_estimates.compton_table(f=f_inf, eps_lin=eps_lin), theta0 = T_gamma/(m_e c^2),
    then self_detuned_factor. Relative to a common budget eps_lin,b this is the rescaling
    D0 -> D0 k^(2 - p), zeta0 -> zeta0 k^p with k = eps_lin/eps_lin,b and p = ZETA_EXP.

    Parameters
    ----------
    ms : array_like
        Dark-photon masses m_A' [eV], increasing.
    eps_lins : array_like
        Published linear bound on eps at ms (same shape).
    window : float or None
        Deposit window [|zeta|]; None takes prerecomb_estimates.WINDOW.
    f_inf : float or None
        Slow-sweep deposit; None takes adiabatic_f_infinity()['f'].
    grid : tuple
        Model grid (quasi_static_deposit).
    **kwargs
        Passed to self_detuned_factor (tol, F_max, D_tested, shift_tested).

    Returns
    -------
    dict of arrays, one entry per mass: 'm' [eV], 'z', 'eps_lin', 'D0', 'zeta0' [omega_p],
    'theta0', 'F', 'F_clip', 'D', 'shift_over_width', 'in_tested_range', 'n_eval',
    'eps' = F eps_lin, 'eps_clip' = F_clip eps_lin; 'message' (list of str).
    """
    import prerecomb_estimates as pe

    ms = np.atleast_1d(np.asarray(ms, dtype=float))
    eps_lins = np.atleast_1d(np.asarray(eps_lins, dtype=float))
    if ms.ndim != 1 or eps_lins.shape != ms.shape:
        raise ValueError(f'ms and eps_lins must be 1D of equal length; got {ms.shape}, '
                         f'{eps_lins.shape}')
    if not (np.all(np.isfinite(ms)) and np.all(np.isfinite(eps_lins)) and np.all(ms > 0)
            and np.all(eps_lins > 0)):
        raise ValueError('masses and eps_lins must be finite and positive')
    if np.any(np.diff(ms) <= 0):
        raise ValueError('masses must be strictly increasing')
    window = pe.WINDOW if window is None else window
    f_inf = adiabatic_f_infinity()['f'] if f_inf is None else f_inf

    m_per_zp1 = pe.background(0.0)[2]*pe.hbar             # m_A' = m_per_zp1 (1+z)^1.5 [eV]
    zs = (ms/m_per_zp1)**(2/3) - 1
    if np.any(zs <= 0):
        raise ValueError(f'masses below {m_per_zp1:.3e} eV have no resonance at z > 0')
    table = pe.compton_table(f=f_inf, window=window, zs=zs, eps_lin=eps_lins)
    theta0s = pe.background(zs)[1]/pe.me_c2

    rows, messages, F_prev = [], [], None
    for D0, zeta0, theta0 in zip(table['dT_over_T'], table['zeta_nl'], theta0s):
        F_start = None if F_prev is None or not np.isfinite(F_prev) else F_prev/QS_F_STEP
        sc = self_detuned_factor(D0, zeta0, theta0, window=window, f_inf=f_inf, grid=grid,
                                 F_start=F_start, **kwargs)
        rows.append((sc['F'], sc['F_clip'], sc['D'], sc['shift_over_width'],
                     sc['in_tested_range'], sc['n_eval']))
        messages.append(sc['message'])
        F_prev = sc['F']
    Fs, F_clips, Ds, shifts, in_range, n_evals = (np.array(col) for col in zip(*rows))
    return {'m': ms, 'z': zs, 'eps_lin': eps_lins, 'D0': table['dT_over_T'],
            'zeta0': table['zeta_nl'], 'theta0': theta0s, 'F': Fs, 'F_clip': F_clips, 'D': Ds,
            'shift_over_width': shifts, 'in_tested_range': in_range.astype(bool),
            'n_eval': n_evals.astype(int), 'eps': Fs*eps_lins, 'eps_clip': F_clips*eps_lins,
            'message': messages}


# ---------------------------------------------------------------------------
#  Entity (relativistic PIC) runs of the HHS comparison (notebooks 00, 10)
# ---------------------------------------------------------------------------
HHS_DIR = DATA_DIR / 'hhs_comparison'
ENTITY_DECK_DIRS = (HHS_DIR, DATA_DIR.parent / 'entity_scripts')


def load_entity(name: str) -> dict:
    """Entity run of data/hhs_comparison: deck parameters and energies per particle.

    Energies are per particle in m_e c^2 against t [1/omega_p] (Entity units, omega_p = 1).

    Returns
    -------
    dict with 't', 'eps_E' (E_1^2/2), 'dKE_e', 'dKE_i' (changes of T00 minus the rest mass),
    'deposit' (the sum of the three changes), 'T0' [m_e c^2], 'A0' (v_q/c), 'v' (v_q/v_th),
    'drive'; for a sweep also 'wdot' (the effective rate [omega_p^2]: twice the deck value
    with the literal phase omega(t) t, sweep_phase = 'naive'), 'ramp' ('as written' or
    'literal'), 't_cross' and 'Q_lin' = pi v^2/(2 wdot) T0/2 (per particle [m_e c^2]).
    """
    import tomllib

    decks = [d / f'{name}.toml' for d in ENTITY_DECK_DIRS if (d / f'{name}.toml').exists()]
    if not decks:
        raise FileNotFoundError(f'no deck {name}.toml in {[str(d) for d in ENTITY_DECK_DIRS]}')
    with open(decks[0], 'rb') as deck:
        setup = tomllib.load(deck)['setup']
    T0, A0 = setup['temperatures'][0], setup['A0']
    out = {'name': name, 'T0': T0, 'A0': A0, 'v': A0/np.sqrt(T0), 'drive': setup['drive']}

    npz, csv_path = HHS_DIR / f'{name}_stats.npz', HHS_DIR / f'{name}_stats.csv'
    if npz.exists():
        with np.load(npz) as data:
            for key in ('t', 'eps_E', 'dKE_e', 'dKE_i'):
                out[key] = np.array(data[key])
    elif csv_path.exists():
        data = np.genfromtxt(csv_path, delimiter=',', names=True)
        out['t'], out['eps_E'] = data['time'], data['E12']/2
        out['dKE_e'] = data['T00_1'] - data['T00_1'][0]
        out['dKE_i'] = data['T00_2'] - data['T00_2'][0]
    else:
        raise FileNotFoundError(f'no {npz.name} or {csv_path.name} in {HHS_DIR}')
    if not np.all(np.isfinite(out['dKE_e'])):
        raise ValueError(f'{name}: non-finite energies in the table')
    out['deposit'] = out['eps_E'] - out['eps_E'][0] + out['dKE_e'] + out['dKE_i']

    if setup['drive'] == 'landau_zener':
        literal = setup.get('sweep_phase', 'integrated') == 'naive'
        out['wdot'] = setup['domega_dt']*(2 if literal else 1)
        out['ramp'] = 'literal' if literal else 'as written'
        out['t_cross'] = (1 - setup['omega0'])/out['wdot']
        out['Q_lin'] = np.pi*out['v']**2/(2*out['wdot'])*T0/2
    return out


# ---------------------------------------------------------------------------
#  Verification runs of the reviews (data/verification/, notebook 03)
# ---------------------------------------------------------------------------
# Copied from review/round2/lead (REVIEW_2.md, 2026-12-26) and review/out (REVIEW.md, #3); see
# data/verification/README.md. All at E_DP = 1e-4, with the repository's solver unmodified.
VERIFICATION_DIR = DATA_DIR / 'verification'
_EXT1D_FIXED = dict(ndim=1, E_DP=1e-4, X_start=4e-3)    # window start |Delta| [omega_p]
# 1D sweeps continued to |Delta| = 1.2e-2 after the crossing: label -> (file, production label
# with the same settings or None, variant). Production end: |Delta| = 4e-3 after the crossing.
EXT1D_RUNS = {
    'ext-Z2d-1D-w1e-7': ('ext1d_wdot1e-07_dt1_N512_L1024_seed0_end0.012.npz', 'Z2d-1D-w1e-7',
                         'stored settings'),
    'ext-Z2d-1D-w1e-8': ('check_1d_window_seed0.npz', 'Z2d-1D-w1e-8',
                         'stored settings (seed 0)'),
    'ext-Z2d-1D-w1e-8-s1': ('ext1d_wdot1e-08_dt1_N512_L1024_seed1_end0.012.npz', None, 'seed 1'),
    'ext-Z2d-1D-w1e-8-s2': ('ext1d_wdot1e-08_dt1_N512_L1024_seed2_end0.012.npz', None, 'seed 2'),
    'ext-Z2d-1D-w1e-8-L2048': ('ext1d_wdot1e-08_dt1_N1024_L2048_seed0_end0.012.npz', None,
                               'box and grid doubled'),
    'ext-Z2d-1D-w3e-9': ('ext1d_wdot3e-09_dt2_N512_L1024_seed0_end0.012.npz', 'Z2d-1D-w3e-9',
                         'stored settings (dt = 2)'),
    'ext-Z2d-1D-w3e-9-dt1': ('ext1d_wdot3e-09_dt1_N512_L1024_seed0_end0.012.npz', None, 'dt = 1'),
    'ext-Z2d-1D-w1e-9': ('ext1d_wdot1e-09_dt2_N512_L1024_seed0_end0.012.npz', 'Z2d-1D-w1e-9',
                         'stored settings (dt = 2)'),
    'ext-Zrev-1D': ('ext1d_wdot-1e-08_dt1_N512_L1024_seed0_end0.012.npz', 'Zrev-1D',
                    'stored settings'),
}
# check_1d_window.py stored no parameters; these are its settings
_CHECK_1D_PARS = dict(wdot=1e-8, dt=1.0, seed=0, N=512, L=1024.0, t_cross=4e5)
# 2D GPU runs: label -> production label it continues (spliced in front), or None (new sweep)
GPU_RUNS = {'cont-Z2d-w1e-8': 'Z2d-w1e-8', 'cont-Zrev-2D': 'Zrev-2D', 'rev-w3e-9': None,
            'rev-w1e-9': None}
_SERIES = ('t', 'W0', 'Ws', 'P_in', 'P_loss', 'Q_in', 'Q_loss', 'budget_err', 'nu_rms')

WS_IGNITED = 1e-3             # a sweep has ignited where Ws first exceeds this [W_*]
NU_QUIET = 1e-3               # a scan point stayed linear if its max nu_rms is below this
SCAN_T_RUN = 3e4              # run length of each detuning-scan point [1/omega_p]
HOLD_WS_SATURATED = 1e-3      # a hold has ignited once Ws exceeds this [W_*]
HOLD_T_SETTLE = 6e4           # burst after ignition, left out of a hold's mean [1/omega_p]
HOLD_WS_ON = 1e-7             # a hold whose final Ws exceeds this absorbs [W_*]
X_TH_BOX = -0.685             # linear ignition threshold of the L = 512 box [zeta_ref]
                              # (review/check_ignition_threshold.py)
# Relative tolerances of the parameter checks between a continuation and its production run
# (_splice_production). The manifest takes E_DP and wdot from the table header, written with
# 4 significant digits (%.3e), so they agree to half a unit of the last digit; t_cross, L and
# dt are written in full, ndim, N and seed are integers.
SPLICE_RTOL = {'ndim': 0.0, 'N': 0.0, 'seed': 0.0, 'E_DP': 5e-4, 'wdot': 5e-4,
               't_cross': 1e-12, 'L': 1e-12, 'dt': 1e-12}
SPLICE_GAP_MAX = 2.0          # largest join gap, in units of the larger row spacing near it


def load_verification(label: str) -> dict:
    """Time series of one verification sweep, in the layout of load_run.

    Parameters
    ----------
    label : str
        A key of EXT1D_RUNS (1D, continued to |Delta| = 1.2e-2) or of GPU_RUNS (2D). The
        'cont-*' runs restart from the archived checkpoint at the production end; their
        production table is put in front, so the series starts at the beginning of the sweep.

    Returns
    -------
    run : dict
        Columns 't', 'W0', 'Ws', 'P_in', 'P_loss', 'Q_in', 'Q_loss', 'budget_err', 'nu_rms'
        (units as in load_run), 'Delta' = wdot (t - t_cross) [omega_p], and 'label', 'ndim',
        'E_DP', 'wdot' [omega_p^2] (< 0 for a reversed sweep), 't_cross', 'N', 'L', 'dt',
        'seed', 'Q_lin' (with |wdot|), 'production' (manifest label with the same settings,
        or None), 'variant'; for 'cont-*' also 't_join' (first time of the continuation).
    """
    if label in EXT1D_RUNS:
        name, production, variant = EXT1D_RUNS[label]
        path = VERIFICATION_DIR / name
        if not path.exists():
            raise FileNotFoundError(f'{path} does not exist; see data/verification/README.md')
        with np.load(path) as data:
            run = {key: np.array(data[key], dtype=float) for key in _SERIES}
            pars = (dict(_CHECK_1D_PARS) if 'wdot' not in data.files else
                    {key: float(data[key]) for key in ('wdot', 'dt', 'seed', 'N', 'L',
                                                       't_cross')})
        run.update(ndim=1, E_DP=_EXT1D_FIXED['E_DP'], wdot=pars['wdot'], dt=pars['dt'],
                   seed=int(pars['seed']), N=int(pars['N']), L=pars['L'],
                   t_cross=pars['t_cross'])
        if not np.isclose(run['t_cross']*abs(run['wdot']), _EXT1D_FIXED['X_start'], rtol=1e-9,
                          atol=0.0):
            raise ValueError(f'{label}: window start {run["t_cross"]*abs(run["wdot"])} differs '
                             f'from {_EXT1D_FIXED["X_start"]} omega_p')
    elif label in GPU_RUNS:
        production, variant = GPU_RUNS[label], 'continued' if GPU_RUNS[label] else 'new sweep'
        path = VERIFICATION_DIR / f'{label}.npz'
        if not path.exists():
            raise FileNotFoundError(f'{path} does not exist; see data/verification/README.md')
        with np.load(path) as data:
            run = {key: np.array(data[key], dtype=float) for key in _SERIES}
            pars = {key[4:]: float(data[key]) for key in data.files
                    if key.startswith('par_') and key != 'par_start'}
        run.update(ndim=int(pars['ndim']), E_DP=pars['E_DP'], wdot=pars['wdot'], dt=pars['dt'],
                   seed=int(pars['seed']), N=int(pars['N']), L=pars['L'],
                   t_cross=pars['t_cross'])
        if production is not None:
            run = _splice_production(run, load_run(production), label)
    else:
        raise KeyError(f'unknown verification run {label!r}; choose one of '
                       f'{sorted(EXT1D_RUNS) + sorted(GPU_RUNS)}')

    run.update(label=label, production=production, variant=variant,
               Q_lin=float(Q_lin(run['E_DP'], abs(run['wdot']))))
    run['Delta'] = run['wdot']*(run['t'] - run['t_cross'])
    if not np.all(np.isfinite(run['Q_in'])):
        raise ValueError(f'{label}: non-finite Q_in')
    return run


def _splice_production(cont, prod, label):
    """Production table rows before the continuation, then the continuation.

    Checks that both describe the same sweep (ndim, E_DP, wdot, t_cross, N, L, and dt and seed,
    each to its tolerance in SPLICE_RTOL, no absolute tolerance), that both time series
    increase strictly, that the continuation starts after production rows and within
    SPLICE_GAP_MAX row spacings of the last one kept, and that Q_in joins (relative jump
    < 1e-3).
    """
    for key, rtol in SPLICE_RTOL.items():
        if key not in prod or key not in cont:
            continue
        if not np.isclose(float(prod[key]), float(cont[key]), rtol=rtol, atol=0.0):
            raise ValueError(f'{label}: {key} = {cont[key]} differs from the production run '
                             f'{prod["label"]!r} ({prod[key]}) beyond rtol = {rtol:g}')
    for name, t in (('continuation', cont['t']), (f'production {prod["label"]!r}', prod['t'])):
        if not np.all(np.diff(t) > 0):
            raise ValueError(f'{label}: the {name} times do not increase strictly')
    t_join = cont['t'][0]
    before = prod['t'] < t_join
    if not before.any():
        raise ValueError(f'{label}: the continuation starts at t = {t_join}, before every row '
                         f'of the production run {prod["label"]!r}')
    t_prev = prod['t'][before][-1]
    spacing = max(np.median(np.diff(prod['t'][before][-100:])),
                  np.median(np.diff(cont['t'][:100])))
    if t_join - t_prev > SPLICE_GAP_MAX*spacing:
        raise ValueError(f'{label}: gap of {t_join - t_prev:g}/omega_p at the join (t = '
                         f'{t_prev:g} -> {t_join:g}), more than {SPLICE_GAP_MAX:g} row '
                         f'spacings ({spacing:g})')
    jump = abs(cont['Q_in'][0] - prod['Q_in'][before][-1])/abs(prod['Q_in'][before][-1])
    if jump > 1e-3:
        raise ValueError(f'{label}: Q_in jumps by {jump:.1e} (relative) at the join, t = '
                         f'{t_join}')
    out = {key: np.concatenate([prod[key][before], cont[key]]) for key in _SERIES}
    out.update({key: cont[key] for key in cont if key not in _SERIES})
    out['t_join'] = float(t_join)
    return out


def ignition_detuning(run, ws_on: float = WS_IGNITED) -> float:
    """Detuning Delta [omega_p] at which a sweep's sideband energy Ws first exceeds ws_on
    [W_*]; np.nan if it never does. run: a load_run or load_verification dict, or a label of
    the manifest."""
    run = run if isinstance(run, dict) else load_run(run)
    Delta = run['Delta'] if 'Delta' in run else detuning(run)
    lit = np.flatnonzero(run['Ws'] > ws_on)
    return float(Delta[lit[0]]) if lit.size else np.nan


def scan_quiet_points(ndim: int, nu_quiet: float = NU_QUIET) -> dict:
    """Scan points whose plasma stayed linear, and the linear beat they then record.

    A quiet, undamped plasma switched on at t = 0 at detuning Delta absorbs
    P(t) = E_DP^2 sin(Delta t)/(2 Delta), whose late-half mean over [T/2, T], T = SCAN_T_RUN, is
    E_DP^2 [cos(Delta T/2) - cos(Delta T)]/(Delta^2 T) [omega_p W_*] (first review, #3).

    Returns
    -------
    dict {(branch, x): {'nu_max', 'quiet' (nu_max < nu_quiet), 'P' (stored late-half mean),
    'beat' (np.nan at x = 0)}}, x = Delta/zeta_ref.
    """
    if ndim not in DETUNE_FILES:
        raise ValueError(f'detuning scans exist for ndim = 2 and 3; got {ndim}')
    with np.load(DETUNE_DIR / DETUNE_FILES[ndim], allow_pickle=True) as data:
        results = dict(data['results'].item())
        zeta_ref = float(data['zeta_ref']) if 'zeta_ref' in data.files else ZETA_REF_2D

    out = {}
    for (branch, x), stats in results.items():
        Delta, T = x*zeta_ref, SCAN_T_RUN
        beat = (DETUNE_E_DP**2*(np.cos(Delta*T/2) - np.cos(Delta*T))/(Delta**2*T) if x != 0
                else np.nan)
        out[(branch, float(x))] = {'nu_max': float(stats['nu_max']),
                                   'quiet': float(stats['nu_max']) < nu_quiet,
                                   'P': float(stats['P']), 'beat': float(beat)}
    return out


def _hold_late_power(t, P, Ws, t_start):
    """Late-half mean and block error of P_in [omega_p W_*] after t_start; a hold that ignites
    is averaged only from HOLD_T_SETTLE after Ws first exceeds HOLD_WS_SATURATED."""
    t_late = t_start + 0.5*(t[-1] - t_start)
    lit = np.flatnonzero((t > t_start) & (Ws > HOLD_WS_SATURATED))
    if lit.size:
        t_late = max(t_late, t[lit[0]] + HOLD_T_SETTLE)
    late = t > t_late
    if late.sum() < 10*N_BLOCKS:
        raise RuntimeError(f'only {late.sum()} samples after the state settled')
    blocks = np.array([b.mean() for b in np.array_split(P[late], N_BLOCKS)])
    return float(P[late].mean()), float(blocks.std(ddof=1)/np.sqrt(N_BLOCKS))


def load_holds() -> dict:
    """Ramp-and-hold runs (2D, E_DP = 1e-4, N = 256, L = 512): the detuning is ramped slowly to
    x = Delta/zeta_ref < 0 and held, so the pump arrives adiabatically (first review, #3).

    Returns
    -------
    dict {x: {'P', 'P_err' (late mean and block error [omega_p W_*]), 'Ws_end' [W_*],
    'ignited' (Ws_end > HOLD_WS_ON), 'file'}}, sorted in x.
    """
    paths = (sorted(VERIFICATION_DIR.glob('rhold_x*_L512_seed0.npz'))
             + sorted(VERIFICATION_DIR.glob('hold_x*.npz')))
    if not paths:
        raise FileNotFoundError(f'no hold runs in {VERIFICATION_DIR}')
    holds = {}
    for path in paths:
        with np.load(path) as data:
            x, t_ramp = float(data['x_hold']), float(data['t_ramp'])
            if not np.isclose(float(data['E_DP']), DETUNE_E_DP, rtol=1e-9, atol=0.0):
                raise ValueError(f'{path.name}: E_DP = {float(data["E_DP"])}')
            t, P, Ws = data['t'], data['P_in'], data['Ws']
        P_mean, P_err = _hold_late_power(t, P, Ws, t_ramp)
        holds[x] = {'P': P_mean, 'P_err': P_err, 'Ws_end': float(Ws[-1]),
                    'ignited': float(Ws[-1]) > HOLD_WS_ON, 'file': path.name}
    return dict(sorted(holds.items()))


def load_long_hot() -> dict:
    """Hot-start runs at fixed detuning, ten times the scan length (3e5/omega_p; 2D, E_DP =
    1e-4, scan grid): {x: {'P', 'P_err'}} over the late half [omega_p W_*]."""
    out = {}
    for path in sorted(VERIFICATION_DIR.glob('long_hot_x*.npz')):
        with np.load(path) as data:
            if str(data['branch']) != 'hot':
                raise ValueError(f'{path.name}: branch {str(data["branch"])!r}')
            x, t, P, Ws = float(data['x']), data['t'], data['P_in'], data['Ws']
        P_mean, P_err = _hold_late_power(t, P, Ws, 0.0)
        out[x] = {'P': P_mean, 'P_err': P_err}
    if not out:
        raise FileNotFoundError(f'no long hot runs in {VERIFICATION_DIR}')
    return out


def adiabatic_f_infinity(x_th: float = X_TH_BOX) -> dict:
    """Slow-sweep limit rebuilt from the states a slow forward sweep meets (first review, #3).

    Profile in x = Delta/zeta_ref: quiet (P = 0) below the ignition threshold x_th; the ignited
    holds between x_th and the resonance (at x_th the power of the nearest ignited hold); above
    it the hot branch of the 2D scan, with the long runs at +0.5 and +1 and the late half of
    Zlong at 0. f_inf = trapz(P, Delta)/(pi E_DP^2/2), block errors propagated.

    Returns
    -------
    dict with 'f', 'f_err', 'x', 'P', 'P_err' (the profile), 'f_above', 'f_above_err' (the
    part from x >= 0).
    """
    scan = detune_profile(2)
    hot, zeta_ref = scan['hot'], scan['zeta_ref']
    points = {float(x): (float(P), float(err))
              for x, P, err in zip(hot['x'], hot['P'], hot['P_err']) if x >= 0}
    for x, d in load_long_hot().items():
        if x not in points:
            raise ValueError(f'long run at x = {x} has no scan point to replace')
        points[x] = (d['P'], d['P_err'])
    zlong = load_run('Zlong')
    points[0.0] = late_power(zlong)[:2]
    above = dict(points)

    ignited = {x: d for x, d in load_holds().items() if d['ignited'] and x > x_th}
    if not ignited:
        raise RuntimeError(f'no ignited hold above the threshold x = {x_th}')
    x_first = min(ignited)
    points[x_th] = (ignited[x_first]['P'], ignited[x_first]['P_err'])
    points.update({x: (d['P'], d['P_err']) for x, d in ignited.items()})

    def trapezoid(pts):
        xs = np.array(sorted(pts))
        Ps = np.array([pts[x][0] for x in xs])
        errs = np.array([pts[x][1] for x in xs])
        weights = np.zeros_like(xs)
        weights[:-1] += np.diff(xs)/2
        weights[1:] += np.diff(xs)/2
        weights *= zeta_ref
        return (xs, Ps, errs, float(np.sum(weights*Ps)/scan['norm']),
                float(np.sqrt(np.sum((weights*errs)**2))/scan['norm']))

    xs, Ps, errs, f, f_err = trapezoid(points)
    f_above, f_above_err = trapezoid(above)[3:]
    return {'f': f, 'f_err': f_err, 'x': xs, 'P': Ps, 'P_err': errs, 'f_above': f_above,
            'f_above_err': f_above_err}
