"""
Shared definitions for the swept-resonance checks (../DPDM_SWEPT_RESONANCE.md).

Every notebook computes its numbers through this module, from the products that build_data.py
writes to data/ (manifest.csv, tables/, fdist/, snaps/), from the detuning scans in
data/detune/, from the validation records in data/validation/ and from the Entity runs of
data/hhs_comparison/. Nothing runs at import; plain numpy (z_of_heating imports scipy and
prerecomb_estimates, closure_damping and closure_deposit import scipy, load_entity
imports tomllib, when called).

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
QS_GRID = (7001, 8001, 1e8)     # model grid: points in x, points in theta, largest theta
_QS_CACHE = {}


def _qs_profile():
    """Clipped 2D line profile (u = Delta/zeta_ref, g = 2 zeta_ref P/E^2 >= 0), the exponent a
    of |zeta| ~ theta^-a and f_inf of the 2D scan; computed once."""
    if '_qs' not in _QS_CACHE:
        profile = detune_profile(2)
        gs = np.clip(profile['sweep']['P']*2*ZETA_REF_2D/profile['E_DP']**2, 0, None)
        _QS_CACHE['_qs'] = (profile['sweep']['x'], gs, zeta_power_law()['exponent']/2,
                            f_infinity(2)[0])
    return _QS_CACHE['_qs']


def quasi_static_deposit(D: float, sigma: float = 0.0, *, window: float,
                         grid: tuple = QS_GRID) -> dict:
    """Deposited fraction of the quasi-static Compton-balance model with a relativistic shift.

    At each x = Delta/|zeta0| the temperature theta = T/T0 solves
        theta - 1 = K theta^a g(x_eff theta^a),   x_eff = x + sigma (theta - 1),
    with g the clipped 2D line profile, |zeta| ~ theta^-a, K = D/g_mean and
    g_mean = pi f_inf/window (the calibration of notebook 07, G4). The root is followed
    continuously in x: at each x the root nearest the previous theta in log. The deposit is
    f = (1/pi) int theta^a g(x_eff theta^a) dx.

    Parameters
    ----------
    D : float
        Mean heating Delta T/T0 over the deposit window without shift, >= 0.
    sigma : float
        Relativistic shift per unit (theta - 1), (5/4) T0/(m_e c^2), in units of |zeta0|, >= 0.
    window : float
        Detunings over which the deposit is spread [|zeta0|] (prerecomb_estimates.WINDOW).
    grid : tuple
        (points in x, points in theta, largest theta); the x range is that of the scan.

    Returns
    -------
    dict with 'f', 'theta_peak', 'xs' and 'thetas' (theta at xs).
    """
    for name, value in (('D', D), ('sigma', sigma), ('window', window)):
        if not (np.isfinite(value) and value >= 0):
            raise ValueError(f'{name} must be finite and >= 0; got {value}')
    us, gs, a, f_inf = _qs_profile()
    n_x, n_theta, theta_max = grid
    xs = np.linspace(us[0], us[-1], int(n_x))
    thetas_trial = np.logspace(0, np.log10(theta_max), int(n_theta))
    thetas_trial_a = thetas_trial**a
    K = D/(np.pi*f_inf/window)

    thetas = np.empty_like(xs)
    theta_prev = 1.0
    block = 256                                    # x points per vectorised balance
    for i0 in range(0, xs.size, block):
        u = (xs[i0:i0 + block, None] + sigma*(thetas_trial - 1))*thetas_trial_a
        hs = K*thetas_trial_a*np.interp(u, us, gs, left=0.0, right=0.0) - (thetas_trial - 1)
        if np.any(hs[:, -1] >= 0):
            raise RuntimeError(f'D = {D}, sigma = {sigma}: no balance below theta = '
                               f'{theta_max:.0e}; raise grid[2]')
        for k, h in enumerate(hs):
            j = np.flatnonzero(np.sign(h[1:]) != np.sign(h[:-1]))
            d_theta = thetas_trial[j + 1] - thetas_trial[j]
            roots = thetas_trial[j] - h[j]*d_theta/(h[j + 1] - h[j])
            theta_prev = roots[np.argmin(np.abs(np.log(roots/theta_prev)))]
            thetas[i0 + k] = theta_prev
    thetas_a = thetas**a
    g_eff = np.interp((xs + sigma*(thetas - 1))*thetas_a, us, gs, left=0.0, right=0.0)
    deposit = np.trapezoid(thetas_a*g_eff, xs)/np.pi
    return {'f': float(deposit), 'theta_peak': float(thetas.max()), 'xs': xs, 'thetas': thetas}


def self_detuned_factor(D0: float, zeta0: float, theta0: float, *, window: float,
                        tol: float = 1e-3, damping: float = 0.5, max_iter: int = 200,
                        grid: tuple = QS_GRID) -> dict:
    """Self-consistent weakening eps/eps_lin of a bound with relativistic self-detuning.

    The budget fixes the deposit, so with F = eps/eps_lin and F0 = f_inf^-1/2 (the bound at
    f = f_inf), s = F/F0 scales the drive: |zeta| = zeta0 s^(2a), the mean heating
    D = D0 s^(-2a) (the same energy spread over a wider line) and the shift per unit heating
    sigma = sigma0 s^(-2a), sigma0 = (5/4) theta0/zeta0. Then F = (f_inf R)^-1/2 with
    R = f(D, sigma)/f(0, 0) of quasi_static_deposit, solved by damped fixed-point iteration.

    Parameters
    ----------
    D0, zeta0 : float
        Mean heating Delta T/T and turbulent linewidth [omega_p] at the budget-saturating
        eps for f = f_inf (prerecomb_estimates.compton_table(f=f_inf)).
    theta0 : float
        T/(m_e c^2) of the plasma at the resonance.
    window : float
        Detunings over which the deposit is spread [|zeta|] (prerecomb_estimates.WINDOW).
    tol, damping, max_iter : float, float, int
        Relative change of F at convergence, the damping of each step, the step limit.
    grid : tuple
        Model grid (quasi_static_deposit).

    Returns
    -------
    dict with 'F' (eps/eps_lin), 'f' = F^-2, 'D', 'sigma', 'shift_over_width' = sigma D (the
    shift at the mean heating over the linewidth, both at the bound), 'n_iter'.
    """
    for name, value in (('D0', D0), ('zeta0', zeta0), ('theta0', theta0)):
        if not (np.isfinite(value) and value > 0):
            raise ValueError(f'{name} must be finite and > 0; got {value}')
    _, _, a, f_inf = _qs_profile()
    f_unheated = quasi_static_deposit(0.0, window=window, grid=grid)['f']
    sigma0 = 1.25*theta0/zeta0
    F0 = f_inf**-0.5

    F = F0
    for n_iter in range(1, max_iter + 1):
        scale = (F/F0)**(2*a)
        D, sigma = D0/scale, sigma0/scale
        R = quasi_static_deposit(D, sigma, window=window, grid=grid)['f']/f_unheated
        F_new = (f_inf*R)**-0.5
        converged = abs(F_new/F - 1) < tol
        F = F_new if converged else F + damping*(F_new - F)
        if converged:
            break
    else:
        raise RuntimeError(f'no convergence in {max_iter} steps (D0 = {D0}, theta0 = {theta0})')
    scale = (F/F0)**(2*a)
    return {'F': float(F), 'f': float(F**-2), 'D': float(D0/scale), 'sigma': float(sigma0/scale),
            'shift_over_width': float(D0*sigma0/scale**2), 'n_iter': n_iter}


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
