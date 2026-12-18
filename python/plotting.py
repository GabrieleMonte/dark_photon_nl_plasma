"""
Shared visual vocabulary of the notebooks: one colour, marker and line style per model and
per series, the LaTeX strings of the common axes, versioned figure saving, number formatting,
and the comparison of recomputed values with the note's (the summary tables).

The notebooks load the style sheet themselves (plt.style.use('mine.mplstyle'), which sits in
notebooks/); this module sets no rcParams and draws nothing at import.

Rules:
  colour      'k' for the linear (Landau-Zener) or reference curve; one tab: colour per
              model (MODEL_COLORS); one fixed colour per drive strength for sweeps over
              E_DP (DRIVE_COLORS, discrete viridis_r, weak = light yellow-green, strong =
              dark purple); shades of one colour for seeds or repeats (color_shades);
              tab:gray for guide lines.
  line style  what kind of curve it is, not which run: the reference is dash-dotted
              (LS_REF); hot/cold branches, free/held electron temperature and
              electrons/ions are solid/dashed.
  marker      one per model (MODEL_MARKERS).

Figures go to ../figures as {name}_v{version}.png and .pdf, with name = '{notebook number}_{what}'.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.ticker import LogLocator, NullFormatter


# ---------------------------------------------------------------------------
#  Output
# ---------------------------------------------------------------------------
FIG_DIR = Path(__file__).resolve().parent.parent / 'figures'


# ---------------------------------------------------------------------------
#  Models
# ---------------------------------------------------------------------------
# Keys: 'linear' (Landau-Zener reference), 'zak{1,2,3}d' (driven Zakharov), 'espic' (2D
# electrostatic PIC), 'li' (Li et al.'s estimate Q_Li = P_ss t_res).
MODEL_COLORS = {'linear': 'k', 'zak2d': 'tab:red', 'zak1d': 'tab:blue', 'zak3d': 'tab:purple',
                'espic': 'tab:green', 'li': 'goldenrod'}
MODEL_MARKERS = {'linear': 'none', 'zak2d': 'o', 'zak1d': 's', 'zak3d': '^', 'espic': 'D',
                 'li': 'x'}
LS_REF = (0, (3, 1, 1, 1))    # reference curves, with c='k'
MODEL_LS = {'linear': LS_REF, 'zak2d': '-', 'zak1d': '-', 'zak3d': '-', 'espic': '-',
            'li': '--'}
MODEL_TEX = {'linear': r'linear, $Q_{\rm lin}$', 'zak2d': r'2D Zakharov',
             'zak1d': r'1D Zakharov', 'zak3d': r'3D Zakharov', 'espic': r'ES PIC',
             'li': r'Li et al., $Q_{\rm Li}$'}


# ---------------------------------------------------------------------------
#  Series
# ---------------------------------------------------------------------------
BRANCH_LS = {'hot': '-', 'cold': '--', 'sweep': '-.'}     # detuning-scan profiles
THERMOSTAT_LS = {'free': '-', 'held': '--'}               # ES PIC: T_e free or held
SPECIES_LS = {'e': '-', 'i': '--'}                        # electrons, ions
SPECIES_TEX = {'e': r'electrons', 'i': r'ions'}
LW_MAIN, LW_THIN = 1.0, 0.5   # main curves; secondary curves, raw series under a mean
MS = 3.0                      # marker size of data points [pt]
C_GUIDE = 'tab:gray'          # guide lines (fiducial values, f = 0.6, Delta = 0)
LS_GUIDE, LW_GUIDE = '--', 0.6

# Drive strengths E_DP = v_q/v_th of the runs, weakest first, one colour each: viridis_r,
# sampled evenly from the light end (0.88; the last 12%, pale yellow, is too faint on white)
# to the dark end (0), so that lightness falls monotonically and the hue changes from
# yellow-green through teal and blue to purple. cividis_r was dropped: its middle levels
# (1e-5 to 1e-4) were indistinguishable grey-olive.
DRIVES = (1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3)
DRIVE_CMAP = 'viridis'
DRIVE_LEVELS = np.linspace(0.88, 0.0, len(DRIVES))   # positions on the map, weakest first
DRIVE_COLORS = {E_DP: mcolors.to_hex(plt.get_cmap(DRIVE_CMAP)(level))
                for E_DP, level in zip(DRIVES, DRIVE_LEVELS)}
DRIVE_TEX = {1e-6: r'10^{-6}', 3e-6: r'3\times 10^{-6}', 1e-5: r'10^{-5}',
             3e-5: r'3\times 10^{-5}', 1e-4: r'10^{-4}', 3e-4: r'3\times 10^{-4}',
             1e-3: r'10^{-3}', 3e-3: r'3\times 10^{-3}'}


# ---------------------------------------------------------------------------
#  LaTeX labels
# ---------------------------------------------------------------------------
# Units: t [1/omega_p], energies [W_* = n0 T_e/2], powers [omega_p W_*], frequencies
# [omega_p], velocities [v_th,e].
TEX = {
    # sweeps
    'f': r'$Q_{\rm in}/Q_{\rm lin}$',
    'f_inf': r'$f_\infty$',
    'Q_in': r'$Q_{\rm in}$ [$W_*$]',
    'Q_Li_ratio': r'$Q_{\rm in}/Q_{\rm Li}$',
    'x': r'$\Delta/|\zeta|$',
    'Delta': r'$\Delta$ [$\omega_p$]',
    'A': r'$A=|\zeta|/\dot\omega^{1/2}$',
    'wdot': r'$\dot\omega$ [$\omega_p^2$]',
    'peak_pump': r'$\max W_0/Q_{\rm lin}$',
    # time series
    't': r'$\omega_p t$',
    'P_in': r'$P_{\rm in}$ [$\omega_p W_*$]',
    'P_in_mean': r'$\langle P_{\rm in}\rangle$ [$\omega_p W_*$]',
    'W0': r'$W_0$ [$W_*$]',
    'Ws': r'$W_s$ [$W_*$]',
    'K_e': r'$K_e$ [$W_*$]',
    'K_i': r'$K_i$ [$W_*$]',
    'budget': r'budget error [$W_*$]',
    # fixed resonance
    'E_DP': r'$E_{\rm DP}=v_q/v_{\rm th}$',
    'zeta': r'$|\zeta|$ [$\omega_p$]',
    'a': r'fading exponent $a$',
    'pump_ratio': r'$(W_0/n T_e)/(m_e/m_i)$',
    # fields and velocity distributions
    'E2': r'$|E|^2$ [$W_*$]',
    'nu': r'$\delta n/n_0$',
    'x_pos': r'$x/\lambda_{\rm De}$',
    'y_pos': r'$y/\lambda_{\rm De}$',
    'v': r'$v/v_{{\rm th},\,e}$',
    'speed': r'$|v|/v_{{\rm th},\,e}$',
    'f_v': r'$f(v)$',
    # pre-recombination estimates
    'z': r'$z$',
    'eps': r'$\epsilon$',
    'm_A': r"$m_{A'}$ [eV]",
    'dT_e': r'$\Delta T_e/T_\gamma$',
}


# ---------------------------------------------------------------------------
#  Helpers
# ---------------------------------------------------------------------------
def color_shades(color, n, lightest_alpha=0.25):
    """n shades of `color` blended toward white, darkest first."""
    rgb = np.array(mcolors.to_rgb(color))
    fracs = np.linspace(1.0, lightest_alpha, n)
    return [mcolors.to_hex(rgb*f + (1-f)) for f in fracs]


def model_key(run):
    """Key of MODEL_COLORS for a run (a dict from analysis.load_run or a manifest row)."""
    if run['model'] == 'espic':
        return 'espic'
    if run['model'] == 'zakharov' and run['ndim'] in (1, 2, 3):
        return f'zak{run["ndim"]}d'
    raise ValueError(f'no model key for model {run["model"]!r}, ndim {run["ndim"]!r}')


def model_style(key, points=False):
    """Plot kwargs of a model: a line (c, ls, lw), or with points=True unconnected markers
    (c, marker, ls='none', ms). Pass as ax.plot(x, y, **model_style('zak2d'))."""
    if key not in MODEL_COLORS:
        raise ValueError(f'unknown model key {key!r}; choose one of {sorted(MODEL_COLORS)}')
    if points:
        return {'c': MODEL_COLORS[key], 'marker': MODEL_MARKERS[key], 'ls': 'none', 'ms': MS}
    return {'c': MODEL_COLORS[key], 'ls': MODEL_LS[key], 'lw': LW_MAIN}


def nearest_drive(E_DP):
    """The entry of DRIVES equal to E_DP within 1%; raises for a drive without a colour."""
    for drive in DRIVES:
        if abs(E_DP/drive - 1) < 0.01:
            return drive
    raise ValueError(f'E_DP = {E_DP:g} is not one of the drive strengths {DRIVES}')


def drive_color(E_DP):
    """Fixed colour of a drive strength E_DP = v_q/v_th."""
    return DRIVE_COLORS[nearest_drive(E_DP)]


def drive_label(E_DP):
    """Legend label r'$E_{\\rm DP}=3\\times 10^{-5}$' of a drive strength."""
    return r'$E_{\rm DP}=' + DRIVE_TEX[nearest_drive(E_DP)] + '$'


def log_minor_ticks(ax, axis='both'):
    """Unlabelled minor ticks at 2..9 per decade on the log axes of ax ('x', 'y', 'both')."""
    if axis not in ('x', 'y', 'both'):
        raise ValueError(f'unknown axis {axis!r}; choose \'x\', \'y\' or \'both\'')
    for name, axis_obj in (('x', ax.xaxis), ('y', ax.yaxis)):
        if axis in (name, 'both'):
            axis_obj.set_minor_locator(LogLocator(base=10.0, subs=np.arange(0.1, 1.0, 0.1),
                                                  numticks=2000))
            axis_obj.set_minor_formatter(NullFormatter())


def savefig(name, fig=None, version=1):
    """Save a figure as FIG_DIR/{name}_v{version}.png and .pdf; return the two paths.

    name is '{notebook number}_{what}', e.g. '03_f_vs_A'. dpi and bounding box come from the
    style sheet. Bump `version` for a new variant of a figure that is already in use.
    """
    if not name or Path(name).name != name or Path(name).suffix:
        raise ValueError(f'name must be a bare file stem without extension; got {name!r}')
    fig = plt.gcf() if fig is None else fig
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    paths = [FIG_DIR / f'{name}_v{version}.{ext}' for ext in ('png', 'pdf')]
    for path in paths:
        fig.savefig(path)
    return paths


# ---------------------------------------------------------------------------
#  Number formatting
# ---------------------------------------------------------------------------
def sci(x, digits=3, strip=False):
    """x in compact scientific notation with `digits` significant figures, e.g. '6.33e-4';
    strip=True drops trailing zeros of the mantissa ('3e4' rather than '3.00e4')."""
    mantissa, exponent = f'{x:.{digits - 1}e}'.split('e')
    if strip:
        mantissa = mantissa.rstrip('0').rstrip('.')
    return f'{mantissa}e{int(exponent)}'


def tex_sci(x, digits=2, strip=True):
    """LaTeX (no $) of x as mantissa times a power of ten with `digits` significant figures,
    e.g. r'1.3\\times 10^{-7}'; a mantissa of exactly 1 gives the power alone. strip=True
    drops trailing zeros of the mantissa."""
    mantissa, exponent = f'{x:.{digits - 1}e}'.split('e')
    if strip:
        mantissa = mantissa.rstrip('0').rstrip('.')
    power = f'10^{{{int(exponent)}}}'
    return power if mantissa == '1' else rf'{mantissa}\times {power}'


def tex_cell(x, decimals=1):
    """x as an inline-maths table cell with `decimals` decimals in the mantissa and trailing
    zeros kept, e.g. '$6.4\\times 10^{-7}$'; with decimals=0 a mantissa of 1 gives '$10^{e}$'."""
    return f'${tex_sci(x, decimals + 1, strip=False)}$'


# ---------------------------------------------------------------------------
#  Comparison with the note (summary tables)
# ---------------------------------------------------------------------------
# Two forms. compare() takes the note's values as quoted text and tests rounding to the last
# quoted digit; summary_row() takes them as numbers with an explicit tolerance and builds a
# whole table row. Both give the status 'matches' or 'differs: why'.
def note_unit(text):
    """Size of the last quoted digit of a number written as text: 1e-5 for '6.3e-4'."""
    mantissa, _, exponent = text.lower().partition('e')
    decimals = len(mantissa.partition('.')[2])
    return 10.0**(int(exponent or 0) - decimals)


def compare(values, notes, why):
    """Status of recomputed values against the note's numbers (given as quoted, as text).

    'matches' if every value is within half a unit of the last quoted digit of its note
    value (i.e. it rounds to the quoted number), else 'differs: why'.
    """
    values = np.atleast_1d(values)
    if len(values) != len(notes):
        raise ValueError(f'{len(values)} values against {len(notes)} note values')
    ok = [abs(value - float(note)) <= 0.5*note_unit(note)*(1 + 1e-9)
          for value, note in zip(values, notes)]
    return 'matches' if all(ok) else f'differs: {why}'


def compare_factor(value, note, why, rel_tol=0.25):
    """Status of a factor quoted as '~note': 'matches' within rel_tol, else 'differs: why'."""
    return 'matches' if abs(value/float(note) - 1) <= rel_tol else f'differs: {why}'


def rounding_tol(notes, sigs):
    """Half a unit of the last significant figure of each of the note's values; sigs is the
    number of significant figures, one for all or one per value."""
    notes = np.asarray(notes, dtype=float)
    return 0.5*10.0**(np.floor(np.log10(np.abs(notes))) - np.asarray(sigs) + 1)


def summary_row(check, quantity, value, note, fmt, tol, why=''):
    """One row of the summary table: (check, quantity, recomputed, note, status).

    value and note are scalars or sequences of equal length; fmt is one format string, one
    per component, or a function of a number; tol is one tolerance (the rounding of the
    note) or one per component. The status is 'matches' when every component is within its
    tolerance, otherwise 'differs: why'.
    """
    values, notes = np.atleast_1d(value).astype(float), np.atleast_1d(note).astype(float)
    if values.shape != notes.shape:
        raise ValueError(f'{check} {quantity}: {values.size} values against {notes.size}')
    fmts = list(fmt) if isinstance(fmt, (tuple, list)) else [fmt]*values.size
    tols = np.broadcast_to(np.asarray(tol, dtype=float), values.shape)

    def text(f, v):
        return f(v) if callable(f) else f.format(v)

    agree = np.all(np.abs(values - notes) <= tols*(1 + 1e-9))
    status = 'matches' if agree else f'differs: {why}'
    return (check, quantity, ', '.join(text(f, v) for f, v in zip(fmts, values)),
            ', '.join(text(f, v) for f, v in zip(fmts, notes)), status)


# ---------------------------------------------------------------------------
#  Tables
# ---------------------------------------------------------------------------
def md_table(headers, rows, align=None):
    """Table rendered by Jupyter from computed values.

    Parameters
    ----------
    headers : sequence of str
        Column titles (Markdown; maths as $...$).
    rows : sequence of sequences
        One sequence of cells per row; each cell is shown with str(), so format numbers
        before passing them (f'{f:.3f}').
    align : str, optional
        One of 'l', 'r', 'c' per column; default: first column left, the others right.

    Returns
    -------
    IPython.display.Markdown
        Display it with display(...) or as the last expression of a cell.
    """
    from IPython.display import Markdown

    n = len(headers)
    align = 'l' + 'r'*(n - 1) if align is None else align
    if len(align) != n or set(align) - set('lrc'):
        raise ValueError(f'align must be {n} characters from "lrc"; got {align!r}')
    for i, row in enumerate(rows):
        if len(row) != n:
            raise ValueError(f'row {i} has {len(row)} cells, expected {n}')

    rule = {'l': ':---', 'r': '---:', 'c': ':---:'}
    lines = ['| ' + ' | '.join(str(h) for h in headers) + ' |',
             '|' + '|'.join(rule[a] for a in align) + '|']
    lines += ['| ' + ' | '.join(str(cell) for cell in row) + ' |' for row in rows]
    return Markdown('\n'.join(lines))
