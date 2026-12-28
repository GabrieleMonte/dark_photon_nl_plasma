"""
Propagate the corrected Hubble constant through the notebooks without editing them.

python/prerecomb_estimates.py has H0 = 2.13e-18 h 1/s; the correct value is 100 h km/s/Mpc =
3.2408e-18 h 1/s (finding 2). This script executes the code cells of the notebooks that use the
module, once with the module as it is and once with H0 corrected in memory, and lists every
printed line that changes. No notebook, figure or data file is written: figure saving is
replaced by a no-op and the outputs are only captured as text.

Workflow:
  1. Driver (H0_VARIANT unset): run this script once per variant in a fresh process, then
     compare the captured outputs cell by cell.
  2. Worker (H0_VARIANT = module | fixed): run the cells of each notebook in an IPython shell
     and write the text outputs to review/out/h0_rerun_{variant}.json.
  3. Driver: check that the 'module' variant reproduces the outputs stored in the notebooks,
     then print the changed lines.

Units: H0 [1/s]. Output: review/out/h0_rerun_{variant}.json and a report on stdout.
"""

import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NB_DIR = ROOT / 'notebooks'
OUT_DIR = ROOT / 'review' / 'out'


# ---- configuration --------------------------------------------------
NOTEBOOKS = ('00_overview', '07_heating_and_compton', '08_weak_drive',
             '09_consequences_for_bounds')        # the notebooks that import prerecomb_estimates
VARIANTS = ('module', 'fixed')
VARIANT = os.environ.get('H0_VARIANT', '')
_Mpc_in_km_ = 3.0856775814913673e19               # km/Mpc
NUMBER = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')
REL_TOL = 2e-3                                    # numbers closer than this count as equal


def code_cells(name):
    """Sources and stored text outputs of the code cells of notebooks/{name}.ipynb."""
    nb = json.loads((NB_DIR / f'{name}.ipynb').read_text())
    cells = []
    for cell in nb['cells']:
        if cell['cell_type'] != 'code':
            continue
        stored = ''
        for output in cell.get('outputs', []):
            if output.get('output_type') == 'stream':
                stored += ''.join(output.get('text', ''))
            elif 'data' in output and 'text/plain' in output['data']:
                text = ''.join(output['data']['text/plain'])
                if not text.startswith('<Figure'):
                    stored += text + '\n'
        cells.append((''.join(cell['source']), stored))
    return cells


def run_worker(variant):
    """Execute the notebooks' code cells with the chosen H0 and store their text outputs."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from IPython.core.interactiveshell import InteractiveShell
    from IPython.utils.capture import capture_output

    os.chdir(NB_DIR)
    sys.path.insert(0, '../python')
    import plotting as pl
    import prerecomb_estimates as pe

    if variant == 'fixed':
        pe.H0 = 100*pe.h/_Mpc_in_km_              # [1/s]
    elif variant != 'module':
        raise ValueError(f'unknown H0_VARIANT {variant!r}; choose one of {VARIANTS}')

    # No file is written and no LaTeX is needed: figures are built but never saved or drawn.
    pl.savefig = lambda *args, **kwargs: None
    plt.show = lambda *args, **kwargs: None
    style_use = plt.style.use

    def style_without_tex(*args, **kwargs):
        style_use(*args, **kwargs)
        plt.rcParams['text.usetex'] = False

    plt.style.use = style_without_tex

    results = {'H0': pe.H0}
    for name in NOTEBOOKS:
        shell = InteractiveShell()
        outputs = []
        for i, (source, _) in enumerate(code_cells(name)):
            with capture_output() as captured:
                result = shell.run_cell(source, store_history=False)
            error = ''
            if not result.success:
                exc = result.error_in_exec or result.error_before_exec
                error = f'{type(exc).__name__}: {exc}'
            outputs.append({'stdout': captured.stdout, 'error': error})
            plt.close('all')
        results[name] = outputs
        n_err = sum(bool(o['error']) for o in outputs)
        print(f'{variant}: {name}: {len(outputs)} cells, {n_err} failed', flush=True)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / f'h0_rerun_{variant}.json').write_text(json.dumps(results, indent=1))


def same_numbers(a, b):
    """True if two lines carry the same text and numbers equal within REL_TOL."""
    if NUMBER.sub('#', a) != NUMBER.sub('#', b):
        return False
    for x, y in zip(NUMBER.findall(a), NUMBER.findall(b)):
        x, y = float(x), float(y)
        if abs(x - y) > REL_TOL*max(abs(x), abs(y), 1e-300):
            return False
    return True


def clean(text):
    """Printed lines without ANSI codes, blank lines and trailing spaces."""
    text = re.sub(r'\x1b\[[0-9;]*m', '', text)
    return [line.rstrip() for line in text.splitlines() if line.strip()]


def run_driver():
    """Run both variants, check the baseline against the stored outputs, report the changes."""
    for variant in VARIANTS:
        env = dict(os.environ, H0_VARIANT=variant)
        done = subprocess.run([sys.executable, __file__], env=env, capture_output=True, text=True)
        print(done.stdout.strip())
        if done.returncode != 0:
            raise RuntimeError(f'variant {variant} failed:\n{done.stderr[-2000:]}')

    runs = {v: json.loads((OUT_DIR / f'h0_rerun_{v}.json').read_text()) for v in VARIANTS}
    print(f'\nH0: module {runs["module"]["H0"]:.4e} 1/s, fixed {runs["fixed"]["H0"]:.4e} 1/s')

    for name in NOTEBOOKS:
        cells = code_cells(name)
        base, fixed = runs['module'][name], runs['fixed'][name]

        # --- Baseline: the unpatched rerun must reproduce the stored outputs ---
        n_lines, n_diff = 0, 0
        for i, ((_, stored), out) in enumerate(zip(cells, base)):
            if out['error']:
                print(f'  {name} cell {i}: FAILED in the baseline: {out["error"][:200]}')
            old, new = clean(stored), clean(out['stdout'])
            n_lines += len(old)
            if len(old) != len(new):
                n_diff += abs(len(old) - len(new))
                continue
            n_diff += sum(not same_numbers(a, b) for a, b in zip(old, new))
        print(f'\n=== {name}: baseline reproduces {n_lines - n_diff} of {n_lines} stored output '
              f'lines ===')

        # --- Changes caused by the corrected H0 ---
        for i, (out_b, out_f) in enumerate(zip(base, fixed)):
            if out_f['error'] and not out_b['error']:
                print(f'  cell {i}: FAILED with the corrected H0: {out_f["error"][:200]}')
                continue
            old, new = clean(out_b['stdout']), clean(out_f['stdout'])
            if len(old) != len(new):
                print(f'  cell {i}: {len(old)} lines became {len(new)}')
                continue
            changed = [(a, b) for a, b in zip(old, new) if not same_numbers(a, b)]
            if changed:
                print(f'  cell {i}: {len(changed)} of {len(old)} lines change')
                for a, b in changed:
                    print(f'    - {a[:150]}')
                    print(f'    + {b[:150]}')


# ---- run --------------------------------------------------------------
if VARIANT:
    run_worker(VARIANT)
else:
    run_driver()
