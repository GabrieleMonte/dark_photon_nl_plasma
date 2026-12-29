"""
Helpers of the regression tests in this folder: copies of the repository files at HEAD (git)
or in the working tree, placed in a scratch tree with the repository layout, so that a script
that writes next to itself (review/out, data/raw) writes into the scratch tree instead.

Nothing here touches the repository except reading files and `git show HEAD:path`.
"""

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def source(rel, version):
    """Text of the repository file rel at 'head' (git HEAD) or 'work' (working tree)."""
    if version == 'head':
        return subprocess.run(['git', '-C', str(REPO), 'show', f'HEAD:{rel}'], check=True,
                              capture_output=True, text=True).stdout
    if version == 'work':
        return (REPO / rel).read_text()
    raise ValueError(f'version must be \'head\' or \'work\'; got {version!r}')


def make_tree(root, version, files, patches=None):
    """Write the files (paths relative to the repository) into root; patches maps a path to
    a list of (old, new) text replacements, each of which must match exactly once."""
    root = Path(root)
    for rel in files:
        text = source(rel, version)
        for old, new in (patches or {}).get(rel, ()):
            if text.count(old) != 1:
                raise RuntimeError(f'patch target found {text.count(old)} times in {rel} '
                                   f'({version}): {old!r}')
            text = text.replace(old, new)
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
    return root


def load_module(path, name):
    """Import the module file at path under a unique name."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run_script(path, env=None, cwd=None):
    """Run a Python script in a subprocess; return (exit code, stdout). stderr is kept only
    when the run fails (the NERSC Python module prints harmless atexit noise there)."""
    proc = subprocess.run([sys.executable, '-u', str(path)], cwd=cwd, capture_output=True,
                          text=True, env={**os.environ, **(env or {})})
    out = proc.stdout
    if proc.returncode:
        out += '\n--- stderr ---\n' + proc.stderr
    return proc.returncode, out


class Checks:
    """Collect PASS/FAIL lines; exit status 1 at the end if any check failed."""

    def __init__(self, title):
        self.title, self.n_fail, self.n = title, 0, 0
        print(f'== {title}', flush=True)

    def __call__(self, ok, what, detail=''):
        self.n += 1
        self.n_fail += not ok
        print(f'  [{"PASS" if ok else "FAIL"}] {what}{": " + detail if detail else ""}',
              flush=True)
        return ok

    def done(self):
        print(f'== {self.title}: {self.n - self.n_fail}/{self.n} checks passed', flush=True)
        sys.exit(1 if self.n_fail else 0)
