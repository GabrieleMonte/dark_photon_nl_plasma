"""Independent loader of the run tables (no use of the project's analysis.py)."""
import csv
import re
from pathlib import Path

import numpy as np

REPO = Path('/global/u1/g/gab97/entity/dark_photon_nl_plasma')
DATA = REPO / 'data'


def manifest():
    with open(DATA / 'manifest.csv', newline='') as f:
        return list(csv.DictReader(f))


def header_pars(header):
    lines = [line.lstrip('#').strip() for line in header.strip().splitlines()]
    pars = {}
    for item in lines[0].split():
        key, _, val = item.partition('=')
        try:
            pars[key] = float(val)
        except ValueError:
            pars[key] = val
    cols = re.sub(r'\[[^\]]*\]', ' ', lines[1]).split() if len(lines) > 1 else []
    return pars, cols, lines


def load(row):
    with np.load(DATA / row['file']) as d:
        out = {k: d[k] for k in d.files if k != 'header'}
        out['header'] = str(d['header'])
    out['pars'], out['cols'], out['hlines'] = header_pars(out['header'])
    out['row'] = row
    return out


def by_label():
    return {r['label']: r for r in manifest()}
