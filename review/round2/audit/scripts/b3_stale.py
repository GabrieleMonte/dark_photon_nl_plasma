"""List markdown/code source lines of notebooks 00, 07, 08, 09 (and others) that carry
H0-dependent numbers; outputs excluded. Prints notebook, cell index, type and line."""
import json
import re
from pathlib import Path

REPO = Path('/global/u1/g/gab97/entity/dark_photon_nl_plasma')
pats = [r'\b148\b', r'\b150\b', r'1\.8e-0?7', r'6\.4e-0?7', r'9\.8e-11', r'1\.5e-12', r'\b84\b',
        r'\b296\b', r'2\.2e\+?0?4', r'3\.1e\+?0?4', r'0\.66', r'0\.83\b', r'1\.29', r'1\.73',
        r'9\.80?\b', r'\b306\b', r'2\.9e-0?6', r'3\.9e\+?0?4', r'1\.4e-0?7', r'0\.46\b',
        r'\b1200\b', r'1\.2e\+?0?3', r'0\.026', r'0\.0039', r'0\.0094', r'0\.095', r'\b270\b',
        r'0\.09', r'7\.0?e\+?0?4', r'3\.5e-0?7', r'7\\times 10\^\{?4', r'1\.8\\times 10\^\{-7',
        r'6\.4\\times', r'9\.8\\times', r'1\.5\\times 10\^\{-12', r'2\.2\\times 10\^\{?4',
        r'3\.1\\times 10\^\{?4', r'6\.5', r'\b75\b', r'2\\text\{--\}6', r'2--6', r'2–6',
        r'0\.004', r'0\.009', r'10\^2', r'10²', r'\b45\b', r'7–1200', r'\b7\b.*1200',
        r'4\.0\\times 10\^\{-11', r'7\.3', r'3\.3\\times 10\^\{-12', r'3\.6e-0?7', r'2\.7e-0?7']
rx = re.compile('|'.join(pats))
for name in ('00_overview', '07_heating_and_compton', '08_weak_drive',
             '09_consequences_for_bounds'):
    nb = json.load(open(REPO/'notebooks'/f'{name}.ipynb'))
    for i, cell in enumerate(nb['cells']):
        src = ''.join(cell['source']).split('\n')
        for j, line in enumerate(src):
            if rx.search(line):
                print(f'{name[:2]} cell {i:2d} [{cell["cell_type"][:4]}] l{j:3d}: {line[:330]}')
