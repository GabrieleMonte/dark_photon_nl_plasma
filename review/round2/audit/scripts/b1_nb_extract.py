"""Extract code, markdown and text outputs of notebooks (working tree and HEAD) to text files."""
import json
import subprocess
import sys
from pathlib import Path

REPO = '/global/u1/g/gab97/entity/dark_photon_nl_plasma'
OUT = Path('/tmp/claude-115361/s/359166081400/scratchpad/audit/nb')
names = sorted(p.name for p in Path(REPO, 'notebooks').glob('*.ipynb'))


def dump(nb, path):
    lines = []
    for i, cell in enumerate(nb['cells']):
        src = ''.join(cell['source'])
        lines.append(f'##### CELL {i} [{cell["cell_type"]}]')
        lines.append(src)
        if cell['cell_type'] == 'code':
            for out in cell.get('outputs', []):
                if out['output_type'] == 'stream':
                    lines.append(f'##### OUT {i} (stream)')
                    lines.append(''.join(out['text']))
                elif out['output_type'] in ('execute_result', 'display_data'):
                    for mime in ('text/markdown', 'text/html', 'text/latex', 'text/plain'):
                        txt = out.get('data', {}).get(mime)
                        if txt:
                            lines.append(f'##### OUT {i} ({mime})')
                            lines.append(''.join(txt))
                    kinds = [m for m in out.get('data', {}) if m.startswith('image/')]
                    if kinds:
                        import hashlib
                        for m in kinds:
                            dat = out['data'][m]
                            dat = ''.join(dat) if isinstance(dat, list) else dat
                            lines.append(f'##### OUT {i} ({m}) sha1 '
                                         f'{hashlib.sha1(dat.encode()).hexdigest()[:12]} '
                                         f'len {len(dat)}')
                elif out['output_type'] == 'error':
                    lines.append(f'##### OUT {i} (ERROR) {out.get("ename")}: {out.get("evalue")}')
    path.write_text('\n'.join(lines))


for name in names:
    with open(Path(REPO, 'notebooks', name)) as fh:
        dump(json.load(fh), OUT/(name.replace('.ipynb', '') + '.wt.txt'))
    if name[:2] in ('00', '07', '08', '09'):
        blob = subprocess.run(['git', '-C', REPO, 'show', f'HEAD:notebooks/{name}'],
                              capture_output=True, check=True).stdout
        dump(json.loads(blob), OUT/(name.replace('.ipynb', '') + '.head.txt'))
print('\n'.join(sorted(p.name for p in OUT.iterdir())))
