"""
Consistency of the planned-run registry in python/build_data.py (RUNS) with the drivers:
every planned RUNS entry names the tag that python/run_zakharov.py will write for its case
(planned ES PIC runs are not listed: pars_from_tag cannot read an ES PIC tag), labels and tags
stay unique, the entries of completed runs (with a job id) are unchanged against HEAD, and
pars_from_tag reads each planned tag (so the manifest can list it as 'missing').
Nothing is built: the main block of build_data.py is not executed.
Run: module load python/3.13-26.11.0; python next_runs/tests/test_registry.py
"""

from _sandbox import Checks, REPO, source


def namespace(rel, version, marker):
    """Module namespace of a script without its main block (the text after marker)."""
    ns = {'__file__': str(REPO / rel), '__name__': rel}
    exec(compile(source(rel, version).split(marker)[0], rel, 'exec'), ns)
    return ns


check = Checks('build_data.py RUNS against the drivers')
bd = {v: namespace('python/build_data.py', v, '# ---- main ---') for v in ('head', 'work')}
runs_head, runs_work = bd['head']['RUNS'], bd['work']['RUNS']
done_head = [run for run in runs_head if run[3]]      # completed runs carry a job id
done_work = [run for run in runs_work if run[3]]
check(done_work[:len(done_head)] == done_head,
      f'the {len(done_head)} completed RUNS entries unchanged')
for i, name in ((0, 'labels'), (2, 'tags')):
    values = [run[i] for run in runs_work]
    check(len(set(values)) == len(values), f'RUNS {name} unique', f'{len(values)} entries')

zak = namespace('python/run_zakharov.py', 'work', '# ---- main loop')
esp = namespace('python/run_espic.py', 'work', '# ---- main loop')
zak_tags = {zak['case_tag'](c[1], c[2], c[3], c[4], c[5],
                            {**zak['DEFAULTS'], **(c[9] if len(c) > 9 else {})})
            for c in zak['CASES']}
esp_tags = {esp['case_tag'](c[1], c[2], c[5] if len(c) > 5 else 0,
                            {**esp['DEFAULTS'], **(c[6] if len(c) > 6 else {})})
            for c in esp['CASES']}
for label, model, tag, job, checks in (run for run in runs_work if not run[3]):
    driver_tags = zak_tags if model == 'zakharov' else esp_tags
    pars = bd['work']['pars_from_tag'](tag)
    check(tag in driver_tags and job == '', f'{label}: tag of a driver case, not submitted',
          f'{tag} -> ndim {pars["ndim"]}, E_DP {pars["E_DP"]:g}, N {pars["N"]}, '
          f'L {pars["L"]:g}, seed {pars["seed"]}')

check.done()
