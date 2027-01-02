from pathlib import Path
import json,sys,tempfile,gc,shutil
ROOT=Path(__file__).resolve().parents[1];family=sys.argv[1]
sys.path.insert(0,str(ROOT/'software'/family))
import preflight
checks={}
cases=[c for c in json.loads((ROOT/'planning/cases.json').read_text()) if c['adapter']==family]
with tempfile.TemporaryDirectory() as td:
    root=Path(td);initial=None
    if family=='B':
        import run_b
        m=run_b.DrivenZakharov(3,16,32.,1e-4,use_gpu=False);m.seed_noise(1e-6,seed=1);m.run(100,2)
        initial=root/'hot.npz';m.save_state(initial);del m
    for c in cases:
        # Exercise production configuration guards without allocating a production grid.
        if family=='D':
            import run_d
            run_d.namespace(c,False,root/'production_config')
        elif family=='L1':
            import run_staged
            run_staged.namespace(c,False,root/'production_config')
        checks[c['case_id']+'_production_config_admitted']=True
        q=preflight.configuration(c,small=True);folder=root/c['case_id']
        try:preflight.advance(q,folder,gpu=False,force=True,initial=initial)
        except SystemExit as e:assert e.code==85
        else:raise AssertionError('No forced checkpoint')
        if (folder/'native').exists():shutil.rmtree(folder/'native')
        preflight.advance(q,folder,gpu=False,initial=initial)
        checks.update({c['case_id']+'_'+k:v for k,v in preflight.compare_reference(q,folder,False,initial).items()})
        try:preflight.advance(dict(q,case_id='wrong'),folder,False,initial=initial)
        except RuntimeError as e:checks[c['case_id']+'_wrong_config_rejected']='configuration hash' in str(e)
        else:checks[c['case_id']+'_wrong_config_rejected']=False
        gc.collect()
assert checks and all(checks.values()),checks
(ROOT/'qualification'/('cpu_'+family+'.json')).write_text(json.dumps(checks,indent=2)+'\n')
print(json.dumps(checks,indent=2))
