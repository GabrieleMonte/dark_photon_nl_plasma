"""Freeze a DAG that adopts the existing qualification and gates all three E seed nodes."""
from pathlib import Path
import json,hashlib,shutil,subprocess,importlib.util
ROOT=Path(__file__).resolve().parents[1]
HOME_JOBS=Path('/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/E')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def record(case):
 run=ROOT/('qualification' if case=='qualification' else 'runs')/case/'attempt001';job=HOME_JOBS/case/'attempt001'
 return {'case':case,'attempt':'attempt001','run_directory':str(run),'job_directory':str(job),
         'input_sha256':sha(run/'input.tar'),'submit_sha256':sha(run/'submit.sub'),'executable_sha256':sha(job/'run.sh')}
w=ROOT/'workflow';w.mkdir(exist_ok=True);home=HOME_JOBS/'workflow';home.mkdir(exist_ok=True)
assert not (w/'submission.json').exists(),'Workflow already submitted'
qual=record('qualification');qual['scheduler_id']=json.loads((Path(qual['run_directory'])/'submission.json').read_text())['scheduler_id']
prod=[record(c['case_id']) for c in json.loads((ROOT/'planning/cases.json').read_text())]
shutil.copyfile(ROOT/'operations/gate_e.py',w/'gate_e.py')
manifest={'qualification':qual,'production':prod,'gate_sha256':sha(w/'gate_e.py'),'active_dag':'batch.dag'}
(ROOT/'planning/workflow.json').write_text(json.dumps(manifest,indent=2)+'\n')
s=importlib.util.spec_from_file_location('gate',w/'gate_e.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
_,pilot=m.verify_prepared(qual);checks={}
for rec in prod:
 _,p=m.verify_prepared(rec)
 checks[rec['case']+'_code_matches_pilot']=all(p['files'][k]==v for k,v in pilot['files'].items() if k!='config.json')
 checks[rec['case']+'_matches_registry']=p['case'] in json.loads((ROOT/'planning/cases.json').read_text())
try:m.qualify(qual,prod,1)
except AssertionError:checks['failed_pilot_cannot_release']=True
else:checks['failed_pilot_cannot_release']=False
assert all(checks.values()),checks
(w/'pre_submission_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
(home/'noop.sub').write_text('universe = local\nexecutable = /bin/true\nnotification = Never\nqueue 1\n')
gate=str(w/'gate_e.py').replace('/mnt/htc-cephfs/fuse/root/staging/','/staging/',1)
lines=[f'JOB QUALIFICATION {home}/noop.sub NOOP',f'SCRIPT DEFER 75 60 PRE QUALIFICATION /usr/bin/python3 {gate} await']
for i,r in enumerate(prod,1):
 lines += [f'JOB E{i} {r["job_directory"]}/submit.sub',f'SCRIPT PRE E{i} /usr/bin/python3 {gate} pre {r["case"]}']
lines += ['PARENT QUALIFICATION CHILD '+' '.join('E'+str(i) for i in range(1,len(prod)+1)),f'NODE_STATUS_FILE {home}/nodes.status 30 ALWAYS-UPDATE','']
dag='\n'.join(lines);(w/'batch.dag').write_text(dag);(home/'batch.dag').write_text(dag)
r=subprocess.run(['condor_submit_dag','-no_submit','-maxjobs','3','-maxpre','1','-notification','Never','-batch-name','Gab_E_20261229',str(home/'batch.dag')],cwd=home,capture_output=True,text=True)
(w/'dry_run.stdout').write_text(r.stdout);(w/'dry_run.stderr').write_text(r.stderr)
assert r.returncode==0,r.stderr
print('Prepared three-node batch with a verified qualification dependency.')
