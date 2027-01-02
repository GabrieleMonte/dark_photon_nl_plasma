"""Observe this campaign only; archive logs and collect compact returned products."""
from pathlib import Path
import datetime,json,subprocess,tarfile,shutil
ROOT=Path(__file__).resolve().parents[1]
TAG='GabECampaign == "Gab_E_20261229"'
attrs='ClusterId,ProcId,GabECase,GabEAttempt,QDate,JobStatus,HoldReason,ExitCode,RemoteHost,JobStartDate,CompletionDate,NumJobStarts,NumCkpts,MemoryUsage,ResidentSetSize,RemoteWallClockTime,RequestMemory,RequestDisk,DiskUsage'
def query(command):
    r=subprocess.run(command,capture_output=True,text=True,check=True,timeout=45)
    return json.loads(r.stdout or '[]')
queued=query(['condor_q','-constraint',TAG,'-attributes',attrs,'-json'])
# History is searched in write order, not guaranteed CompletionDate order. Bound
# the match count by actual final-termination logs, excluding currently active jobs.
workflow_file=ROOT/'planning/workflow.json'
wf=json.loads(workflow_file.read_text()) if workflow_file.exists() else {}
records=wf.get('production',[])+([wf['qualification']] if 'qualification' in wf else [])
finished=sum(any('Normal termination (return value ' in f.read_text() for f in Path(r['job_directory']).glob('*.log')) for r in records)
past=query(['condor_history','-constraint',TAG,'-scanlimit','20000','-limit',str(finished),'-attributes',attrs,'-json']) if finished else []
lookup={f'{a["ClusterId"]}.{a["ProcId"]}':a for a in past+queued}
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
rows=[]
workflow_path=ROOT/'planning/workflow.json'
workflow=json.loads(workflow_path.read_text()) if workflow_path.exists() else {}
prepared=workflow.get('production',[])+([workflow['qualification']] if 'qualification' in workflow else [])
for job,ad in lookup.items():
    rec=next((r for r in prepared if r['case']==ad.get('GabECase') and r['attempt']==ad.get('GabEAttempt')),None)
    if rec and not (Path(rec['run_directory'])/'submission.json').exists():
        (Path(rec['run_directory'])/'submission.json').write_text(json.dumps({**rec,'state':'SUBMITTED_VIA_DAG','scheduler_id':job,'observed_utc':now,'scheduler_qdate':ad.get('QDate')},indent=2)+'\n')
receipts=list(ROOT.glob('runs/*/attempt*/submission.json'))+list(ROOT.glob('qualification/qualification/attempt*/submission.json'))
for receipt in sorted(receipts):
    r=json.loads(receipt.read_text());job=r.get('scheduler_id');run=receipt.parent
    if not job:continue
    ad=lookup.get(job,{})
    if not ad:
        log=Path(r['job_directory'])/(job+'.log')
        result=run/'results/exit_code.txt'
        if log.exists() and 'Normal termination (return value 0)' in log.read_text() and result.exists() and result.read_text().strip()=='0':
            ad={'JobStatus':4,'ExitCode':0,'observation_source':'Final scheduler event and returned exit_code; outside bounded history snapshot'}
    (run/'scheduler.json').write_text(json.dumps({'observed_utc':now,**ad},indent=2)+'\n')
    logs=run/'logs';logs.mkdir(exist_ok=True)
    for ext in ('out','err','log'):
        src=Path(r['job_directory'])/(job+'.'+ext)
        if src.exists():shutil.copyfile(src,logs/src.name)
    for archive in run.glob('results_*.tar'):
        try:
            with tarfile.open(archive) as tf:
                members=tf.getmembers()
                out=run/'results';out.mkdir(exist_ok=True)
                for m in members:
                    if m.name in ('manifest.json','config.json','result.npz','status.json','runtime.json','qualification.json','pilot_preflight.json','restore_audit.json','failure.txt','exit_code.txt'):
                        assert m.isfile() and m.size<100_000_000
                        with tf.extractfile(m) as f:(out/m.name).write_bytes(f.read())
        except (tarfile.ReadError,EOFError):pass # Output transfer may still be in progress.
    state={1:'IDLE',2:'RUNNING',3:'REMOVED',4:'COMPLETED',5:'HELD',6:'TRANSFERRING',7:'SUSPENDED'}.get(ad.get('JobStatus'),'NOT_IN_SNAPSHOT')
    rows.append((r['case'],r['attempt'],job,state,ad.get('HoldReason','')))
for rec in prepared:
    if not (Path(rec['run_directory'])/'submission.json').exists():
        rows.append((rec['case'],rec['attempt'],'pending','WAITING_FOR_QUALIFICATION_OR_DAG_SUBMISSION',''))
home_workflow=Path('/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/E/workflow')
if home_workflow.exists():
    dest=ROOT/'workflow/logs';dest.mkdir(exist_ok=True)
    for src in home_workflow.glob('*'):
        if src.is_file() and (src.name=='nodes.status' or (src.name.startswith('batch') and src.suffix in ('.out','.log','.err'))):
            shutil.copyfile(src,dest/src.name)
text=['# E campaign scheduler snapshot','',f'Observed {now}. This is a saved snapshot, not continuous monitoring.','',
      '| Case | Attempt | Job | Scheduler state |','|---|---|---|---|']
for case,attempt,job,state,reason in rows:
    text.append(f'| {case} | {attempt} | {job} | {state} |')
    if reason:print(job,'HOLD:',reason)
text+=['','See [README.md](README.md) for settings, qualification and scientific acceptance.',
       'A completed scheduler job is not automatically a scientifically accepted result.','']
(ROOT/'STATUS.md').write_text('\n'.join(text))
print('\n'.join(text))
