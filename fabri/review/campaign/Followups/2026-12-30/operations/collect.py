"""Observe follow-up jobs and collect small results, preserving all attempt archives."""
from pathlib import Path
import json,subprocess,tarfile,shutil,datetime
ROOT=Path(__file__).resolve().parents[1]
attrs='ClusterId,ProcId,JobStatus,HoldReason,RemoteHost,JobStartDate,NumJobStarts,GabFollowupCase,ExitCode,CompletionDate'
r=subprocess.run(['condor_q','-constraint','GabFollowupCampaign == "Gab_Followups_20261230"','-attributes',attrs,'-json'],capture_output=True,text=True,check=True)
queued={f'{r["ClusterId"]}.{r["ProcId"]}':r for r in json.loads(r.stdout or '[]')};rows=[]
utc=datetime.datetime.now(datetime.timezone.utc).isoformat()
for receipt in sorted((ROOT/'runs').glob('*/attempt*/submission.json')):
    rec=json.loads(receipt.read_text());run=receipt.parent;job=rec['scheduler_id'];home=Path(rec['job_directory'])
    dest=run/'logs';dest.mkdir(exist_ok=True)
    for ext in ('out','err','log'):
        p=home/(job+'.'+ext)
        if p.exists():shutil.copyfile(p,dest/p.name)
    for archive in run.glob('results_*.tar'):
        try:
            with tarfile.open(archive) as tf:
                for n in ('result.npz','status.json','runtime.json','manifest.json','config.json','preflight.json','failure.txt','exit_code.txt'):
                    try:m=tf.getmember(n)
                    except KeyError:continue
                    assert m.isfile() and m.size<100_000_000
                    out=run/'results';out.mkdir(exist_ok=True);(out/n).write_bytes(tf.extractfile(m).read())
        except (tarfile.ReadError,EOFError):pass
    ad=queued.get(job,{})
    log=dest/(job+'.log');events=log.read_text() if log.exists() else ''
    if not ad and 'Normal termination (return value 0)' in events:
        ad={'JobStatus':4,'ExitCode':0,'observation_source':'Final scheduler event'}
    if not ad and (run/'retirement.json').exists():
        retirement=json.loads((run/'retirement.json').read_text())
        if retirement['state']=='REMOVED':
            ad={'JobStatus':3,'observation_source':'Explicit removal receipt','replacement':retirement['replacement']}
    state={1:'IDLE',2:'RUNNING',3:'REMOVED',4:'COMPLETED',5:'HELD',6:'TRANSFERRING',7:'SUSPENDED'}.get(ad.get('JobStatus'),'UNKNOWN')
    stdout=dest/(job+'.out');text=stdout.read_text() if stdout.exists() else ''
    phase='production' if 'PREFLIGHT PASSED; STARTING OR RESUMING' in text else 'GPU/native-restart preflight'
    if 'failure.txt' in [p.name for p in (run/'results').glob('*')]:phase='FAILED; inspect retained evidence'
    (run/'scheduler.json').write_text(json.dumps({'observed_utc':utc,'phase':phase,**ad},indent=2)+'\n')
    rows.append({'case':rec['case'],'job':job,'state':state,'phase':phase,'hold_reason':ad.get('HoldReason')})
(ROOT/'scheduler.json').write_text(json.dumps({'observed_utc':utc,'jobs':rows},indent=2)+'\n')
lines=['# Follow-up scheduler snapshot','',f'Observed {utc}; this is not continuous monitoring.','',
       '| Case | Job | State | Phase |','|---|---|---|---|']
lines += [f'| {r["case"]} | {r["job"]} | {r["state"]} | {r["phase"]} |' for r in rows]
(ROOT/'STATUS.md').write_text('\n'.join(lines)+'\n');print('\n'.join(lines))
