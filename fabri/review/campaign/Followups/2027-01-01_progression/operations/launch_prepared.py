"""Submit the reviewed recovery/check archives without rebuilding their prepared inputs."""
from pathlib import Path
import json,hashlib,datetime,subprocess,re
ROOT=Path(__file__).resolve().parents[1]
HOME_JOBS=Path('/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/Followups/2027-01-01_progression')
checks=json.loads((ROOT/'qualification/pre_submission_checks.json').read_text());summary=[]
for c in json.loads((ROOT/'planning/cases.json').read_text()):
    case=c['case_id'];run=ROOT/'runs'/case/'attempt001';jobdir=HOME_JOBS/case/'attempt001'
    assert checks[case]['passed'] and hashlib.sha256((run/'input.tar').read_bytes()).hexdigest()==checks[case]['input_sha256']
    assert (run/'submit.sub').read_bytes()==(jobdir/'submit.sub').read_bytes()
    assert (ROOT/'operations/run.sh').read_bytes()==(jobdir/'run.sh').read_bytes()
    assert json.loads((run/'manifest.json').read_text())['case']==c
    receipt_path=run/'submission.json'
    if receipt_path.exists():
        r=json.loads(receipt_path.read_text());assert r['state']=='SUBMITTED','Uncertain prior submission; reconcile first'
        summary.append(r);continue
    q=subprocess.run(['condor_q','-constraint',f'GabFollowupCampaign == "Gab_Followups_20270101_progression" && GabFollowupCase == "{case}"','-json'],capture_output=True,text=True,check=True)
    assert not json.loads(q.stdout or '[]'),'Case already active/held'
    r={'state':'SUBMITTING','case':case,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
       'run_directory':str(run),'job_directory':str(jobdir),'input_sha256':checks[case]['input_sha256']}
    with receipt_path.open('x') as f:json.dump(r,f,indent=2)
    result=subprocess.run(['condor_submit','-terse',str(jobdir/'submit.sub')],capture_output=True,text=True)
    match=re.search(r'(?m)^(\d+)\.(\d+)',result.stdout)
    r.update(returncode=result.returncode,stdout=result.stdout,stderr=result.stderr,
        state='SUBMITTED' if result.returncode==0 and match else 'UNCERTAIN_RECONCILE_BEFORE_RETRY')
    if match:r['scheduler_id']='.'.join(match.groups())
    receipt_path.write_text(json.dumps(r,indent=2)+'\n');assert r['state']=='SUBMITTED'
    summary.append(r);print(case,r['scheduler_id'],flush=True)
    (ROOT/'SUBMISSIONS.json').write_text(json.dumps(summary,indent=2)+'\n')
