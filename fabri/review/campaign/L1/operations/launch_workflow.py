"""Submit the frozen, qualification-gated initial L1 batch once; save the receipt."""
from pathlib import Path
import json,datetime,subprocess,re,shutil
ROOT=Path(__file__).resolve().parents[1]
home=Path('/home/fevassallo/Projects/Dark_Photons_NL/Expensive_Runs/L1/workflow')
w=ROOT/'workflow';receipt_path=w/'submission.json'
assert not receipt_path.exists(),'Receipt exists: reconcile before retrying'
checks=json.loads((w/'pre_submission_checks.json').read_text());assert checks and all(checks.values())
assert (home/'batch.dag').read_bytes()==(w/'batch.dag').read_bytes()
workflow=json.loads((ROOT/'planning/workflow.json').read_text())
receipt={'state':'SUBMITTING','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
    'production_nodes':len(workflow['production']),'qualification_job':workflow['qualification']['scheduler_id'],'initialdir':str(home)}
with receipt_path.open('x') as f:json.dump(receipt,f,indent=2)
shutil.copyfile(home/'batch.dag.condor.sub',w/'controller.sub')
r=subprocess.run(['condor_submit','-terse','batch.dag.condor.sub'],cwd=home,capture_output=True,text=True)
receipt.update(returncode=r.returncode,stdout=r.stdout,stderr=r.stderr)
m=re.search(r'(?m)^(\d+)\.(\d+)',r.stdout)
receipt['state']='SUBMITTED' if r.returncode==0 and m else 'UNCERTAIN_RECONCILE_BEFORE_RETRY'
if m:receipt['scheduler_id']='.'.join(m.groups())
receipt_path.write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
assert receipt['state']=='SUBMITTED'
