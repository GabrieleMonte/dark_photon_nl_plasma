"""Record review packaging, source state and executed checks after verification."""
from pathlib import Path
import datetime,hashlib,json,re,subprocess
ROOT=Path(__file__).resolve().parents[1];DATE_ROOT=ROOT.parents[1];PROJECT=ROOT.parents[3]
repo=PROJECT/'GitHub/dark_photon_nl_plasma'
head=subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()
status=subprocess.check_output(['git','-C',str(repo),'status','--porcelain'],text=True)
assert head=='791afea404646b6ce4be9aabfbc6479b198e0389' and not status
execution=json.loads((ROOT/'evidence/notebook_execution.json').read_text())
assert len(execution)==11 and sum(r['executed_cells'] for r in execution)==207
assert all(not r['errors'] for r in execution)
series=json.loads((ROOT/'evidence/all_new_series.json').read_text())['series']
assert len(series)==51 and all(r['strict_time'] and r['finite'] for r in series)
cross=DATE_ROOT/'Review_of_Existing/03_Cross_Comparison'
inherit=json.loads((cross/'evidence/inherited_evidence.json').read_text())
assert all(r['unchanged'] for r in inherit['campaign_inputs'])
assert all(r['unchanged'] for r in inherit['comparison_artifacts'])
assert inherit['registered_attempt_count']==86
bad=[];mds=[]
for p in DATE_ROOT.rglob('*.md'):
    if 'snapshot' in p.parts or 'runtime' in p.parts:continue
    mds.append(p)
    for target in re.findall(r'\]\(([^)]+)\)',p.read_text()):
        if target.startswith(('https:','http:','#','mailto:')):continue
        target=target.split('#')[0].strip('<>')
        if target and not (p.parent/target).exists():bad.append((str(p),target))
assert not bad,bad
artifacts={}
for p in sorted(DATE_ROOT.rglob('*')):
    if not p.is_file() or any(x in p.parts for x in ('snapshot','runtime','__pycache__')):continue
    if p.name=='REVIEW_MANIFEST.json':continue
    raw=p.read_bytes();artifacts[str(p.relative_to(DATE_ROOT))]=dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
manifest=dict(reviewed_head=head,previous_head='f89d78a85d48152d4488f3f04962fe50ede28179',
    recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    original_checkout_clean=True,review_tasks=[1,3],
    review_status='Complete for the available snapshot; physical parent questions remain qualified/open.',
    scheduler_jobs_submitted=0,new_production_plasma_evolutions=0,
    notebook_count=11,notebook_analysis_cells=207,notebook_errors=0,new_unique_series_audited=51,
    campaign_input_hashes_rechecked=len(inherit['campaign_inputs']),
    prior_comparison_artifacts_rechecked=len(inherit['comparison_artifacts']),
    parent_questions_closed=[],packaging=dict(markdown_files=len(mds),broken_local_links=bad),
    artifacts_relative_to_Dec_29=artifacts,
    limitations=['Reduced-data identity does not certify unavailable raw-to-table provenance.',
        'Notebook replay is analysis execution, not rerunning all original plasma validation jobs.',
        'Earlier solver tests are inherited after identity checks; new checks target analysis and added data.',
        'Profile/anchor/thermal sensitivity calculations are not replacement observational constraints.'])
(DATE_ROOT/'REVIEW_MANIFEST.json').write_text(json.dumps(manifest,indent=2))
print(json.dumps({k:v for k,v in manifest.items() if k!='artifacts_relative_to_Dec_29'},indent=2))
print('Artifacts indexed:',len(artifacts))
