"""Copy the reviewed campaign into this subtree; never launch jobs or edit Gab's files.
Usage: python fabri/python/build_handoff.py /path/to/Dark_Photons_NL
Run only when intentionally updating this frozen handoff; subsequent notebooks need no staging access.
"""
from pathlib import Path
import argparse,hashlib,json,csv,shutil,tarfile,re,datetime,os
P=argparse.ArgumentParser();P.add_argument('project',type=Path);a=P.parse_args()
DEST=Path(__file__).resolve().parents[1];PROJECT=a.project.resolve();SRC=PROJECT/'Expensive_Runs'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for chunk in iter(lambda:f.read(4*1024**2),b''):h.update(chunk)
 return h.hexdigest()
def write(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,indent=2)+'\n')
copied=[];mapping={}
def cp(p,d):
 d.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,d)
 copied.append({'path':str(d.relative_to(DEST)),'source':str(p.relative_to(PROJECT)),'bytes':d.stat().st_size,'sha256':sha(d)})
 mapping[p.resolve()]=d.resolve()
metrics=json.loads((SRC/'Progress_Reviews/2027-01-02/analysis/metrics.json').read_text());assert metrics['completed_count']==45
families=['A','B','L1','D','E'];groups=families+['Followups/'+p.name for p in sorted((SRC/'Followups').iterdir()) if p.is_dir()]
allowed={'.md','.py','.sh','.json','.sub','.ad','.txt','.png','.pdf','.patch'}
# Small operational/scientific evidence. Exclude vendor copies, broad queue snapshots and raw logs.
for group in groups+['Progress_Reviews','checks']:
 base=SRC/group
 if not base.exists():continue
 for p in sorted(base.rglob('*')):
  if not p.is_file() or p.is_symlink():continue
  rel=p.relative_to(SRC);parts=rel.parts
  if any(x in parts for x in ('vendor','runtime','__pycache__','logs','native','resume','before','handoff')):continue
  if p.suffix not in allowed or p.stat().st_size>5_000_000:continue
  if p.name.startswith('queue_') or p.name in ('all_jobs.json','final_status_summary.json'):continue
  # Only source code from frozen upstream snapshots; avoid duplicated upstream overview trees.
  if 'reference' in parts and p.suffix not in ('.py','.sh'):continue
  cp(p,DEST/'review/campaign'/rel)
for name in ['STATE_OF_AFFAIRS.md','GITHUB_HANDOFF.md','FILE_REQUIREMENTS.md','FILE_AVAILABILITY.json']:
 cp(SRC/name,DEST/'review/campaign'/name)
cp(SRC/'Updates/99e5f3b/REVIEW.md',DEST/'review/campaign/Updates/99e5f3b/REVIEW.md')
rows=[]
for case,r in metrics['runs'].items():
 src=SRC/r['path'];dst=DEST/'data/tables'/f'{case}.npz';cp(src,dst);assert sha(dst)==r['sha256']
 run=src.parent.parent;cfg=json.loads((src.parent/'config.json').read_text());status=json.loads((src.parent/'status.json').read_text());manifest=json.loads((src.parent/'manifest.json').read_text())
 receipt=json.loads((run/'submission.json').read_text());family=case.split('_')[0];family='L1' if family.startswith('L1') else family[0]
 pars={}
 if 'env' in cfg:
  e=cfg['env'];pars={k:e.get(v,'') for k,v in [('dt','SL_DT'),('seed','SL_SEED'),('N','SL_N'),('L','SL_L'),('A_eff','SL_AEFF')]}
 elif 'reference_case' in cfg:
  c=cfg['reference_case']
  if family=='E':pars={'E_DP':c[1],'wdot':c[2],'seed':c[6].get('seed',0)}
  else:pars={'N':c[2],'L':c[3],'E_DP':c[4],'wdot':c[5],'dt':c[8],'seed':c[9].get('seed',0)}
 else:pars={k:cfg.get(k,'') for k in ('N','L','E_DP','dt','seed','x')}
 rows.append({'case':case,'family':family,'state':'completed_numerical_trajectory','file':str(dst.relative_to(DEST)),'bytes':dst.stat().st_size,'sha256':sha(dst),'source_commit':manifest.get('source_commit',''),'job':receipt.get('scheduler_id',receipt.get('cluster_id','')),'campaign':r['group'],'record':str((DEST/'review/campaign'/run.relative_to(SRC)).relative_to(DEST)),'t_last':r['t_last'],'Q_in_last':r['Q_in_last'],'f':status.get('f',''),'c':r.get('c',''),'wave_budget_fraction':r.get('local_budget_fraction',r['budget_fraction_last']) if family!='E' else '', 'kinetic_new_budget_signed_fraction':status.get('new_budget_res_over_abs_Q',''),'late_work_fraction':r['late_work_range'],'science_wall_seconds':status.get('wall_seconds',''),**pars})
fields=['case','family','state','file','bytes','sha256','source_commit','job','campaign','record','N','L','E_DP','wdot','dt','seed','A_eff','x','t_last','Q_in_last','f','c','wave_budget_fraction','kinetic_new_budget_signed_fraction','late_work_fraction','science_wall_seconds']
with (DEST/'data/manifest.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
write(DEST/'data/manifest.json',rows)
# Historical baselines remain distinguishable from the 45 newly audited trajectories.
controls=[]
for family in families:
 for p in sorted((SRC/family/'inputs/controls').glob('*.npz')):
  d=DEST/'data/controls'/family/p.name;cp(p,d);controls.append({'family':family,'name':p.stem,'file':str(d.relative_to(DEST)),'bytes':d.stat().st_size,'sha256':sha(d),'source':'historical upstream control; not a new campaign trajectory'})
write(DEST/'data/controls/manifest.json',controls)
# Optional four exact strided snapshot members used by the latest spatial audit.
comparisons=json.loads((SRC/'Progress_Reviews/2027-01-02/analysis/comparisons.json').read_text());snaps=[]
for key,s in comparisons['snapshot_flags'].items():
 case=next(r['case'] for r in rows if Path(s['archive']).parent==Path(r['record']).relative_to('review/campaign'))
 arc=SRC/s['archive'];dst=DEST/'data/snapshots'/f'{case}.npz'
 with tarfile.open(arc) as tf:
  member=tf.getmember(s['member']);assert member.isfile() and member.size<150_000_000
  with tf.extractfile(member) as inf,dst.open('wb') as out:shutil.copyfileobj(inf,out)
 assert sha(dst)==s['snapshot_member_sha256']
 snaps.append({'case':case,'file':str(dst.relative_to(DEST)),'bytes':dst.stat().st_size,'sha256':sha(dst),'source_archive':s['archive'],'source_member':s['member'],'scope':s['caveat']})
write(DEST/'data/snapshots/manifest.json',snaps)
failed=SRC/'Progress_Reviews/2026-12-30_held_job_review/D1_partial_history.npz'
if failed.exists():cp(failed,DEST/'data/failures/D1_partial_history.npz')
# Preserve the earlier critique as dated context, with its bounded supporting evidence.
context=PROJECT/'Reviews_of_Gabs_Work/Dec_29/Review_of_Existing/01_Gab_Repository'
for prefix in ['CRITIQUES_AND_NOTEBOOK_GUIDE.md','evidence','checks','reports']:
 p=context/prefix
 for source in ([p] if p.is_file() else p.rglob('*') if p.exists() else []):
  if source.is_file() and source.suffix in allowed and source.stat().st_size<5_000_000:cp(source,DEST/'review/context/2026-12-29'/source.relative_to(context))
# Point copied document links at included data, or explicitly at the external-artifact register.
# Original source hashes above remain an audit of pre-edit input, not claims about rewritten documents.
link_edits=[]
for source,dst in list(mapping.items()):
 if dst.suffix!='.md':continue
 text=dst.read_text();before=text
 if 'review/context/' in str(dst):
  pass  # Add the handoff notice after rewriting original-source links below.
 def fix(match):
  target=match.group(1)
  if target.startswith(('http:','https:','mailto:','#')):return match.group(0)
  path,sep,anchor=target.partition('#');ref=(source.parent/path).resolve()
  if ref in mapping:new=mapping[ref]
  elif any(x==ref or ref in x.parents for x in mapping):
   # A directory link is valid if its matching copied directory exists.
   if ref.is_relative_to(SRC):new=DEST/'review/campaign'/ref.relative_to(SRC)
   else:return match.group(0)
  elif 'snapshot/' in path and 'review/context/' in str(dst):
   suffix=path.split('snapshot/',1)[1];return match.group(0).replace(target,'https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/'+suffix)
  else:new=DEST/'data/EXTERNAL_ARTIFACTS.md';anchor='';sep=''
  rel=os.path.relpath(new,dst.parent)+(sep+anchor if sep else '')
  if target!=rel:link_edits.append({'document':str(dst.relative_to(DEST)),'old':target,'new':rel})
  return match.group(0).replace(target,rel)
 text=re.sub(r'\]\(([^)]+)\)',fix,text)
 # Reference-style notebook links in the historical critique.
 text=re.sub(r'(?m)^(\[[^\]]+\]:\s*)snapshot/(.+)$',r'\1https://github.com/GabrieleMonte/dark_photon_nl_plasma/blob/791afea404646b6ce4be9aabfbc6479b198e0389/\2',text)
 if 'review/context/' in str(dst):
  guide=os.path.relpath(DEST/'review/context/README.md',dst.parent)
  text=f'> Historical assessment of commit `791afea`; several findings were corrected in `99e5f3b`. Read [the context guide]({guide}) before interpreting these as current defects.\n\n'+text
 if text!=before:dst.write_text(text)
# Inventory heavy data without rehashing >60 GB merely for this transfer.
external=[]
for group in groups:
 for p in (SRC/group).glob('runs/*/attempt*/*.tar'):
  receipt=p.parent/'submission.json';rec=json.loads(receipt.read_text()) if receipt.exists() else {}
  external.append({'source_relative':str(p.relative_to(SRC)),'storage_path':str(p.resolve()).replace('/mnt/htc-cephfs/fuse/root/staging/','/staging/'),'bytes':p.stat().st_size,'sha256':rec.get('input_sha256') if p.name=='input.tar' else None,'availability':'Project-storage access required; not uploaded to GitHub','reason':'Full restart/field/particle or input archive; compact diagnostic tables and selected snapshots are provided separately'})
write(DEST/'data/external_artifacts.json',external)
write(DEST/'data/validation/copy_provenance.json',{'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'source_project':str(PROJECT),'source_file_records':copied,'document_link_rewrites':link_edits,'snapshot_records':snaps,'note':'source_file_records hashes are pre-link-rewrite copy hashes; PACKAGE_MANIFEST.json records final packaged bytes.'})
write(DEST/'data/validation/source_metrics.json',metrics)
write(DEST/'data/validation/source_comparisons.json',comparisons)
print(json.dumps({'completed_histories':len(rows),'controls':len(controls),'optional_snapshots':len(snaps),'copied_source_records':len(copied),'external_archives':len(external),'rewritten_links':len(link_edits)},indent=2))
