"""DAG gate: inspect returned qualification evidence before releasing any long A job."""
from pathlib import Path
import datetime,hashlib,json,sys,tarfile,traceback
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(4194304),b''):h.update(b)
    return h.hexdigest()
def write(p,d):p.write_text(json.dumps(d,indent=2)+'\n')
def verify_prepared(record):
    run=Path(record['run_directory'])
    assert sha(run/'input.tar')==record['input_sha256'],'Prepared input archive changed'
    assert sha(run/'submit.sub')==record['submit_sha256'],'Prepared submit description changed'
    assert sha(Path(record['job_directory'])/'submit.sub')==record['submit_sha256'],'Executable submit description changed'
    assert sha(Path(record['job_directory'])/'run.sh')==record['executable_sha256'],'Executable changed'
    return run,json.loads((run/'manifest.json').read_text())
def qualify(record,production,job_return):
    assert int(job_return)==0,'Qualification job did not exit successfully'
    run,manifest=verify_prepared(record)
    for checkfile in ('cpu_checks.json','envelope_checks.json'):
        checks=json.loads((ROOT/'qualification'/checkfile).read_text())
        assert checks and all(v is True for v in checks.values()),checkfile
    archives=list(run.glob('results_*.tar'));assert len(archives)==1,archives
    with tarfile.open(archives[0]) as tf:
        def get(name):
            m=tf.getmember(name);assert m.isfile() and m.size<10_000_000
            return tf.extractfile(m).read()
        result=json.loads(get('qualification.json'))
        status=json.loads(get('status.json'))
        runtime=json.loads(get('runtime.json'))
        assert get('exit_code.txt').strip()==b'0'
        assert json.loads(get('manifest.json'))==manifest,'Returned input manifest differs'
        assert result['passed'] and result['native_restart_reference_exact']
        required={f'gpu_{f}_{k}' for f in ('A1','A2') for k in ('reference_table_exact','reference_fields_exact','reference_snapshots_exact','restart_fields_exact','restart_history_snapshots_exact','wrong_config_rejected','envelope_values')}
        assert required<=set(result['checks']) and all(result['checks'][k] is True for k in required)
        assert status['state']=='COMPLETED_NUMERICAL_TRAJECTORY' and status['resumes']==1
        assert status['t_final']==600.0 and status['rows']==60
        assert tf.getmember('restart.npz').size>4_000_000
        collected=run/'results';collected.mkdir(exist_ok=True)
        for name in ('qualification.json','status.json','runtime.json','manifest.json','config.json','exit_code.txt','pilot_preflight.json'):
            (collected/name).write_bytes(get(name))
    # All production physics/runtime code must match the artifact that actually passed.
    common=['software/run_a.py','software/qualify_a.py','worker.py','vendor_bundle.tar.gz',
            'software/reference/python/zakharov.py','software/reference/python/run_zakharov.py']
    for r in production:
        _,m=verify_prepared(r)
        assert all(m['files'][k]==manifest['files'][k] for k in common)
        assert r['executable_sha256']==record['executable_sha256']
    job='.'.join(archives[0].stem.removeprefix('results_').split('_'))
    log=Path(record['job_directory'])/(job+'.log')
    # Native exit-code checkpoints use file-transfer events, not the legacy 003 event.
    stdout=Path(record['job_directory'])/(job+'.out')
    assert log.exists() and log.read_text().count('Finished transferring output files')>=2,'Checkpoint and final transfers not recorded'
    assert stdout.exists() and 'RESUME qualification t=200.0 chunk=1' in stdout.read_text(),'Native relaunch did not resume the forced checkpoint'
    return {'passed':True,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'qualification_job':job,'qualification_archive':str(archives[0]),
        'qualification_input_sha256':record['input_sha256'],
        'adapter_sha256':manifest['files']['software/run_a.py'],
        'source_commit':manifest['source_commit'],'runtime':runtime,'checks':result,
        'production_inputs':{r['case']:r['input_sha256'] for r in production},
        'limitation':'Runtime/reference/restart qualification only; production scientific acceptance remains pending.'}
def main():
    workflow=json.loads((ROOT/'planning/workflow.json').read_text())
    if sys.argv[1] in ('post','await'):
        if sys.argv[1]=='await':
            record=workflow['qualification'];run=Path(record['run_directory'])
            log=Path(record['job_directory'])/(record['scheduler_id']+'.log')
            if log.exists():
                events=log.read_text()
                assert 'Job was held' not in events and 'Job was aborted' not in events,'Qualification was held/removed; inspect its logs'
            if not log.exists() or 'Normal termination (return value 0)' not in log.read_text():return 75
            archives=list(run.glob('results_*.tar'))
            if not archives:return 75
            try:
                with tarfile.open(archives[0]) as tf:tf.getmembers()
            except (tarfile.ReadError,EOFError):return 75
        release=qualify(workflow['qualification'],workflow['production'],sys.argv[2] if sys.argv[1]=='post' else '0')
        write(ROOT/'qualification/RELEASE.json',release)
        print('QUALIFICATION PASSED; releasing five A1/A2 jobs',flush=True)
    elif sys.argv[1]=='pre':
        release=json.loads((ROOT/'qualification/RELEASE.json').read_text())
        case=sys.argv[2];r=next(r for r in workflow['production'] if r['case']==case)
        verify_prepared(r)
        assert release['passed'] and release['production_inputs'][case]==r['input_sha256']
        write(Path(r['run_directory'])/'gate.json',{'passed':True,'qualification_job':release['qualification_job'],'input_sha256':r['input_sha256']})
    else:raise ValueError('Use post <job_return> or pre <case>')
    return 0
if __name__=='__main__':
    try:sys.exit(main())
    except Exception:
        error=traceback.format_exc()
        (ROOT/'qualification/GATE_FAILURE.txt').write_text(error)
        print(error,file=sys.stderr);sys.exit(1)
