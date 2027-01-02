"""Release E seed jobs after GPU/reference and native-restart qualification."""
from pathlib import Path
import datetime,hashlib,json,sys,tarfile,traceback
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for block in iter(lambda:f.read(4194304),b''):h.update(block)
    return h.hexdigest()
def write(p,d):p.write_text(json.dumps(d,indent=2)+'\n')
def verify_prepared(r):
    run=Path(r['run_directory'])
    assert sha(run/'input.tar')==r['input_sha256'],'Prepared archive changed'
    assert sha(run/'submit.sub')==r['submit_sha256'],'Submit description changed'
    assert sha(Path(r['job_directory'])/'submit.sub')==r['submit_sha256'],'Executable submit description changed'
    assert sha(Path(r['job_directory'])/'run.sh')==r['executable_sha256'],'Executable changed'
    return run,json.loads((run/'manifest.json').read_text())
def qualify(record,production,job_return):
    assert int(job_return)==0,'Qualification job failed'
    run,manifest=verify_prepared(record)
    cpu=json.loads((ROOT/'qualification/cpu_checks.json').read_text())
    assert len(cpu)==34 and all(v is True for v in cpu.values())
    controls=json.loads((ROOT/'qualification/control_checks.json').read_text());assert controls['passed']
    local=json.loads((ROOT/'qualification/local_validation.json').read_text());assert local['passed']
    for key,value in local['sha256'].items():
        assert manifest['files']['worker.py' if key=='operations/worker.py' else key]==value,'Local test source differs from pilot'
    archives=list(run.glob('results_*.tar'));assert len(archives)==1
    with tarfile.open(archives[0]) as tf:
        def get(name):
            m=tf.getmember(name);assert m.isfile() and m.size<100_000_000
            return tf.extractfile(m).read()
        result=json.loads(get('qualification.json'));status=json.loads(get('status.json'));runtime=json.loads(get('runtime.json'))
        assert get('exit_code.txt').strip()==b'0'
        assert json.loads(get('manifest.json'))==manifest
        assert result['passed'] and result['native_transport_verified'] and result['native_restore_exact']
        assert result['gpu_grid_N']==512 and result['ppc_per_species']==256 and result['particles_per_species']==67108864
        assert result['transport_bytes']>4294967296 and len(result['transport_sha256'])==64
        audit=json.loads(get('restore_audit.json'))
        assert audit['passed'] and all(audit['checks'].values()) and audit['step_count']==100
        required={k.replace('cpu_','gpu_',1) for k in cpu}
        assert set(result['checks'])==required and all(result['checks'][k] is True for k in required)
        assert status['state']=='COMPLETED_NUMERICAL_TRAJECTORY' and status['resumes']==1
        assert status['step_count']==300 and status['rows']==30
        assert abs(status['state_t']-30.)<1e-8 and abs(status['last_diagnostic_t']-29.)<1e-8
        assert status['max_energy_decomposition_defect']<1e-10
        assert tf.getmember('restart.npz').size>4294967296
        collected=run/'results';collected.mkdir(exist_ok=True)
        for name in ('qualification.json','status.json','runtime.json','manifest.json','config.json','exit_code.txt','pilot_preflight.json','restore_audit.json'):
            (collected/name).write_bytes(get(name))
    for r in production:
        _,m=verify_prepared(r)
        assert all(m['files'][k]==v for k,v in manifest['files'].items() if k!='config.json')
        assert r['executable_sha256']==record['executable_sha256']
    job=record['scheduler_id'];log=Path(record['job_directory'])/(job+'.log');stdout=Path(record['job_directory'])/(job+'.out')
    assert log.read_text().count('Finished transferring output files')>=2,'Checkpoint and final transfers missing'
    assert 'RESUME qualification step=100 grids=preserved audit=passed' in stdout.read_text(),'Native relaunch evidence missing'
    return {'passed':True,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'qualification_job':job,'qualification_archive':str(archives[0]),'qualification_input_sha256':record['input_sha256'],
        'adapter_sha256':manifest['files']['software/run_e.py'],'source_commit':manifest['source_commit'],
        'runtime':runtime,'checks':result,'production_inputs':{r['case']:r['input_sha256'] for r in production},
        'limitation':'Functional GPU/reference/restart qualification only. Atomic deposition prevents long-trajectory bitwise reproducibility. Seed/energy/tail review is pending; optional E4 convergence is not in this workflow.'}
def main():
    workflow=json.loads((ROOT/'planning/workflow.json').read_text())
    if sys.argv[1]=='await':
        record=workflow['qualification'];run=Path(record['run_directory']);log=Path(record['job_directory'])/(record['scheduler_id']+'.log')
        if log.exists():
            events=log.read_text()
            assert 'Job was held' not in events and 'Job was aborted' not in events,'Pilot held/removed; inspect logs'
            if 'Normal termination (return value 0)' not in events:return 75
        else:return 75
        archives=list(run.glob('results_*.tar'))
        if not archives:return 75
        try:
            with tarfile.open(archives[0]) as tf:tf.getmembers()
        except (tarfile.ReadError,EOFError):return 75
        release=qualify(record,workflow['production'],0);write(ROOT/'qualification/RELEASE.json',release)
        print('QUALIFICATION PASSED; releasing the three E1/E2/E3 seed jobs',flush=True)
    elif sys.argv[1]=='pre':
        release=json.loads((ROOT/'qualification/RELEASE.json').read_text());case=sys.argv[2]
        r=next(r for r in workflow['production'] if r['case']==case);verify_prepared(r)
        assert release['passed'] and release['production_inputs'][case]==r['input_sha256']
        write(Path(r['run_directory'])/'gate.json',{'passed':True,'qualification_job':release['qualification_job'],'input_sha256':r['input_sha256']})
    else:raise ValueError('Use await or pre <case>')
    return 0
if __name__=='__main__':
    try:sys.exit(main())
    except Exception:
        error=traceback.format_exc();(ROOT/'qualification/GATE_FAILURE.txt').write_text(error);print(error,file=sys.stderr);sys.exit(1)
