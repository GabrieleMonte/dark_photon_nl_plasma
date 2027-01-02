"""Independent raw-array audit of the added evidence; no plasma evolutions.

Gab's helpers are called only after independent quantities have been calculated,
to compare the public analysis interface with the raw files.
"""
from pathlib import Path
import csv, hashlib, json, re, sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'snapshot'; OUT=ROOT/'evidence'; PROJECT=ROOT.parents[3]
OLD=PROJECT/'Full_Pipeline/Dec_27/Review_of_Existing/01_Gab_Repository/snapshot'
sys.path.insert(0,str(SRC/'python'))
import analysis as an
import prerecomb_estimates as pe

def save(name, obj):
    (OUT/name).write_text(json.dumps(obj,indent=2,default=lambda x:x.tolist()))

def scalar(d,k,default=None):
    for name in (k,'par_'+k):
        if name in d:return float(d[name])
    return default

manifest=list(csv.DictReader((SRC/'data/manifest.csv').open()))
unchanged={}
for name in ('python/zakharov.py','python/espic.py','python/run_zakharov.py',
             'python/run_espic.py','data/manifest.csv'):
    if (OLD/name).exists() and (SRC/name).exists():
        unchanged[name]=dict(identical=(OLD/name).read_bytes()==(SRC/name).read_bytes(),
            sha256=hashlib.sha256((SRC/name).read_bytes()).hexdigest())
tables_unchanged=[r['label'] for r in manifest if (OLD/'data'/r['file']).read_bytes()==(SRC/'data'/r['file']).read_bytes()]
save('unchanged_core.json',dict(files=unchanged,production_tables_identical=tables_unchanged))

# Audit every added time series once by content. Copies in verification/ and review/
# are not independent experiments.
retrieval=json.loads((OUT/'lfs_retrieval.json').read_text())['objects']
series=[]; extras=[]
for obj in retrieval:
    paths=[p for p in obj['paths'] if p.startswith(('review/','data/verification/')) and p.endswith('.npz')]
    if not paths:continue
    with np.load(SRC/paths[0],allow_pickle=True) as f:d={k:f[k] for k in f.files}
    if 't' not in d:extras.append(dict(paths=paths,keys=list(d)));continue
    t=d['t']; n=len(t)
    arrays={k:v for k,v in d.items() if np.issubdtype(v.dtype,np.number) and v.ndim>0}
    nonfinite_settings={k:str(v) for k,v in d.items() if np.issubdtype(v.dtype,np.number) and v.ndim==0 and not np.isfinite(v)}
    r=dict(paths=paths,sha256=obj['sha256'],rows=n,t0=float(t[0]),t1=float(t[-1]),
        strict_time=bool(np.all(np.diff(t)>0)),finite=all(bool(np.isfinite(v).all()) for v in arrays.values()),nonfinite_settings=nonfinite_settings)
    if 'Q_in' in d:
        q=float(d['Q_in'][-1]);rate=scalar(d,'wdot');e=scalar(d,'E_DP')
        if 'check_1d_window_seed0' in paths[0]:rate,e=1e-8,1e-4
        if rate and e:
            qlin=np.pi*e**2/(2*abs(rate));r.update(Q_lin=qlin,f=q/qlin,
                Q_lin_stored=scalar(d,'Q_lin'),E_DP=e,wdot=rate)
        if 'budget_err' in d:r['budget_end_over_Q']=float(d['budget_err'][-1]/q)
        if all(k in d for k in ('Q_loss','W0','Ws','budget_err')):
            r['loss_over_input']=float(d['Q_loss'][-1]/q)
            r['budget_identity_span']=float(np.ptp(d['W0']+d['Ws']-d['Q_in']+d['Q_loss']-d['budget_err']))
        if 'theta' in d:r['theta_peak']=float(d['theta'].max())
        r['last_tenth_work_over_Q']=float((q-np.interp(t[0]+.9*(t[-1]-t[0]),t,d['Q_in']))/q)
    series.append(r)
save('all_new_series.json',dict(series=series,other_npz=extras))
print('New unique time series',len(series),'finite/monotone',sum(r['finite'] and r['strict_time'] for r in series),flush=True)

sweeps=[]
for label in list(an.EXT1D_RUNS)+list(an.GPU_RUNS):
    if label in an.EXT1D_RUNS:
        name,prod,variant=an.EXT1D_RUNS[label]
        with np.load(SRC/'data/verification'/name) as z:d=dict(z)
        rate=scalar(d,'wdot',1e-8);tc=scalar(d,'t_cross',4e5);e=scalar(d,'E_DP',1e-4)
    else:
        prod=an.GPU_RUNS[label]
        with np.load(SRC/'data/verification'/f'{label}.npz') as z:d=dict(z)
        rate=scalar(d,'wdot');tc=scalar(d,'t_cross');e=scalar(d,'E_DP')
    qlin=np.pi*e*e/(2*abs(rate));x=abs(rate)*(d['t']-tc)
    r=dict(label=label,wdot=rate,f_final=float(d['Q_in'][-1]/qlin),
        loss_final=float(d['Q_loss'][-1]/qlin),budget_over_Q=float(d['budget_err'][-1]/d['Q_in'][-1]),
        end_delta=float(x[-1]),nu_rms_max=float(d['nu_rms'].max()),
        last_detuning_0p003_work=float((d['Q_in'][-1]-np.interp(x[-1]-.003,x,d['Q_in']))/qlin))
    r['last_detuning_0p001_work']=float((d['Q_in'][-1]-np.interp(x[-1]-.001,x,d['Q_in']))/qlin)
    if not label.startswith('cont-'):
        r['f_at_old_0p004']=float(np.interp(.004,x,d['Q_in'])/qlin)
    if prod:
        entry=next(row for row in manifest if row['label']==prod)
        with np.load(SRC/'data'/entry['file']) as z:p=dict(z)
        pars={k:float(v) for k,v in re.findall(r'(\S+)=([^\s]+)',str(p['header']).splitlines()[0])}
        r['production']=prod;r['f_old']=float(p['Q_in'][-1]/qlin)
        if label.startswith('cont-'):
            r['join_gap']=float(d['t'][0]-p['t'][-1])
            r['join_dQ_over_Qlin']=float((d['Q_in'][0]-p['Q_in'][-1])/qlin)
            r['parameter_matches']={k:bool(np.isclose(scalar(d,k),pars[k],rtol=1e-9,atol=1e-16))
                for k in ('E_DP','wdot','N','L','dt','seed','t_cross')}
        else:
            common,ip,ic=np.intersect1d(p['t'],d['t'],return_indices=True)
            r['common_prefix_rows']=len(common)
            r['max_prefix_error_f']=float(np.max(np.abs(d['Q_in'][ic]-p['Q_in'][ip]))/qlin)
    loaded=an.load_verification(label)
    r['helper_f_difference']=float(loaded['Q_in'][-1]/loaded['Q_lin']-r['f_final'])
    sweeps.append(r)
save('extended_sweeps.json',sweeps)
for r in sweeps:print(r['label'],round(r['f_final'],6),round(r['loss_final'],6),flush=True)

# Reconstruct the hold profile, including the old scan's positive wing.
with np.load(SRC/'data/detune'/an.DETUNE_FILES[2],allow_pickle=True) as z:
    scan=z['results'].item();zr=float(z['zeta_ref']) if 'zeta_ref' in z else 6.9e-4
holds=[]
for path in sorted((SRC/'review/out').glob('rhold_*.npz'))+sorted((SRC/'review/out').glob('hold_*.npz'))+sorted((SRC/'review/out').glob('long_*.npz')):
    with np.load(path) as z:d=dict(z)
    t,P,Ws=d['t'],d['P_in'],d['Ws'];ts=float(d.get('t_ramp',0))
    late=ts+.5*(t[-1]-ts); lit=np.flatnonzero((t>ts)&(Ws>1e-3))
    if len(lit):late=max(late,t[lit[0]]+6e4)
    keep=t>late; blocks=np.array([v.mean() for v in np.array_split(P[keep],an.N_BLOCKS)])
    r=dict(file=path.name,x=float(d.get('x_hold',d.get('x'))),t_end=float(t[-1]),
        average_start=float(late),n_late=int(keep.sum()),P=float(P[keep].mean()),
        P_err=float(blocks.std(ddof=1)/np.sqrt(len(blocks))),Ws_end=float(Ws[-1]),
        ignited=bool(Ws[-1]>1e-7),
        last_quarter_P=float(P[t>ts+.75*(t[-1]-ts)].mean()),
        previous_quarter_P=float(P[(t>ts+.5*(t[-1]-ts))&(t<=ts+.75*(t[-1]-ts))].mean()))
    holds.append(r)
points={float(x):(v['P'],v['P_err']) for (branch,x),v in scan.items() if branch=='hot' and x>=0}
for r in holds:
    if r['file'].startswith('long_hot_x+') and r['x'] in (.5,1):points[r['x']]=(r['P'],r['P_err'])
zr_entry=next(row for row in manifest if row['label']=='Zlong')
with np.load(SRC/'data'/zr_entry['file']) as z:d=dict(z)
late=d['t']>.5*d['t'][-1];blocks=np.array([v.mean() for v in np.array_split(d['P_in'][late],an.N_BLOCKS)])
points[0.]=(float(d['P_in'][late].mean()),float(blocks.std(ddof=1)/np.sqrt(an.N_BLOCKS)))
selected=[r for r in holds if r['file'].startswith('rhold_') and 'L512' in r['file'] and r['x']>-.685 and r['ignited']]
for r in selected:points[r['x']]=(r['P'],r['P_err'])
first=min(selected,key=lambda r:r['x']);points[-.685]=(first['P'],first['P_err'])
x=np.array(sorted(points));p=np.array([points[v][0] for v in x]);err=np.array([points[v][1] for v in x])
w=np.zeros(len(x));w[:-1]+=np.diff(x)/2;w[1:]+=np.diff(x)/2;w*=zr/(np.pi*1e-8/2)
result=dict(holds=holds,x=x,P=p,P_err=err,f=float(w@p),f_err=float(np.linalg.norm(w*err)),
    wing_variance_fraction=float(np.sum((w[x>=1.5]*err[x>=1.5])**2)/np.sum((w*err)**2)),
    f_without_wings=float(np.sum(w[x<1.5]*p[x<1.5])),helper=an.adiabatic_f_infinity())
# The threshold value copies a hold's estimate: these errors are correlated, not independent.
wc=w.copy();i0=np.where(x==-.685)[0][0];i1=np.where(x==first['x'])[0][0]
wc[i1]+=wc[i0];wc[i0]=0
result['error_with_duplicate_threshold_covariance']=float(np.linalg.norm(wc*err))
save('holds_profile.json',result)
print('Holds profile',result['f'],result['f_err'],'wing variance',result['wing_variance_fraction'],flush=True)

quiet=[]
for (branch,xx),v in scan.items():
    if v['nu_max']>=1e-3 or xx==0:continue
    delta=xx*zr;T=3e4
    beat=1e-8*(np.cos(delta*T/2)-np.cos(delta*T))/(delta*delta*T)
    quiet.append(dict(branch=branch,x=xx,P=v['P'],linear_finite_window_mean=float(beat),
                      difference=float(v['P']-beat)))
save('quiet_scan_beats.json',quiet)

h_exact=100000/3.0856775814913673e22*pe.h
save('hubble_fix.json',dict(H0=pe.H0,unit_conversion=h_exact,relative_error=pe.H0/h_exact-1,
    old_value=2.13e-18*pe.h,ratio_new_old=pe.H0/(2.13e-18*pe.h),
    constant_f_epsilon_change=(pe.H0/(2.13e-18*pe.h))**.5))
print('H0 relative to exact conversion',pe.H0/h_exact-1,flush=True)
