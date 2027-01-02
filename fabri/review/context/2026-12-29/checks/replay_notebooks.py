"""Execute notebook analysis cells; suppress rendering only. Preserve source snapshot."""
import os,sys,json,traceback,time,contextlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]; src=root/'snapshot';out=root/'evidence'
os.environ['MPLBACKEND']='Agg';os.environ['MPLCONFIGDIR']=str(root/'runtime/mplconfig')
try:import tomllib
except ImportError:
 import pip._vendor.tomli as tomli
 import types
 # This bundled old tomli expects text; standard tomllib.load expects binary.
 # Adapt the review's Python 3.9 runtime without changing the repository.
 def load_binary(fp, **kwargs):
  data=fp.read()
  return tomli.loads(data.decode('utf-8') if isinstance(data,bytes) else data, **kwargs)
 sys.modules['tomllib']=types.SimpleNamespace(load=load_binary,loads=tomli.loads)
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
import IPython.display
IPython.display.display=lambda *args,**kwargs: [print(getattr(a,'data',str(a))) for a in args if not isinstance(getattr(a,'data',None),bytes)]
sys.path.insert(0,str(src/'python'))
import plotting as pl
pl.save_fig=lambda *a,**kw:None
for name in ('savefig','tight_layout'):
 setattr(Figure,name,lambda *a,**kw:None)
plt.show=lambda *a,**kw:None;plt.tight_layout=lambda *a,**kw:None
os.chdir(src/'notebooks'); summary=[]
selected=set(sys.argv[1:])
if selected and (out/'notebook_execution.json').exists():
 summary=[r for r in json.loads((out/'notebook_execution.json').read_text()) if r['notebook'] not in selected]
for path in sorted(Path('.').glob('*.ipynb')):
 if selected and path.name not in selected:continue
 b=json.loads(path.read_text());g={'__name__':'__main__'};start=time.time(); errors=[];count=0
 with (out/(path.stem+'_replayed.txt')).open('w') as log,contextlib.redirect_stdout(log),contextlib.redirect_stderr(log):
  for i,c in enumerate(b['cells']):
   if c['cell_type']!='code':continue
   code=''.join(c['source'])
   # Only PDF-to-PNG rendering is omitted; retain the numerical ramp calculation.
   if 'with tempfile.TemporaryDirectory()' in code:code=code.split('with tempfile.TemporaryDirectory()')[0]
   print('\nCELL',i,flush=True)
   try:exec(compile(code,str(path)+':cell'+str(i),'exec'),g);count+=1
   except Exception:
    errors.append({'cell':i,'traceback':traceback.format_exc()});print(traceback.format_exc());break
   plt.close('all')
 summary.append({'notebook':path.name,'executed_cells':count,'errors':errors,'seconds':time.time()-start})
 (out/'notebook_execution.json').write_text(json.dumps(summary,indent=2))
 print(path.name,count,'cells',len(errors),'errors',round(time.time()-start,1),'seconds',flush=True)
