from pathlib import Path
import sys,json,numpy as np
sys.path.insert(0,'/work/software/reference/python')
from zakharov import DrivenZakharov
checks={}
for t in (0.,12500.,25000.,50000.,60000.):
 env=0. if t==0 else np.sin(.5*np.pi*t/50000.)**2 if t<50000 else 1.
 a=DrivenZakharov(2,16,32.,1e-4,T_on=50000.,use_gpu=False)
 b=DrivenZakharov(2,16,32.,1e-4*env,use_gpu=False)
 for m in (a,b):m.t=t;m.E_hat[0,0,0]=.01+.02j
 da=a._rhs(a.E_hat,a.nu_hat,a.u_hat,t);db=b._rhs(b.E_hat,b.nu_hat,b.u_hat,t)
 checks[str(t)+'_force']=all(np.allclose(x,y,rtol=1e-14,atol=1e-18) for x,y in zip(da,db))
 checks[str(t)+'_work']=bool(np.allclose(a._powers(),b._powers(),rtol=1e-14,atol=1e-18))
assert all(checks.values()),checks
Path('/work/qualification/envelope_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
print('All 10 envelope forcing/work comparisons passed')
