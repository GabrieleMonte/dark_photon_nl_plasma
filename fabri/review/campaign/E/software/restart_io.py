"""Stream native NPZ members into an atomic restart without buffering particle arrays."""
from pathlib import Path
import os,zipfile,shutil
import numpy as np

def pack(path,state,part,extra):
    path=Path(path);tmp=path.with_name(path.name+'.tmp')
    with zipfile.ZipFile(tmp,'w',allowZip64=True) as out:
        for prefix,source in (('state_',state),('part_',part)):
            with zipfile.ZipFile(source) as src:
                for info in src.infolist():
                    assert '/' not in info.filename and info.filename.endswith('.npy')
                    with src.open(info) as a,out.open(prefix+info.filename,'w',force_zip64=True) as b:
                        shutil.copyfileobj(a,b,8*1024**2)
        for key,value in extra.items():
            assert '/' not in key
            with out.open(key+'.npy','w',force_zip64=True) as f:np.lib.format.write_array(f,np.asarray(value),allow_pickle=False)
    os.replace(tmp,path)

def restore_pair(path,state,part):
    with zipfile.ZipFile(path) as src:
        for prefix,target in (('state_',Path(state)),('part_',Path(part))):
            tmp=target.with_name(target.name+'.tmp')
            with zipfile.ZipFile(tmp,'w',allowZip64=True) as out:
                for info in src.infolist():
                    if not info.filename.startswith(prefix):continue
                    name=info.filename[len(prefix):];assert '/' not in name and name.endswith('.npy')
                    with src.open(info) as a,out.open(name,'w',force_zip64=True) as b:
                        shutil.copyfileobj(a,b,8*1024**2)
            os.replace(tmp,target)
