"""Download and verify the pinned LFS checkpoint; no simulation code is imported."""
from pathlib import Path
import hashlib, json, urllib.request, time, zipfile, struct, ast
root=Path(__file__).resolve().parents[1]
name="zak3d_Edp1e-04_N256_L512_nus0.5_wdot0e+00_seed1_v0.ckpt.npz"
commit="9c3a9d74f89d0279cc0a0af579c471273cdcf4fc"
expected="c17d25c51cf7a339c1e61230e94f6a594c60eaed29832d258a632361c3a0eb8a"
size=1342179026
url="https://media.githubusercontent.com/media/GabrieleMonte/dark_photon_nl_plasma/"+commit+"/next_runs/checkpoints/"+name
out=root/"inputs"/"checkpoints"/name
part=out.with_suffix(out.suffix+".partial")
start=time.time()
if not out.exists():
    h=hashlib.sha256(); n=0; next_report=100*1024**2
    with urllib.request.urlopen(url,timeout=60) as response, part.open("wb") as dst:
        while True:
            block=response.read(4*1024**2)
            if not block: break
            dst.write(block); h.update(block); n+=len(block)
            if n>=next_report:
                print("Downloaded",n,"of",size,"bytes",flush=True); next_report+=100*1024**2
    assert n==size,(n,size)
    assert h.hexdigest()==expected,"Checkpoint hash mismatch"
    part.rename(out)
else:
    h=hashlib.sha256(); n=0
    with out.open("rb") as inp:
        for block in iter(lambda:inp.read(4*1024**2),b""):
            h.update(block); n+=len(block)
    assert n==size and h.hexdigest()==expected,"Existing file does not match"
headers={}; scalars={}
with zipfile.ZipFile(out) as z:
    for name in z.namelist():
        with z.open(name) as f:
            assert f.read(6)==b"\x93NUMPY"
            version=tuple(f.read(2)); k=2 if version==(1,0) else 4
            length=int.from_bytes(f.read(k),"little")
            header=ast.literal_eval(f.read(length).decode("latin1").strip()); headers[name]=header
            if header["shape"]==() and header["descr"] in ("<f8", "=f8"):
                scalars[name]=struct.unpack("<d",f.read(8))[0]
assert headers["E_hat.npy"]["shape"]==(3,256,256,256)
assert headers["nu_hat.npy"]["shape"]==(256,256,256)
assert headers["u_hat.npy"]["shape"]==(256,256,256)
assert abs(scalars["t.npy"]-300000)<1e-6
record={"repository_commit":commit,"source_url":url,"local_path":str(out.resolve()),"bytes":n,"sha256":h.hexdigest(),"verified":True,"npy_headers":headers,"scalar_values":scalars,"elapsed_seconds":time.time()-start,"scope":"Downloaded and checked bytes/hash/NPY metadata; not loaded into a solver or evolved"}
(root/"inputs"/"Z3LONG_VERIFICATION.json").write_text(json.dumps(record,indent=2)+"\n")
print(json.dumps(record,indent=2),flush=True)
