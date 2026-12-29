"""Replay the 44-file historical packaging test from research/R with astra Python -B.
Resolve the local LFS pointer in the isolated copy and keep the folder. The two programs executed there are unchanged.
"""
import os,hashlib,tempfile,subprocess,sys,shutil
from pathlib import Path
root=Path("..").resolve()
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
earlier=(root/"synthesis/logs/isolated.log").read_text().splitlines()
for row in earlier[2:5]:
    h,filename=row.split()
    p=root/"synthesis"/filename
    assert digest(p)==h and not p.is_symlink()
    print(h,filename,flush=True)
dest=Path("verification/core/iterations")/os.getenv("BAP1_SMALL","synthesis_archive")
dest.mkdir(parents=True,exist_ok=False)
scratch=Path(tempfile.mkdtemp(prefix="synthesis_44_",dir=os.environ["TMPDIR"]))
assert shutil.disk_usage(scratch).free>50*1024**3
print(scratch,flush=True)
original=(root/"synthesis/code/isolated.py").read_text()
assert original.count("with tempfile.TemporaryDirectory(")==1
source=original.replace("ROOT=Path(__file__).resolve().parents[2]",f"ROOT=Path({str(root)!r})")
source=source.replace("with tempfile.TemporaryDirectory(dir=os.environ['TMPDIR']) as work:",
                      "with __import__('contextlib').nullcontext(os.environ['TMPDIR']) as work:")
# Resolve the one LFS-backed item locally. No checkout, filters or network.
relative="investigations/discordance/results/regional.parquet"
regional=root/relative
if regional.stat().st_size<256:
    lines=regional.read_text().splitlines()
    key=lines[1].removeprefix("oid sha256:")
    assert len(key)==64 and key in (root/"synthesis/data/verify.sha256").read_text()
    blob=root/".git/lfs/objects"/key[:2]/key[2:4]/key
    assert blob.stat().st_size==int(lines[2].split()[1]) and digest(blob)==key
    print("Restored from the verified local object",relative,key)
    source=source.replace("shutil.copyfile(p,base/name)",f"shutil.copyfile(Path({str(blob)!r}) if name=={relative!r} else p,base/name)")
script=scratch/"isolated.py"
script.write_text(source)
env=dict(os.environ,TMPDIR=str(scratch))
subprocess.run([sys.executable,"-B","-u",str(script)],env=env,check=True)
for f in (scratch/"download/synthesis/figures").iterdir():
    assert digest(f)==digest(root/"synthesis/figures"/f.name)
    shutil.copyfile(f,dest/f.name)
shutil.copyfile(scratch/"download/synthesis/data/position.tsv",dest/"position_altered.tsv")
print("The rejected label swap stays separate from the verified figure sources.",flush=True)
