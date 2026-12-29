"""Repeat the two secondary control sets that were implemented but have no archived
summary tables. Read only original public intermediates. Write only private
replay copies and the identified comparison tables under research/R.
"""
from pathlib import Path
import tempfile, os, sys, shutil, hashlib
import subprocess
src = Path("../reviews/gu_critique").resolve()
dest = Path("verification/external/54st_replay")
dest.mkdir(exist_ok=True)
tmp = Path(tempfile.mkdtemp(prefix="gu_controls_",dir=os.environ["TMPDIR"]))
env = dict(os.environ,WORK=os.environ.get("BAP1_WORK","/data2/codex/work"),
           RESEARCH=str(Path("..").resolve()),REPOS=os.environ.get("BAP1_REPOS","/data2/codex/repos"),
           PYTHONPATH=str(Path("../code/core").resolve()),PYTHONDONTWRITEBYTECODE="1")
for f in ("collect.py","transfer.py","within.py","mouse.tsv.gz"):
    shutil.copyfile(src/f,tmp/f)
    print(f,hashlib.sha256((tmp/f).read_bytes()).hexdigest(),flush=True)
# Each script derives HERE from its own new copy's directory.
for tag in ("late","final"):
    for command in (["transfer.py",tag,"--strand"],["within.py",tag]):
        print(sys.executable,command,flush=True)
        subprocess.run([sys.executable,"-B",*command],check=True,env=env,cwd=tmp)
    products=list(tmp.glob("*_"+tag+".tsv*"))
    assert len(products)==6
    for f in products:
        shutil.copyfile(f,dest/f.name)
