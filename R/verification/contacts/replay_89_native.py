# verification/contacts/replay_89_native.py
# From research/R with astra Python -B and TMPDIR set to private scratch.
# Replay the archived version in isolation and retain its memberships and
# pre-export values. The R calculation reads none of these reference files.
import contextlib
import gzip
import hashlib
import io
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
import scipy

root = Path.cwd().parent
old = root / "investigations/kinetics"
dest = Path("verification/contacts/iterations/89") / os.getenv("BAP1_KINETIC_REPLAY", "first")
dest.mkdir(parents=True, exist_ok=False)
dest = dest.resolve()
isolated = Path(tempfile.mkdtemp(prefix="kinetic_", dir=os.environ["TMPDIR"]))
scratch = isolated / "kinetics"
scratch.mkdir()
(scratch / "results").mkdir()
print("Versions", platform.python_version(), np.__version__, pd.__version__, scipy.__version__)
print("private replay", scratch, "comparison files", dest)
os.environ.update(RESEARCH=str(root),REPOS=str(root.parent / "repos"),WORK=str(root.parent / "work"),
                  MPLBACKEND="Agg")
sys.path[:0] = [str(scratch), str(root / "code/core"), str(root / "investigations/acquisition")]
sys.dont_write_bytecode = True

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

for path in sorted(old.glob("*.py")):
    print("source", path.name, sha(path))
    target = scratch / path.name
    shutil.copyfile(path, target)
    assert sha(path)==sha(target)

# Only the imports and relative input paths change. Each writer checks its
# destination. Path(__file__) now resolves under dedicated temporary storage.
groups = scratch / "groups.py"
base = groups.read_text()
base = base.replace("sys.path.insert(0,str(BASE.parent/'acquisition'))",
                    "sys.path.insert(0,str(R/'investigations/acquisition'))")
base = base.replace("expected=read(BASE.parent/", "expected=read(R/'investigations'/")
groups.write_text(base)
import common
previous_write = common.write

def retain(df,path,**kwargs):
    if path.parent.resolve() != (scratch / "results").resolve():
        raise ValueError(f"Unexpected output {path}")
    previous_write(df, path, **kwargs)
    previous_write(df, dest / path.name, float_format="%.17g")

common.write = retain
import flows, validate, groups, evaluate, heldout, circulation, example
for mod in (flows, validate, groups, evaluate, heldout, circulation, example):
    assert Path(mod.__file__).parent == scratch
for name in ("tiles","trajectory","reach","midpoints","readouts","common","pilot","graphics"):
    path = Path(sys.modules[name].__file__)
    print("dependency", path.relative_to(root), sha(path))
assert groups.OUTPUT.resolve() == scratch / "results"
assert circulation.OUT.resolve() == scratch / "results"
assert example.OUT.resolve() == scratch / "results"
preview = io.StringIO()
with contextlib.redirect_stdout(preview):
    validate.check()
print(preview.getvalue())
archived = (root/"logs/kinetics_validation.log").read_text()
assert preview.getvalue() in archived

# The original assertion was on a triangular matrix exponential at t=5.
# Its archived source predates validate.py. Recreate that operation only,
# preserve its diagnostic and check every displayed mismatched component.
before = (scratch / "flows.py").read_text()
before = before.replace("from scipy.integrate import solve_ivp","from scipy.linalg import expm")
start = before.index("        if t>0:")
stop = before.index("        z=self.predict(start,t)")
before = before[:start]+"        v=expm(matrix*t)@start[seq]\n"+before[stop:]
test_script = isolated / "initial_diagnostic.py"
test_script.write_text(before)
rerun = subprocess.run([sys.executable, "-B", str(test_script)], capture_output=True, text=True)
assert rerun.returncode == 1
assert "line 61, in matrix_check" in rerun.stderr
report = rerun.stderr.split("AssertionError: ")[1]
assert report in (root/"logs/kinetics_algebra.log").read_text()
(dest / "earlier_failure.txt").write_text(rerun.stderr)
print("Earlier arithmetic failure recovered",sha(test_script))
rng = np.random.default_rng(600381)
cases=[]
for kind in flows.ORDER:
    for case in range(1,121):
        x=rng.dirichlet([3.,4.,1.5])*100
        a,b=np.exp(rng.uniform(-3.,2.,2))
        t=rng.uniform(.02,1.8)
        y=flows.Path(kind,a,b).predict(x,t)
        cases.append([kind,case,*x,a,b,t,*y])
previous_write(pd.DataFrame(cases,columns=["kind","case","U","M","H","a","b","t","U_end","M_end","H_end"]),
               dest/"draws.tsv",float_format="%.17g")
masks = []
original_masks = groups.masks
def census(table,early,late):
    for direction,selection,loc in original_masks(table,early,late):
        values = table.start.to_numpy()[np.flatnonzero(loc)].astype("<i8")
        masks.append([table.chrom.iloc[0],early,late,direction,selection,len(values),
                      hashlib.sha256(values.tobytes()).hexdigest()])
        yield direction,selection,loc
groups.masks = census
groups.verify(groups.collect())
previous_write(pd.DataFrame(masks, columns=["chrom","early","late","direction","selection","n","sha256"]),
               dest/"all_selections.tsv")
# Expose original floating point calibration, uncorrected input and corrected
# per-pool states, including the 19 chromosome omissions for both allocations.
states=[]
for version,matrices in groups.transitions():
    for ix,m in enumerate(matrices):
        for row,src in zip(m,["M","H","U"]):
            states.append([version,ix,src,*row])
previous_write(pd.DataFrame(states,columns=["version","offset","source","M","H","U"]),
               dest/"matrices.tsv",float_format="%.17g")
obs = common.read(groups.OUTPUT / "composition_chrom.tsv.gz")
pool_values=[]
for (direction,name),d in obs.groupby(["direction","selection"]):
    if d.groupby(["early","late"]).n.sum().size<4:
        continue
    complete=evaluate.observed(d)
    if complete is None:
        continue
    y,ids,n=complete
    for version in evaluate.VERSIONS if name in evaluate.PRIMARY else ["raw"]:
        z=evaluate.correct(y,ids,version)
        for j,(e,a) in enumerate(groups.FOLDS):
            for k,label in enumerate(["full"]+common.AUTO):
                for s,sex in np.ndindex(4,2):
                    pool_values.append([direction,name,version,e,a,label,ids[j,s,sex],*z[j,k,s,sex]])
previous_write(pd.DataFrame(pool_values,columns=["direction","selection","version","early","late","omit","offset","U","M","H"]),
               dest/"states.tsv.gz",float_format="%.17g")
evaluate.run(obs)
heldout.main()
circulation.main()
example.main()
records=[]
def digest(path):
    data=gzip.decompress(path.read_bytes()) if path.suffix==".gz" else path.read_bytes()
    return hashlib.sha256(data).hexdigest()
for path in sorted((old/"results").iterdir()):
    records.append([path.name, digest(path), digest(scratch/"results"/path.name)])
checks=pd.DataFrame(records,columns=["table","archived","replayed"])
print(checks.to_string(index=False))
previous_write(checks,dest/"archive.tsv")
assert (checks["archived"]==checks["replayed"]).all()
# Retain the earlier and released statements directly from the local
# archive. Never fetch a remote object.
for label,commit in (("earlier","191d7ca8"), ("release","0fc1e194")):
    message=subprocess.check_output(
        ["git","--no-optional-locks","-c","gc.auto=0","-C",str(root),
         "cat-file","blob",commit+":investigations/kinetics/README.md"],
        env={**os.environ,"GIT_NO_LAZY_FETCH":"1"})
    (dest/f"{label}.txt").write_bytes(message)
    print("study text",commit,hashlib.sha256(message).hexdigest())
assert sha(dest/"release.txt")==sha(old/"README.md")
print("Matched printed validation, historical diagnostic, every result stream and release notes.")
