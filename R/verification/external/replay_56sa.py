"""Run with the astra Python and -B from research/R. Verification only.
Restore the earlier review calculations inside private copies. Preserve
the distinction between exact logged revisions and reconstructed symptoms.
"""
import csv
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

here=Path.cwd()
research=here.parent
source=research/"reviews/strand_audit"
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
dest=here/"verification/external/iterations/56sa"
dest.mkdir(parents=True,exist_ok=True)
tmp=Path(os.getenv("TMPDIR","/data2/bap1-r/work/core"))
assert tmp.resolve().is_relative_to(Path("/data2/bap1-r"))
root=Path(tempfile.mkdtemp(prefix="strand_review_",dir=tmp))
products=root/"count_arrays"
products.mkdir()
(root/"results").mkdir()
env=dict(os.environ,RESEARCH=str(research),WORK=str(work),REPOS=str(research.parent/"repos"),
      TMPDIR=str(root),AUDIT_OUT=str(products),POLARS_MAX_THREADS="1",OPENBLAS_NUM_THREADS="1",
      MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",STRAND_REUSE="0",STRAND_COMPLETED="0")
file_hash=lambda data:hashlib.sha256(data.encode()).hexdigest()
versions=[]
def code(name):
    return (source/name).read_text()

def logged(name,log=None):
    text=(source/"logs"/((log or Path(name).stem)+".log")).read_text()
    return re.findall("^([a-f0-9]{64})  "+re.escape(name)+"$",text,re.M)

def register(name,text,tag,sha,required=True):
    actual=file_hash(text)
    match=actual==sha
    print(name,tag,"exact" if match else "reconstruction",actual,flush=True)
    if required: assert match,(name,tag,sha)
    versions.append(dict(source=name,version=tag,logged=sha,recovered=actual,exact=match))
    before=root/(tag+"_"+name)
    before.write_text(text)
    # K is the only output outside the process working directory.
    # Keep code and raw measurements in their original read-only places.
    if name=="collect.py":
        assert "K=Q/'strand_audit'" in text
        text=text.replace("K=Q/'strand_audit'","K=Path(os.environ['AUDIT_OUT'])")
    (root/name).write_text(text)
    return match

def execute(name,expect=None,**updates):
    options=dict(env,**updates)
    p=subprocess.run([sys.executable,"-B","-u",name],cwd=root,env=options,text=True,capture_output=True)
    print(name,updates,"status",p.returncode,p.stdout[-560:],p.stderr[-500:],flush=True)
    if expect:
        assert p.returncode!=0 and expect in p.stderr
        print("Recovered stop",expect,flush=True)
    elif p.returncode!=0: raise ValueError(p.stderr[-1300:])

# Each historical wrapper only established locations, recorded metadata
# and selected whether to collect source files or reuse finished panels.
wrapper=code("run.sh")
versions_sh=logged("run.sh","collect")
previous="\n".join(row for row in wrapper.split("\n") if "STRAND_COMPLETED" not in row)
first="\n".join(row for row in previous.split("\n") if "STRAND_REUSE" not in row)
for tag,body,ref in zip(("initial","reuse","restart"),(first,previous,wrapper),
                       (versions_sh[0],versions_sh[1],versions_sh[-1])):
    register("run.sh",body,tag,ref)
    # Never source or run this wrapper.
    subprocess.run(["bash","-n",str(root/"run.sh")],check=True)

current=code("collect.py")
old=current[:current.index("            archive=")]+current[current.index("            source=Q/"):]
before_wide=old.replace("'wide',","").replace("&x.wide","")
before_repeat=before_wide.replace("'clean','gc'","'clean','repeats','gc'").replace(
    "'chrom','start','repeats_bp'","'chrom','start'").replace(
    "win.start.isin(called.loc[(called.chrom==chrom)&(called.repeats_bp>0),'start'])","win.repeats").replace(
    'if os.getenv("STRAND_REUSE")!="1": pilot()','pilot()')
requests=logged("collect.py")
register("collect.py",before_repeat,"first_columns",requests[0],False)
execute("collect.py","No match for FieldRef.Name(repeats)")
register("collect.py",before_wide,"before_wide",requests[1],False)
execute("collect.py","(shapes (5636,), (5639,) mismatch)",STRAND_REUSE="1")
# Repeat the original interrupted revision to completion. Then exercise
# the actual resume path by rerunning chr19 on a separate array copy.
register("collect.py",old,"with_wide",requests[2])
execute("collect.py",STRAND_REUSE="1")
assert (root/"results/counts.tsv").read_bytes()==(source/"results/counts.tsv").read_bytes()
complete=products
products=root/"resumed"
products.mkdir()
for f in complete.glob("*.npz"):
    if f.name!="chr19.npz": shutil.copyfile(f,products/f.name)
register("collect.py",current,"last",requests[3])
execute("collect.py",AUDIT_OUT=str(products),STRAND_REUSE="1",STRAND_COMPLETED="18")
assert (root/"results/counts.tsv").read_bytes()==(source/"results/counts.tsv").read_bytes()
env["AUDIT_OUT"]=str(products)

# The scripts below write only to results/ or to K, both in the
# isolated directory. All models use the newly reconstructed arrays.
for name in ("summarize","models","audit","asymmetry","cycles","ordinal","reconcile","matching"):
    script=name+".py"
    register(script,code(script),"release",logged(script)[-1])
    execute(script)
s=code("context.py")
corrected=s[:s.index("    uniform=")]+"    return np.array([a,r,a-r,fitted(D,w,y)[1]])\n"+s[s.index("\ndef estimate"):]
corrected=corrected.replace("'uniform_additive','uniform_residual','uniform_contrast',","")
initial="\n".join(row for row in corrected.replace("w,w*X","w,X").split("\n") if "np.testing.assert_allclose" not in row)
for tag,body,sha in zip(("unweighted","weighted","uniform"),(initial,corrected,s),logged("context.py")):
    register("context.py",body,tag,sha)
    execute("context.py")
    for stem in ("context","bias_correlations"):
        shutil.copyfile(root/"results"/(stem+".tsv"),dest/(tag+"_"+stem+".tsv"))
for file in sorted((source/"results").glob("*.tsv")):
    repeat=root/"results"/file.name
    match=repeat.read_bytes()==file.read_bytes()
    print(file.name,"same bytes",match,flush=True)
    assert match
# The verification script checks relative links to unrelated studies.
# Isolate the numerical display and its programmed comparisons, leaving
# source and local-link checks to the dedicated identity audit below.
for tag,body,sha in zip(("sum_maxima","omit_maxima"),
    (code("verify.py").replace(".drop(columns='max_depth')",""),code("verify.py")),logged("verify.py")):
    register("verify.py",body,tag,sha)
    part=body[:body.index("for md in")]+body[body.index("counts=tab"):]
    (root/"reported.py").write_text(part)
    execute("reported.py")
for md in sorted(source.glob("*.md")):
    links=[v for v in re.findall(r"\]\(([^)]+)\)",md.read_text()) if not v.startswith("https://")]
    assert all((source/v).exists() for v in links)
    print(md.name,len(links),"local links exist")
with (dest/"source_versions.tsv").open("w") as f:
    out=csv.DictWriter(f,fieldnames=versions[0].keys(),delimiter="\t",lineterminator="\n")
    out.writeheader()
    out.writerows(versions)
print("Verified 16 tables and",len(versions),"source responsibilities")
