"""Reproduce the separate R refit on the two fresh Python runs.
First rerun the untouched calculation with redirected paths. Then restore
original single precision field types before the independent check. """
import os,subprocess,hashlib
from pathlib import Path
source=Path("../investigations/polycomb/code/propensity_verify.R")
root=Path(os.environ["BAP1_CONTEXT_REPLAY"])
raw=source.read_bytes()
print(source,hashlib.sha256(raw).hexdigest(),flush=True)
code=raw.decode()
setting='root <- file.path(Sys.getenv("PC"),"results")'
assert code.count(setting)==1
script=root/source.name
code=code.replace(setting,'root <- Sys.getenv("BAP1_CONTEXT_REPLAY")')
if not script.exists():
    script.write_text(code)
assert script.read_text()==code
for name in ("raw_adult_samples.tsv","raw_adult_active_map30.tsv.gz"):
    target=root/name
    parent=source.parent.parent/"results"/name
    if not target.exists():
        target.write_bytes(parent.read_bytes())
    assert target.read_bytes()==parent.read_bytes()
for stage in ("normal","ub"):
    assert not (root/f"propensity_verify_{stage}.tsv").exists()
    attempt=subprocess.run(["Rscript",script,stage],capture_output=True,text=True)
    print(stage,attempt.stdout,attempt.stderr,flush=True)
    assert attempt.returncode!=0 and "Maximum absolute difference" in attempt.stderr

insert='''d <- study("inputs.tsv.gz")
single <- c("gc","atac_c","ring_c","z_c","e_ub_c","e_ac_c")
if (args=="normal") single <- c(single,"ub_base","ub_response")
for (q in single)
  d[[q]] <- readBin(writeBin(as.double(d[[q]]),raw(),size=4L),"numeric",length(d[[q]]),size=4L)
'''
corrected=root/"propensity_restored.R"
assert code.count('d <- study("inputs.tsv.gz")')==1
fixed=code.replace('d <- study("inputs.tsv.gz")',insert)
if not corrected.exists(): corrected.write_text(fixed)
assert corrected.read_text()==fixed
for stage in ("normal","ub"):
    subprocess.run(["Rscript",corrected,stage],check=True)

