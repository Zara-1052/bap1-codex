"""Verification only. Run the original optional 13-profile calculations on
private copies of retained inputs. No network, acquisition or alignment call.
The R implementation starts in 27_esc/section_27x1_first_thirteen.R.
"""
from pathlib import Path
import csv, hashlib, os, shutil, subprocess, sys

project = Path.cwd()
study = project.parent/"investigations/polycomb"
work = Path(os.environ.get("BAP1_WORK", "/data2/codex/work"))
dest = Path(os.environ["BAP1_ESC_13_REPLAY"])
dest.mkdir(parents=True, exist_ok=False)
inputs = work/"retained/polycomb/conway"
here = dest/"study"
data = dest/"data/conway"
base = data/"full"
out = here/"results"
programs = here/"code"
logs = here/"logs"
temp = dest/"temp"
for path in [base/"aligned", base/"read_meta", out, programs, logs, temp]:
    path.mkdir(parents=True, exist_ok=True)

def copy(path, place):
    shutil.copyfile(path,place/path.name)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

sources = ["common","measure","regions","track_catalog"]
modules = ["helpers", "anchors", "screen", "neighborhood", "models", "branches", "side_evidence",
           "public_me3", "checkpoint_me3", "parmar_metadata", "gene_sets", "gene_sets_masks", "source_audit"]
conway = ["manifest","align","reads","reference","geo","paths","bins","counts","matrix","ev",
          "prepare","contrasts","windows","arm_response","trim","specificity","ev_mask"]
for name in sources:
    copy(project.parent/"code/core"/(name+".py"),programs)
for name in modules+["conway_"+s for s in conway]:
    copy(study/"code"/(name+".py"),programs)
for name in ["conway_check.R","conway_ev_compare.R"]:
    copy(study/"code"/name,programs)
for path in sorted(programs.iterdir()):
    print(path.name,sha(path))
for name in ["conway_libraries","conway_full_reference","conway_pairs","conway_peak_sources","conway_pilot_qc"]:
    copy(study/"results"/(name+".tsv"),out)
for path in sorted((study/"logs").glob("esc_full_step_*.log")):
    copy(path,logs)
with (out/"conway_libraries.tsv").open() as f:
    roster = list(csv.DictReader(f,delimiter="\t"))
for sample in roster[:13]:
    run = sample["run_accession"]
    copy(inputs/"full/aligned"/(run+".parquet"), base/"aligned")
    for suffix in ("trim","complete","blocks"):
        copy(inputs/"full/read_meta"/(run+"_"+suffix+".json"),base/"read_meta")
assert len(list((base/"aligned").iterdir())) == 13 and not (base/"counts").exists()
copy(inputs/"windows.parquet", data)
shutil.copytree(inputs/"peaks",data/"peaks")
env = dict(os.environ, PC=str(here), PCWORK=str(data.parent), RESEARCH=str(project.parent),
           WORK=str(work), MARINER=str(work/"environments/mariner_env"),
           REPOS=os.environ.get("BAP1_REPOS","/data2/codex/repos"), TMPDIR=str(temp),
           CONWAY_REFERENCE="full", CONWAY_COVERAGE="13", PYTHONPATH=str(programs),
           PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", POLARS_MAX_THREADS="1",
           MPLCONFIGDIR=str(temp), NUMEXPR_NUM_THREADS="1")
commands = ["conway_prepare.py", "conway_ev.py counts --profiles 13", "source_audit.py ev",
            "conway_ev.py calibration", "conway_ev.py model", "conway_ev.py arms", "conway_ev.py windows",
            "conway_check.R ev", "conway_ev.py trim", "conway_ev.py model --mode distinct",
            "conway_ev.py model --width 25", "conway_ev.py model --width 100", "conway_ev_mask.py"]
for command in commands:
    script,*args = command.split()
    print("Checking",command,flush=True)
    executable = [env["MARINER"]+"/bin/Rscript"] if script.endswith(".R") else [sys.executable,"-u"]
    subprocess.run([*executable, str(programs/script), *args],env=env,cwd=dest,check=True)
# An earlier driver would have requested this unsupported comparison.
# Verify the precise first stopping condition and absence of outputs.
p = subprocess.run([env["MARINER"]+"/bin/Rscript", str(programs/"conway_ev_compare.R")],
                    env=env,cwd=dest,capture_output=True,text=True)
print(p.returncode,p.stdout,p.stderr)
assert p.returncode and "nrow(use) == 4L" in p.stderr and not list(out.glob("conway_ev_joint*"))
print("Programs complete. Two-pair joint comparison rejected as expected.")
for path in sorted(out.glob("conway_ev_*")):
    print(path.name, path.stat().st_size, sha(path))
