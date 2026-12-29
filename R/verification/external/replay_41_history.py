"""Replay both external site definitions and 3 stops. Run with astra -B from research/R.
Use BAP1_BINS for the new 02b grid and BAP1_REPLAY_41 to choose a new output name.
No public data requests, original destinations, old temporary arrays or Python bytecode.
"""
from pathlib import Path
import hashlib, os, shutil, subprocess, sys

ref = Path("..").resolve()
work = Path(os.getenv("BAP1_WORK", "/data2/codex/work"))
bins = Path(os.getenv("BAP1_BINS", "02_chromatin_signals/bins")).resolve()
assert len(list(bins.glob("*.h5"))) == 194
data = Path("verification/external/iterations/41").resolve() / os.getenv("BAP1_REPLAY_41", "history1")
study = "investigations/development"
script = data / study / "code"
results = data / study / "results"
local = data / "retained/development"
for d in [script, results, local]:
    d.mkdir(parents=True, exist_ok=False)
env = os.environ.copy()
env.update(RESEARCH=str(ref), WORK=str(work), REPOS=env.get("BAP1_REPOS", "/data2/codex/repos"),
           PYTHONPATH=str(script), PYTHONDONTWRITEBYTECODE="1", BAP1_BINS=str(bins),
           BAP1_EXTERNAL_TEMP=str(local))
def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

# All copies write into new directories. The original core code reads
# genomic calls from work. Only its chromatin location is redirected.
for file in ["common.py", "external.py", "measure.py", "regions.py","track_catalog.py"]:
    p = ref/"code/core"/file
    code = p.read_text()
    if file == "common.py":
        assert code.count('S = W / "retained/signal"') == 1
        code = code.replace('S = W / "retained/signal"', 'S = Path(os.environ["BAP1_BINS"])')
    (script/file).write_text(code)
    print(file, digest(p), digest(script/file))
for file in ["list_geo.py", "public_peaks.py"]:
    p = ref/study/"code"/file
    code = p.read_text()
    if file == "public_peaks.py":
        assert code.count('LARGE=W/"retained/development"') == 1
        code = code.replace('LARGE=W/"retained/development"', 'LARGE=Path(os.environ["BAP1_EXTERNAL_TEMP"])')
    (script/file).write_text(code)
    print(file, digest(p), digest(script/file))
shutil.copyfile(ref/study/"results/public_calls_sources.tsv", results/"public_calls_sources.tsv")
shutil.copyfile(work/"retained/development/minto_2_0.tsv.gz", local/"minto_2_0.tsv.gz")

def replay(source, log, expected="", argument=None):
    path = ref/source
    record = (ref/"logs"/(log+".log")).read_text()
    assert digest(path) == record.splitlines()[3].split()[0]
    p = script / path.name
    if not p.exists():
        shutil.copyfile(path, p)
    assert digest(path) == digest(p)
    job = env.copy()
    if path.suffix == ".R":
        job["RESEARCH"] = str(data)
        cmd = ["Rscript", str(p)]
    else:
        cmd = [sys.executable, "-B", "-u", str(p)]
    if argument:
        cmd.append(argument)
    print(log, digest(p), cmd, flush=True)
    log_path = data / (log + ".log")
    with log_path.open("x") as f:
        result = subprocess.run(cmd, env=job, stdout=f, stderr=subprocess.STDOUT)
    body = log_path.read_text()
    print(result.returncode, body[-230:], flush=True)
    if expected:
        assert result.returncode == 1 and expected in body and expected in record
    else:
        assert result.returncode == 0
    print("Verified outcome", log, flush=True)

replay("code/history/zic_anchors_initial.py", "zic_anchors", "ValueError: Late , NA")
assert not (results/"zic_anchors.tsv.gz").exists()
replay(study+"/code/frank_anchors.py", "frank_union", argument="assemble")
replay("code/history/lift_frank_initial.R", "frank_lift", "seqlevels in incompatible orders")
assert not (results/"mm10_frank.tsv.gz").exists()
replay("code/history/lift_frank_orders.R", "frank_reciprocal", "type 'S4' passed to shift()")
assert not (results/"mm10_frank.tsv.gz").exists()
replay(study+"/code/lift_frank.R", "frank_map")
replay(study+"/code/zic_anchors.py", "zic_regions")
replay(study+"/code/frank_anchors.py", "frank_sites", argument="annotate")
for p in sorted(local.rglob("*.parquet")):
    print(p.relative_to(data), p.stat().st_size, digest(p))
