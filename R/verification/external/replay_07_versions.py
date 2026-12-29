"""Run in research/R with astra Python -B. Copies write only to fresh comparison directories."""
import hashlib, os, subprocess, sys
from pathlib import Path

archive = Path("..").resolve()
source = archive / "reviews/final"
out = Path("verification/external/iterations/07") / os.getenv("BAP1_REPLAY_07", "audit1")
bed4_only = os.getenv("BAP1_07_BED4_ONLY") == "yes"
out.mkdir(parents=True, exist_ok=bed4_only)
env = os.environ.copy()
env.update(RESEARCH=str(archive), WORK=env.get("BAP1_WORK", "/data2/codex/work"),
           REPOS=env.get("BAP1_REPOS", "/data2/codex/repos"), PYTHONPATH=str(archive/"code/core"),
           MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1")
cases = [
    ("results", "counts_figure", "count_figures_revision", ""),
    ("unique", "recount", "endpoint_recount", "AssertionError"),
    ("duplicate", "recount_duplicate_handled", "endpoint_checked", "KeyError: 'P12'"),
    ("bed5", "recount_before_bed4", "endpoint_verified", ""),
    ("bed4", None, "endpoint_bed4", "")
]
for run, name, logfile, stop in cases:
    if bed4_only:
        if run != "bed4":
            continue
        run = "bed4_complete"
    path = source/"initial"/(name+".py.txt") if name else source/"coordinates/recount.py"
    work = out / run
    work.mkdir()
    data = path.read_bytes()
    record = (archive/"logs"/(logfile+".log")).read_text().splitlines()
    digest = hashlib.sha256(data).hexdigest()
    assert digest == record[3].split()[0]
    assert record[-1].startswith("exit " + str(int(bool(stop))) + " ")
    local = work / ("figures.py" if run=="results" else "recount.py")
    if run=="results":
        # Read prior result tables in place. Keep both plot tables and both images local.
        assert data.count(b"read(TAB/") == 6
        data = data.replace(b"read(TAB/", b"read(R/'investigations/counts/results'/")
        (work/"results").mkdir()
    local.write_bytes(data)
    print(run, digest, "local", hashlib.sha256(data).hexdigest(), flush=True)
    proc = subprocess.run([sys.executable, "-B", "-u", str(local)], env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (work/"console.log").write_text(proc.stdout)
    print(run, proc.returncode, proc.stdout.splitlines()[-1], flush=True)
    if stop:
        assert proc.returncode == 1 and proc.stdout.splitlines()[-1] == stop == record[-2]
        assert any("adult chr19 counts and endpoint checks passed" in x for x in proc.stdout.splitlines())
    else:
        assert proc.returncode == 0
        assert proc.stdout.splitlines() == record[4:-1]
    print("Verified expected outcome", run, flush=True)
