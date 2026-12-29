"""Check the three source procedures separately from the R implementation.
Run in research/R with astra Python -B. Only exercise the named file inputs.
"""
from pathlib import Path
import shutil, os, sys, traceback, hashlib
ref = Path("..").resolve()
path = ref/"code/review/grant_materials.py"
logged = (ref/"logs/grant_file_check.log").read_text().splitlines()[3].split()[0]
assert hashlib.sha256(path.read_bytes()).hexdigest() == logged
out = Path("verification/external/iterations/02lm").resolve()/os.getenv("BAP1_REPLAY_MATERIALS","check1")
out.mkdir(parents=True,exist_ok=False)
for f in ["manifests/chromatin_tracks.tsv","investigations/fragments/results/public_metadata.tsv"]:
    (out/f).parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(ref/f, out/f)
os.environ.update(RESEARCH=str(out), WORK=os.getenv("BAP1_WORK","/data2/codex/work"),
                  REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"))
sys.path[:0] = [str(path.parent),str(ref/"code/core")]
import grant_materials as audit
assert Path(audit.__file__) == path and audit.OUT.parent == out
print("Original version", logged, flush=True)
try:
    audit.sample_sheets()
except AssertionError:
    traceback.print_exc()
    # This job originally finished, but the fastqs have since been removed.
    assert (out/"manifests/emx_labels.tsv").exists()
    assert not list((audit.L/"fastq").glob("260812_index_*_001.fastq.gz"))
    print("The 48 original lanes and mates are no longer at this location", flush=True)
audit.pilot_files()
audit.limited_search()
print("Independent version and availability checks complete", flush=True)
