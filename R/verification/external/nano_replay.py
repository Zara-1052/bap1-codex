"""Verification only. Prepare fresh copies of the historical nanopore modules.
Run with the pinned astra Python from research/R. Never source activate.sh.
Callers specify the code, supplied inputs and alternate historical files.
"""
from pathlib import Path
import csv
import hashlib
import os
import shutil
import tempfile
import sys

tree = Path.cwd().parent
study = tree / "investigations/nanopore"
work = Path(os.getenv("BAP1_WORK", "/data2/codex/work"))
scratch = Path(os.getenv("TMPDIR", "/data2/bap1-r/work/core"))
output = Path("verification/external/iterations/68").resolve()
common_modules = ("data", "fetch", "regions", "design", "moments")
def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def isolated(modules=(), tables=(), earlier=()):
    """Read the registered modules. Keep all analysis writes in this copy."""
    assert scratch.resolve().is_relative_to(Path("/data2/bap1-r"))
    root = Path(tempfile.mkdtemp(prefix="nano_",dir=scratch))
    tab = root / "results"
    tab.mkdir()
    with (study/"provenance/code.tsv").open() as f:
        digests = {r["path"]:r["sha256"] for r in csv.DictReader(f,delimiter="\t")}
    for key in sorted(set(common_modules+tuple(modules))):
        src = study / ("provenance/initial" if key in earlier else "") / (key+".py")
        assert sha(src)==digests[str(src.relative_to(tree))]
        shutil.copyfile(src,root/src.name)
    for name in ("samples.tsv",*tables):
        assert Path(name).name==name
        shutil.copyfile(study/"results"/name,tab/name)
    env = dict(os.environ,RESEARCH=str(tree),WORK=str(work),REPOS=str(tree.parent/"repos"),
          TMPDIR=str(root),MPLCONFIGDIR=str(root/"mpl"),XDG_CACHE_HOME=str(root/"cache"),
          KEEP=str(work/"retained/nanopore"),DL=str(work/"downloads/nanopore"),
          PYTHONDONTWRITEBYTECODE="1",PYTHONPATH=str(tree/"code/core"),OPENBLAS_NUM_THREADS="1")
    return root,env

def use_copy(root,env):
    os.environ.update(env)
    sys.path[:0]=[str(root),env["PYTHONPATH"]]
    print("Verified isolated modules",sorted(p.stem for p in root.glob("*.py")),flush=True)
