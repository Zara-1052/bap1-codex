"""Rerun the original grid writer for the 24aa metadata and 28r01b count checks.

Run with astra Python from research/R. Set BAP1_SOURCE_BINS to a new
directory below the private comparison workspace. No earlier signal
archive or calculated HDF5 reference is an input to this route.
"""
from pathlib import Path
import csv
import hashlib
import importlib
import os
import platform
import shutil
import sys

sys.dont_write_bytecode = True
project = Path.cwd()
reference = project.parent
scratch = Path(os.environ["BAP1_SOURCE_BINS"]).resolve()
if not scratch.is_relative_to("/data2/bap1-r"):
    raise ValueError("Choose a private BAP1_SOURCE_BINS in /data2/bap1-r")
scratch.mkdir(parents=True, exist_ok=False)
work = scratch/"code"
work.mkdir()
(work/"scratch").mkdir()
proof = project/"verification/chromatin/restored_grids"/os.getenv("BAP1_GRID_RUN", "run1")
proof.mkdir(parents=True, exist_ok=False)
for name in ("common", "track_catalog", "bin_tracks"):
    src = reference/"code/core"/(name+".py")
    body = src.read_text()
    print(name, hashlib.sha256(src.read_bytes()).hexdigest())
    if name == "common":
        needle = 'S = W / "retained/signal"'
        assert body.count(needle) == 1
        body = body.replace(needle, 'S = Path(os.environ["BAP1_SOURCE_BINS"])')
    if name == "bin_tracks":
        needle = 'tmp=W/"scratch"/(row.track+".h5")'
        assert body.count(needle) == 1
        body = body.replace(needle, 'tmp=S/"code"/"scratch"/(row.track+".h5")')
    (work/src.name).write_text(body)
os.environ.update(RESEARCH=str(reference), WORK=os.getenv("BAP1_WORK", "/data2/codex/work"),
                  REPOS=os.getenv("BAP1_REPOS", "/data2/codex/repos"))
sys.path.insert(0, str(work))
grid = importlib.import_module("bin_tracks")
assert grid.S == scratch and Path(grid.__file__).parent == work
print(platform.python_version(), grid.np.__version__, grid.h5py.__version__, grid.pyBigWig.__version__)
key = grid.tracks()
wanted = key[((key.stage == "adult") & (key.mark == "ub") & (key.role == "primary")) |
             (key.track == "P12_ac_ctrl_230815_1")]
assert len(wanted)==13 and wanted.track.is_unique
print(len(wanted), "BigWigs selected. Free bytes", shutil.disk_usage(scratch).free)
with (proof/"grid_sources.tsv").open("w") as stream:
    rows = csv.writer(stream, delimiter="\t", lineterminator="\n")
    rows.writerow(("track","source_bytes","source_sha256","n_chrom","bins","product_bytes","product_sha256"))
    for row in wanted.itertuples():
        grid.run(row)
        file = scratch/(row.track+".h5")
        with grid.h5py.File(file, "r") as f:
            assert set(f)==set(grid.AUTO) and f.attrs["track"]==row.track
            assert f.attrs["qc_columns"].split(",")[0]=="chrom"
            assert f.attrs["qc"].shape==(19,11)
            total = sum(len(f[key]) for key in grid.AUTO)
            rows.writerow((row.track,row.size,f.attrs["sha256"],len(f),total,file.stat().st_size,grid.hash_file(file)))
            stream.flush()
print("Rebuilt", len(wanted), "original-format grids from source BigWigs")
