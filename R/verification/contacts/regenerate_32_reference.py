# From research/R with astra and a private TMPDIR
# python -B -u verification/contacts/regenerate_32_reference.py
# Re-run raw_maps.read_sample from the library Coolers, outside the R
# computation. Keep the exact NPY stream inside a lossless ZIP member.
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import io
import os
from pathlib import Path
import shutil
import sys
from zipfile import ZipFile, ZIP_DEFLATED, ZipInfo
import numpy as np
import pandas as pd
import h5py
import pyarrow as pa

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
here = Path("verification/contacts")
source = Path("../investigations/contacts/code")
scratch = Path(os.environ["TMPDIR"]).resolve(strict=True)
private = Path(os.environ.get("BAP1_DIAGONAL_REFERENCE",scratch/"diagonal_reference")).resolve()
assert private.is_relative_to(scratch)
assert shutil.disk_usage(scratch).free > 52 * 1024**3
private.mkdir(exist_ok=True)
maps = private/"maps"
results = private/"results"
maps.mkdir(exist_ok=True)
results.mkdir(exist_ok=True)
print("Reference only",private,sys.version,np.__version__,h5py.__version__,pd.__version__,pa.__version__)

# The two write roots are private. All twelve original maps are opened
# in read mode. Leave the count, coordinate, conservation and input
# checks inside the original reader intact. Skip the historical launcher.
common = (source/"common.py").read_text()
raw = (source/"raw_maps.py").read_text()
assert sha256(common.encode()).hexdigest()=="bcc979a1799ceec2fe418325b65f14281e0fd19861ca3a981200a6c224156abb"
assert sha256(raw.encode()).hexdigest()=="6d8fe3dc0a1b59e4d489cd6bc9931c19a50fe1d73207694535dc1ae040616bce"
program = "\n".join([common[common.index("CONTROLS = "):common.index("RNA = ")],
                    common[common.index("def tsv("):common.index("def file_index(")],
                    raw[raw.index("DMAX="):raw.index("def build(")]])
assert program.count("np.save(dest,band,allow_pickle=False)") == 1
program = program.replace("np.save(dest,band,allow_pickle=False)","keep_diagonal(dest,band)")
copy = private/"reader.py"
if copy.exists():
    assert copy.read_text() == program
else:
    copy.write_text(program)
print("Redirected source",sha256(copy.read_bytes()).hexdigest())

# Use NPZ rather than bare NPY to limit disk use. Verify the exact
# stream length and content after decompression, including shape and dtype.
original = pd.read_csv(source.parent/"results/retained.tsv",sep="\t").set_index("relative_path")
def keep_diagonal(dest,band):
    assert dest.parent==maps
    name = dest.name
    stream = io.BytesIO()
    np.save(stream,band,allow_pickle=False)
    payload = stream.getvalue()
    assert len(payload)==original.loc["maps/"+name,"bytes"]
    path = dest.with_suffix(".npz")
    with ZipFile(path,"x",compression=ZIP_DEFLATED) as archive:
        archive.writestr(ZipInfo("band.npy"),payload,compress_type=ZIP_DEFLATED,compresslevel=4)
    with ZipFile(path) as archive:
        assert archive.read("band.npy")==payload

namespace = dict(pd=pd,np=np,h5py=h5py,keep_diagonal=keep_diagonal,
                 CACHE=private,OUT=results,MAR=Path("/data2/codex/repos/mariner_hi-c"),
                 COOL=Path("/data2/rs_256/hic/cool"))
exec(compile(copy.read_text(),str(copy),"exec"),namespace)
samples = [(age,s) for age in namespace["AGES"] for s in namespace["SAMPLES"]]
def verify(age,s):
    name = f"map_{age}_{s}.tsv"
    stored = source.parent/"results"/name
    assert (results/name).read_bytes()==stored.read_bytes(), name
    cov = f"{age}_{s}_coverage.parquet"
    original_cov = Path("/data2/codex/work/retained/contacts/maps")/cov
    assert (maps/cov).read_bytes()==original_cov.read_bytes(), cov
    rows = []
    for ch in namespace["AUTOS"]:
        dest=namespace["map_path"](age,s,ch)
        path=dest.with_suffix(".npz")
        with ZipFile(path) as archive:
            payload=archive.read("band.npy")
        assert len(payload)==original.loc["maps/"+dest.name,"bytes"]
        rows.append((dest.name,len(payload),sha256(payload).hexdigest(),path.stat().st_size))
    return rows

# Resumption is permitted only from completed samples whose reference
# statistics, coverage and independent checksums still agree.
def read(pair):
    age,s = pair
    record=private/f"hashes_{age}_{s}.tsv"
    if not record.exists():
        namespace["read_sample"](age,s)
        rows=verify(age,s)
        with record.open("x") as f:
            csv.writer(f,delimiter="\t",lineterminator="\n").writerows(rows)
    else:
        rows=verify(age,s)
        with record.open() as f:
            assert list(csv.reader(f,delimiter="\t"))==[list(map(str,r)) for r in rows]
        print("Rechecked",record)
    return rows

with ThreadPoolExecutor(max_workers=3) as pool:
    measured=list(pool.map(read,samples))
with (here/"32b_reference_files.tsv").open("w") as f:
    out=csv.writer(f,delimiter="\t",lineterminator="\n")
    out.writerow(("file","bytes","sha256","stored_bytes"))
    for rows in measured:
        out.writerows(rows)
print("Recomputed",sum(len(x) for x in measured),"diagonals in",maps)
