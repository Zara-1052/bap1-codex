# From research/R with the astra interpreter and a private TMPDIR.
# python -B -u verification/contacts/regenerate_35_reference.py
# Run regenerate_32_reference.py first in this TMPDIR. No R measurements
# enter the native implementation. The diagonal streams are compressed.
import csv
import hashlib
import os
from pathlib import Path
import shutil
import sys
import numpy as np
import pandas as pd
import pyarrow as pa

here = Path("verification/contacts")
source = Path("../investigations/contacts/code")
retained = Path("/data2/codex/work/retained/contacts")
scratch = Path(os.environ["TMPDIR"]).resolve(strict=True)
diagonals = Path(os.environ.get("BAP1_DIAGONAL_REFERENCE",scratch/"diagonal_reference")).resolve(strict=True)
private = Path(os.environ.get("BAP1_PARTNER_REFERENCE",scratch/"partner_reference_25kb")).resolve()
assert private.is_relative_to(scratch)
assert shutil.disk_usage(scratch).free > 53 * 1024**3
private.mkdir()
(private/"results").mkdir()
print("Replay at",private,sys.version,np.__version__,pd.__version__,pa.__version__)

def sha(file):
    with file.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()

# Read only the source definitions used in 35a and 35b. The historical
# import of contact_data.py makes a directory on import, so pass STUDY
# explicitly. No cached completion records or historical launch commands.
versions = {
    "common": "bcc979a1799ceec2fe418325b65f14281e0fd19861ca3a981200a6c224156abb",
    "raw_maps": "6d8fe3dc0a1b59e4d489cd6bc9931c19a50fe1d73207694535dc1ae040616bce",
    "band25": "2aa0c5715e0caad2b89917db0afc59c9dd720ef5b0422530f3a1892566c04d09",
    "axes": "5bfc1f36d2e722bb54e30a33664943da7ca565aa2752cb917f767d814177cc9e",
    "mirror": "c8806e7b7e89a80043e634b736496a787ef3fb0dc859713b9b6cfdc2b6a2434c"
}
def section(key, first, last):
    path = source / (key + ".py")
    assert sha(path) == versions[key], path
    text = path.read_text()
    a = text.index(first)
    b = text.index(last,a)
    print(path,versions[key],first,"through line",text[:b].count("\n"))
    return text[a:b]

program = "\n".join([
    section("common","CONTROLS = ","RES = "),
    section("common","def tsv(","def file_index("),
    section("raw_maps","def map_path(","def chromsizes("),
    section("band25","pa.set_cpu_count(","if __name__"),
    section("axes","UK=","NONCG="),
    section("axes","def cohort(","def forecast_cv(").replace("CACHE/","ORIGINAL/"),
    section("mirror","BANDS=","if __name__")
])
# Change the two I/O expressions for the lossless compressed NPY files.
# The original coarsening and mirror calculations are otherwise intact.
old = "np.load(map_path(age,s,chrom),mmap_mode='r')"
assert program.count(old)==1
program = program.replace(old,"read_diagonal(map_path(age,s,chrom))")
def read_diagonal(path):
    with np.load(path.with_suffix(".npz"),allow_pickle=False) as data:
        return data["band"]

copy = private / "historical_functions.py"
copy.write_text(program)
print("Redirected source",sha(copy))
context = dict(np=np,pd=pd,pa=pa,ORIGINAL=retained,CACHE=private,OUT=private/"results",
               RAWDIR=diagonals/"maps",STUDY=retained/"promoter_contacts",read_diagonal=read_diagonal)
exec(compile(copy.read_text(), str(copy), "exec"), context)

# Check all 228 5 kb maps and the four position and weight tables.
# The additional 25 kb companion table fixes partner measurements.
inputs = [(retained/"axis25.parquet",retained)]
for age in context["AGES"]:
    for method in ("ice","raw"):
        inputs.append((context["STUDY"]/f"{age}_{method}_weights.parquet",retained))
    for sample in context["SAMPLES"]:
        for chrom in context["AUTOS"]:
            inputs.append((context["map_path"](age,sample,chrom).with_suffix(".npz"),diagonals))
assert len(set(inputs)) == 233

def report(file,entries):
    with file.open("w") as dest:
        out = csv.writer(dest,delimiter="\t",lineterminator="\n")
        out.writerow(("relative","bytes","sha256"))
        for path,root in entries:
            out.writerow((path.relative_to(root),path.stat().st_size,sha(path)))

report(here/"35_reference_inputs.tsv",inputs)
print("Checked",len(inputs),"inputs")
for age in context["AGES"]:
    for method in ("ice","raw"):
        context["run"](age,method)
for age,method,subset in (("P13","ice","ctrl"),("P13","ice","mut"),
                          ("adult","ice","ctrl"),("adult","ice","mut"),
                          ("P13","raw","ctrl")):
    print("Extract",age,method,subset)
    context["extract"](age,method,subset)

files = sorted((private/"band25").glob("*.npz")) + sorted(private.glob("mirror_*.parquet"))
assert len(files) == 81
report(here/"35_reference_products.tsv",[(f,private) for f in files])
catalog = pd.read_csv(source.parent/"results/retained.tsv",sep="\t").set_index("relative_path")
for f in files:
    name = str(f.relative_to(private))
    assert f.stat().st_size == catalog.loc[name,"bytes"], name
for f in (private/"results").glob("band25_*.tsv.gz"):
    assert sha(f) == sha(source.parent/"results"/f.name), f.name
    print(f.name,sha(f))
print("All",len(files),"new files agree with the recorded byte counts.")
