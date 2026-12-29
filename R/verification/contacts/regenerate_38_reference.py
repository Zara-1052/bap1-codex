# From research/R with astra and private TMPDIR
# python -B -u verification/contacts/regenerate_38_reference.py
# Re-run only the historical assignment in a new location, leaving the
# archived tables, the chromosome grid and the two count arrays intact.
import csv
import hashlib
import os
from pathlib import Path
import shutil
import sys
import numpy as np
import pandas as pd
import pyarrow as pa

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
R = Path("..").resolve()
W = Path("/data2/codex/work")
source = R/"investigations/discordance/code"
scratch = Path(os.environ["TMPDIR"]).resolve(strict=True)
private = Path(os.environ.get("BAP1_GENIC_REFERENCE",scratch/"genic_reference")).resolve()
assert private.is_relative_to(scratch)
assert shutil.disk_usage(scratch).free > 51 * 1024**3
private.mkdir()
print("Reference",private,sys.version,np.__version__,pd.__version__,pa.__version__)

# The archived bases() checks the hashes for both quantification files
# and the common site grid on each chromosome, as well as library order.
# The original external import of regions.py uses a hard-coded cache root.
# Pass TAB, C, OUT and a new DEST directly, omitting that import.
def source_text(path,digest):
    text = path.read_text()
    assert hashlib.sha256(text.encode()).hexdigest()==digest
    print(path,digest)
    return text

common = source_text(R/"code/core/common.py","acce928f60894d96d9657ebca2033b836560a5ed5ac7531df27de2d22f060464")
measure = source_text(source/"measure.py","89841c0d3f092f30d05ce4ef3ddc455e22eea30a19b0b1132e902b3b1ed08a59")
study = source_text(source/"same_gene.py","d8432017e99f6dcf3621c019765d8a5957bfa8a279285066c1000c802c2875c3")
program = "\n".join([common[common.index("def hash_file("):common.index("def write(")],
                     common[common.index("def read("):common.index("def overlap_mask(")],
                     measure[measure.index("LIB=read("):measure.index("def array_index(")],
                     study[study.index("def select("):study.index("def group_averages(")]])
copy = private/"assign.py"
copy.write_text(program)
print("Source copy",hashlib.sha256(copy.read_bytes()).hexdigest())
namespace = dict(R=R,W=W,Q=R/"investigations/acquisition/results",C=W/"retained/cg",
                 TAB=source.parent/"results",OUT=R/"results/core",DEST=private,
                 hashlib=hashlib,pd=pd,np=np)
exec(compile(copy.read_text(),str(copy),"exec"),namespace)
for name in ("genes_chemistry.parquet","peaks_chemistry.parquet"):
    print(name,namespace["hash_file"](namespace["TAB"]/name))
for name in ("genes.tsv.gz","atac.tsv.gz"):
    print(name,namespace["hash_file"](namespace["OUT"]/name))

with Path("verification/contacts/38a_reference_files.tsv").open("w") as f:
    rows = csv.writer(f,delimiter="\t",lineterminator="\n")
    rows.writerow(("chrom","bytes","sha256"))
    for number in range(1,20):
        ch = f"chr{number}"
        namespace["assign"](ch)
        path = private/(ch+".parquet")
        rows.writerow((ch,path.stat().st_size,namespace["hash_file"](path)))
        f.flush()
print("All 19 genic tables regenerated.")
