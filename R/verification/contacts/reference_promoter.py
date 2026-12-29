# Native comparator loaded by check_32i.R in a private Python namespace.
# Recreate the two width matrices in memory. No original import or
# entry point runs. Only the promoter weights and 5 kb matrices are
# supplied, each already checked separately in 32h and the new 32b.
from pathlib import Path
from scipy.ndimage import minimum_filter1d
import hashlib
import io
import numpy as np
import pandas as pd
import pyarrow as pa

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
path = Path("../investigations/contacts/code/contact_data.py")
text = path.read_text()
assert hashlib.sha256(text.encode()).hexdigest()=="5e1704d8b26bf74ee1d503f4192741f0df0e67d3017b34e1878a1c647234da2a"
print(path,hashlib.sha256(text.encode()).hexdigest())
old = "\n".join([
    text[text.index("OFFSETS="):text.index("STUDY=")],
    text[text.index("def expected("):text.index("def build(")],
    "def build(age,method):",
    "    meta=pd.read_parquet(STUDY/f'{age}_{method}_weights.parquet',use_threads=False)",
    "    result=[np.empty((len(g),len(OFFSETS),len(SAMPLES)),dtype=np.float32) for k in [1,3]]",
    text[text.index("    rows=[]",text.index("def build(")):text.index("    tsv(pd.concat(rows")],
    "    return result"
])
old = old.replace("np.load(map_path(age,s,chrom),mmap_mode='r')","short_map(age,s,chrom)")
old = old.replace("        out.flush()","")
assert not any(word in old for word in ("tsv(","save(","memmap(","open(","mkdir","to_parquet"))
original=Path("/data2/codex/work/retained/contacts")
genes=pd.read_parquet(original/"annotated_genes.parquet",use_threads=False)
assert genes.index.equals(pd.RangeIndex(len(genes)))
def profiles(directory,age,method):
    def short_map(age,s,chrom):
        with np.load(Path(directory)/"maps"/f"{age}_{s}_{chrom}.npz",allow_pickle=False) as data:
            return data["band"]
    context=dict(STUDY=original/"promoter_contacts",g=genes,short_map=short_map,
                 np=np,pd=pd,minimum_filter1d=minimum_filter1d,DMAX=416,RES=5000,
                 AUTOS=[f"chr{j}" for j in range(1,20)],
                 SAMPLES=[f"{arm}_M{j}" for arm in ("ctrl","mut") for j in range(1,4)])
    exec(compile(old,str(path),"exec"),context)
    return context["build"](age,method)

def signature(matrix):
    buffer=io.BytesIO()
    np.save(buffer,matrix,allow_pickle=False)
    payload=buffer.getbuffer()
    return dict(bytes=len(payload),sha256=hashlib.sha256(payload).hexdigest())
