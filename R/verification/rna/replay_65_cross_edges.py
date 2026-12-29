"""Isolate coordinate corrections in the two original scripts without changing saved files.
Astra Python -B from research/R, after replay_65_cross_counts.py audit and review."""
from pathlib import Path
import os,sys,pandas as pd,numpy as np,pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
study=Path("../reviews/opus_audit/crossmark_diffbind")
root=Path("verification/rna/iterations/65_cross")
out=root/"boundary"
out.mkdir(exist_ok=False)
os.environ["MPLCONFIGDIR"]=str(Path(os.environ["TMPDIR"])/"histone65_mpl")
# Compare the original logical masks bit-for-bit, including never-observed cells.
s=study/"verify/code/recount.py"
code=s.read_text().split("labrows = {}")[0]
sys.argv=[str(s),str(out)]
ns={}
exec(compile(code,str(s),"exec"),ns)
parts={}
for chrom,mask in ns["masks"].items():
    for k in ns["terr"]: parts[chrom+"_"+k]=np.packbits(mask[k],bitorder="little")
np.savez_compressed(out/"verified_masks.npz",**parts)
s=study/"code/class_shares.py"
code=s.read_text().replace("HERE = Path(__file__).resolve().parents[1]","HERE = destination")
code=code.replace('SCR = Path("/data2/codex/work/scratch/opus_audit/crossmark_diffbind")','SCR = destination/"scratch"')
ns=dict(destination=root/"audit",__name__="diagnostic")
exec(compile(code,str(s),"exec"),ns)
historic=ns["quiet_mask"]()
assert "e // BIN + 2" in code
code=code.replace("e // BIN + 2","(e - 1) // BIN + 2")
exec(compile(code,str(s),"exec"),ns)
new=ns["quiet_mask"]()
pd.DataFrame(dict(quiet=historic,quiet_bed=new)).to_csv(out/"quiet.tsv.gz",sep="\t",index=False)
print("Quiet bins changed",np.flatnonzero(new!=historic))
# Independently count the exact extra endpoint touched by the one-base
# extension. A positive-span pair ending at the BED start is counted in
# the report interval and excluded in the original BED half-open interval.
import pyarrow.parquet as pq
libraries=pd.read_table(root/"audit/results/library_sizes.tsv")
peaks={k:pd.read_table(root/"audit/results"/f"counts_{k}.tsv.gz") for k in ("inK27ac","inK27me3")}
allpeaks=pd.concat(peaks.values(),ignore_index=True)
left=allpeaks.chrom.str[3:].astype(np.int64)*2**28+allpeaks.start
idx=pd.Index(left.unique())
back=idx.get_indexer(left)
assert np.all(back>=0)
changes={q:{} for q in ["q0","q15"]}
for row in libraries.itertuples(index=False):
    q0=np.zeros(len(idx),np.int64)
    q15=q0.copy()
    file=pq.ParquetFile(row.path)
    for batch in file.iter_batches(batch_size=2000000,columns=["ch","left","span","mapq"],use_threads=False):
        ch,pos,span,mapq=[c.to_numpy() for c in batch.columns]
        end=ch.astype(np.int64)*2**28+pos+span
        matched=idx.get_indexer(end)
        q0+=np.bincount(matched[matched>=0],minlength=len(idx))
        q15+=np.bincount(matched[(matched>=0)&(mapq>=15)],minlength=len(idx))
    changes["q0"][row.sample]=q0[back]
    changes["q15"][row.sample]=q15[back]
    print(row.sample,q0.sum(),q15.sum(),flush=True)
for q,columns in changes.items():
    delta=pd.DataFrame(columns)
    delta.insert(0,"peak_id",allpeaks.peak_id)
    delta.to_csv(out/f"{q}.tsv.gz",sep="\t",index=False)
print("End of endpoint verification")
