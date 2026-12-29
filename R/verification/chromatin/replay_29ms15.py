"""Record the chromosome draws and integer thinnings from the original size check."""
import hashlib
import inspect
import os
from pathlib import Path
import pandas as pd
from replay_29_panels import retained_panels, W

out = Path(os.environ["BAP1_SIZE_REPLAY"])
out.mkdir(exist_ok=False,parents=True)
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
scratch = retained_panels("genes_link external_response joint events fragment_quant "
                          "side_evidence coding_counts coding_contrasts gene_sets_masks me1_size")
f = scratch/"fragment_quant.py"
f.write_text(f.read_text().replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
f = scratch/"gene_sets_masks.py"
f.write_text("\n".join(line for line in f.read_text().splitlines() if line.startswith("LOCI=")))
import me1_size as m
raw, panels = m.inputs()
m.DRAW.T.astype("<i4").tofile(out/"draws.bin")
raw[["id","chrom","long","co_measured","me1","adult","me1_reads_A","me1_reads_B",
     "adult_reads_A","adult_reads_B",*m.COL]].to_csv(out/"genes.tsv.gz",index=False,sep="\t")
for name,mask in m.panels(raw):
    raw.loc[mask,["id","long"]].to_csv(out/f"{name}.tsv.gz",index=False,sep="\t")
arrays = []
interval = m.interval


def capture(stamp, metric, x):
    arrays.append(dict(index=len(arrays),metric=metric,**stamp))
    x.astype("<f8").tofile(out/f"{len(arrays)-1}.bin")
    return interval(stamp,metric,x)


m.interval = capture
m.overview(raw)
m.matching(raw)
pd.DataFrame(arrays).to_csv(out/"intervals.tsv",index=False,sep="\t")
changes = m.changes
draws = []


def measured(y, depth):
    fields = inspect.currentframe().f_back.f_locals
    sha = hashlib.sha256(y.astype("<i4").tobytes()).hexdigest()
    draws.append(dict(bp=fields["width"],iteration=fields["rep"],mark=fields["label"],
                      n=y.shape[0],samples=y.shape[1],sha256=sha))
    return changes(y,depth)


m.changes = measured
m.thinning(raw,panels)
pd.DataFrame(draws).to_csv(out/"thin.tsv",index=False,sep="\t")
print(len(arrays),"error distributions,",len(draws),"sets of counts")
