"""Astra python -B verification/rna/replay_65gd_common.py from research/R.
Apply the independent, unchanged local estimation functions to the August
measurements on the newly added exact intersection of the two releases."""
from pathlib import Path
import os,sys
import numpy as np
import pandas as pd
root=Path.cwd()
research=root.parent
sys.path.insert(0,str(research/"reviews/opus_audit/gst_runs/code"))
os.environ.update(RESEARCH=str(research),REPOS="/data2/codex/repos",WORK="/data2/codex/work")
import local_gst as g
base=root/"verification/rna/iterations/gst"
out=base/"common_gst"
out.mkdir(exist_ok=False)
feb=pd.read_table(base/"local_review/local_genes_feb_lab.tsv.gz")
aug=pd.read_table(base/"handoffs/aug_annotated.tsv.gz",quoting=3,low_memory=False)
z=g.universe()
n,gain=g.local_flags(z,aug)
z["n_local_clean"]=n
z["gain_local"]=gain
q=z[(n>0)&z.gene.isin(feb.gene)]
records=[]
original=g.check.estimands
def capture(d,a,b,columns):
    answer=original(d,a,b,columns)
    missing=set(g.AUTO)-set(d.chrom)
    records.append(dict(table="aug_restricted_to_feb_local",strata="+".join(columns) or "none",
              omitted=next(iter(missing),"none"),**dict(zip(
              ["gain_coord","n_gain","rest_coord","n_rest","pct_gain","pct_rest","gap_pp","log_odd","n_strata","ess_gain","ess_rest"],answer))))
    return answer
g.check.estimands=capture
estimates=pd.DataFrame(g.estimates(q,"aug_restricted_to_feb_local"))
estimates.to_csv(out/"local_gst_aug_restricted_to_feb_local.tsv",sep="\t",index=False)
q[["gene","chrom","start","end","n_local_clean","gain_local","new_joint"]].to_csv(
  out/"local_genes_aug_restricted_to_feb_local.tsv.gz",sep="\t",index=False)
pd.DataFrame(records).to_csv(out/"deletions.tsv",sep="\t",index=False)
print(estimates)
