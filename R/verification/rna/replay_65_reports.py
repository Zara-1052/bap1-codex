"""Trace the histone report audit on retained lab inputs in a fresh directory."""
from pathlib import Path
import os,sys
import pandas as pd
import numpy as np
work = Path(os.environ["TMPDIR"])/"histone65_mpl"
work.mkdir(exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(work)
source = Path("../reviews/opus_audit/diffbind_runs")
out = Path("verification/rna/iterations/65_reports")
out.mkdir(exist_ok=False)

def launch(path, args, changes=None):
    text = path.read_text()
    if changes:
        for original,replacement in changes:
            assert text.count(original)==1, original
            text=text.replace(original,replacement)
    sys.argv = [str(path)]+list(map(str,args))
    exec(compile(text,str(path),"exec"),dict(__name__="__main__",destination=out))

line="    rows.append(r)"
capture="""    snapshot = d.copy()
    snapshot['sig'] = sig
    snapshot.to_csv(destination/(label+'.tsv.gz'),sep='\\t',index=False,float_format='%.17g')
    rows.append(r)"""
launch(source/"code/inventory.py",[out/"inventory.tsv"],[(line,capture)])
line='    ov = ov.drop_duplicates(subset=["chr_a","start_a","end_a"])'
capture="""    ov['first'] = ~ov.duplicated(['chr_a','start_a','end_a'])
    ov.to_csv(destination/(a+'_pairs.tsv.gz'),index=False,sep='\\t')
    ov = ov.drop_duplicates(subset=["chr_a","start_a","end_a"])"""
launch(source/"verify/code/v_direction.py",[out/"direction.tsv"],[(line,capture)])
launch(source/"code/same_consensus_pairs.py",[])
line='    d["in_ac"] = bf.count_overlaps(d[["chrom","start","end"]], ac)["count"].values>0'
capture=line+"""
    d[['chrom','start','end','in_me3','in_ac']].to_csv(destination/(k+'_flags.tsv.gz'),index=False,sep='\\t')"""
launch(source/"verify/code/v_hetero.py",[out/"hetero.tsv"],[(line,capture)])
line='    frac = cov["coverage"].values/(d.end-d.start).clip(lower=1).values'
capture=line+"""
    cov.to_csv(destination/(k+'_state.tsv.gz'),index=False,sep='\\t')"""
launch(source/"verify/code/v_hetero_chromhmm.py",[out/"state.tsv"],[(line,capture)])
print("Recovered every tested interval, overlap and heterochromatin assignment.")
