"""From research/R with Astra Python -B.
Use the original Viterbi routine and block-aggregation statements on
the retained four-digit likelihood and donor inputs. Extract only the
two needed definitions, with all output going into the R verification tree.
"""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path("../reviews/opus_audit/snp_blocks")
out=Path("verification/rna/iterations/67_blocks")
out.mkdir(exist_ok=False)
code=(root/"code/call_blocks.py").read_text()
v=code[code.index("def viterbi("):code.index("def main(")]
aggregate=code[code.index("        # blocks = runs"):code.index("        nb = sum(")]
exec(v)
exec("def combined(Wt,lib,allblk):\n"+aggregate)
w=pd.read_table(root/"results/windows.tsv.gz")
blocks=[]
paths=[]
for lib,lab in w.groupby("lib",sort=False):
    data=lab.copy()
    for chr,x in data.groupby("chrom",sort=False):
        ll=np.column_stack((np.zeros(len(x)),x.het_vs_B6,x.het_vs_B6+x.hom_vs_het))
        dose=viterbi(ll,40)
        assert (dose==x.dose).all(), (lib,chr)
        paths.extend(dose)
    combined(data,lib,blocks)
assert len(paths)==len(w)
print(len(paths),"integer states reproduced")
pd.DataFrame(blocks).to_csv(out/"conditional.tsv",sep="\t",float_format="%.17g",index=False)
print(len(blocks),"blocks combined from retained rounded windows")
