"""From research/R with Astra Python -B.
Replay summarize.py and the portions of stats.py whose inputs survived.
Record excluded lines explicitly. The blocks and windows retain four digits.
"""
import os, sys, shutil
from pathlib import Path
import numpy as np
import pandas as pd
os.environ["MPLCONFIGDIR"]=str(Path(os.environ["TMPDIR"])/"mpl67")
os.environ["MPLBACKEND"]="Agg"
study=Path("../reviews/opus_audit/snp_blocks")
old=study/"results"
out=Path("verification/rna/iterations/67_summary")
out.mkdir(exist_ok=False)
for name in ("libraries.tsv","windows.tsv.gz","blocks.tsv","window_genotype_tests.tsv.gz",
             "b6n_private_sites_by_library.tsv","sex_idxstats.tsv","flox_cre_atac.tsv",
             "pairwise_concordance.tsv","animal_dosage.tsv.gz","animals.tsv"):
    shutil.copyfile(old/name,out/name)
script=(study/"code/summarize.py").read_text()
script=script.replace('float_format="%.3g"','float_format="%.17g"').replace('float_format="%.4g"','float_format="%.17g"')
script=script.replace('    cmap = ListedColormap','''    np.save(F/"dose.npy",M)
    pd.DataFrame(dict(lib=libs)).to_csv(F/"order.tsv",sep="\\t",index=False)
    pd.DataFrame(dict(chrom=CHROMS,first=[offs[c] for c in CHROMS],length=[chrom_len[c] for c in CHROMS])).to_csv(F/"chromosomes.tsv",sep="\\t",index=False)
    cmap = ListedColormap''')
script=script.replace('    rho = spearmanr','    J.to_csv(R/"joined.tsv",sep="\\t",index=False,float_format="%.17g")\n    rho = spearmanr')
env=dict(__name__="isolated")
exec(compile(script,"summarize.py","exec"),env)
env["main"](out,out/"image")
print("stats.py: unavailable S, non-REF/non-ALT and 129-specific base counts retained only as published.",flush=True)
# S-dependent work is explicitly excluded. Supply other-base rates
# at publication precision only. Identity, dosage and Cre use the
# same inputs as the original calculation.
text=(study/"code/stats.py").read_text()
def substitute(start,end,new):
    global text
    i=text.index(start)
    j=text.index(end,i)
    text=text[:i]+new+text[j:]
substitute("    S = np.load","    L = pd.read", "")
substitute('    keep = ~S[','    BG = pd.DataFrame','    oth = pd.read_table(old/"background_by_library.tsv",index_col=0).other_base_rate\n')
substitute("    b6n = np.uint16","    P = pd.read","")
substitute('    near = priv','    ps = N.groupby','    N = pd.read_table(old/"b6n_sites_near_bap1.tsv")\n')
substitute('    b129 = 0','    say(f"[5] reads at','    Pw = pd.read_table(old/"bap1_power_by_library.tsv")\n')
text=text.replace('float_format="%.5g"','float_format="%.17g"').replace('float_format="%.4g"','float_format="%.17g"')
text=text.replace('    say(f"[4] B6N ctrl vs mut','    pd.DataFrame([dict(p=mannwhitneyu(m,c).pvalue)]).to_csv(R/"b6n_p.tsv",sep="\\t",index=False,float_format="%.17g")\n    say(f"[4] B6N ctrl vs mut')
text=text.replace('        q = b.alt_frac.quantile','''        pd.DataFrame(dict(prob=[.1,.5,.9],alt=b.alt_frac.quantile([.1,.5,.9]).to_numpy(),off=b.offdonor_alt_frac.quantile([.1,.5,.9]).to_numpy())).to_csv(R/f"quantiles_{st}.tsv",sep="\\t",index=False,float_format="%.17g")
        q = b.alt_frac.quantile''')
env=dict(__name__="isolated",old=old)
exec(compile(text,"stats.py","exec"),env)
env["main"](None,None,out)
