"""From research/R with Astra Python -B. Recover original fitted scales
and contributing rows before decimal rounding. Inputs are retained
251126 realignment counts, not a re-created DiffBind sample sheet.
"""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
study=Path("../reviews/opus_audit/atac_counts/verify")
out=Path("verification/rna/iterations/64_width_fit")
out.mkdir(exist_ok=False)
text=(study/"code/v7_fit_sizefactors.py").read_text()
text=text.replace('out.to_csv(f"{V}/results/v7_fitted_sizefactors.tsv"','out.to_csv(destination/"scales.tsv"')
text=text.replace('float_format="%.5f"','float_format="%.17g"')
text=text.replace('    res[mode] = s','''    res[mode] = s
    pd.DataFrame(dict(rid=np.flatnonzero(use),ctrl=r[:len(C)],mut=r[len(C):])).to_csv(destination/f"residual_{mode}.tsv.gz",sep="\\t",index=False,float_format="%.17g")''')
exec(compile(text,"v7_fit_sizefactors.py","exec"),dict(destination=out))
script=(study/"code/v2_reads_vs_fragments.py").read_text()
sys.argv=["v2_reads_vs_fragments.py",str(out/"v2_sample_counts.tsv")]
exec(compile(script,"v2_reads_vs_fragments.py","exec"),{})
