"""From research/R with Astra Python -B.
Evaluate original downstream regional code on retained window totals.
Extracted site totals, masks and the exact earlier s11 source are absent.
"""
import sys
from pathlib import Path
import pandas as pd, numpy as np
audit=Path("../reviews/opus_audit/snp_blocks")
study=audit/"verify"
dest=Path("verification/rna/iterations/67_regional")
dest.mkdir(exist_ok=False)
text=(study/"code/analyze_regional.py").read_text()
for case in ("k6","s11","first"):
    source=study/"results"/("" if case=="first" else case)
    raw=pd.read_table(source/"window_calls.tsv.gz")
    terms=["lib","chrom","mb","a","nn","nalt","n"]
    Wd=raw[terms].copy()
    Wd["nq"]=raw.nn if case=="first" else raw.nq
    out=dest/case
    out.mkdir()
    STAT="k6" if case=="k6" else "s11"
    capture=text[:text.index("def main(")]
    capture+='def measure(out,Wd,STAT):\n'
    capture+=text[text.index("    L = pd.read_csv"):text.index("    C, U = load")]
    capture+='    sh=Wd.copy()\n    winners=[]\n'
    capture+=text[text.index('    Wd["alt_frac"]'):text.index('    # --- window 49 detail')]
    capture=capture.replace('        r = dict(mb=mb)','        winners.append(x)\n        r = dict(mb=mb)')
    capture=capture.replace('float_format="%.4g"','float_format="%.17g"').replace('float_format="%.3g"','float_format="%.17g"')
    capture+='''    pd.concat(winners).to_csv(out/"deepest.tsv",sep="\\t",index=False,float_format="%.17g")
    J.to_csv(out/"agreement.tsv",sep="\\t",index=False,float_format="%.17g")
'''
    env={}
    exec(compile(capture,"analyze_regional.py","exec"),env)
    env["measure"](out,Wd,STAT)
    print(case,"retained regional",len(Wd),flush=True)
# The original segment export retains the capped fraction, not the
# capped ALT numerator. Test classification and sample selection only.
gap=(study/"code/gap_per_library.py").read_text()
raw=pd.read_table(study/"results/gap_44_49_per_library.tsv",usecols=["lib","segment","alt","reads","alt_frac_capped","reads_capped"])
labels=pd.read_table(audit/"results/libraries.tsv").set_index("lib").genotype
animals=pd.read_table(audit/"results/animals.tsv")
lookup={lib:r.animal for r in animals.itertuples() for lib in r.libraries.split(",")}
raw["animal"]=raw.lib.map(lookup)
raw["genotype"]=raw.lib.map(labels)
gap=gap[:gap.index("W = Path")]+gap[gap.index('R["call"] ='):]
gap=gap.replace("    t = x.groupby","    selected.append(x)\n    t = x.groupby")
gap+='\npd.concat(selected).to_csv(out/"gap_deepest.tsv",sep="\\t",index=False,float_format="%.17g")\n'
sys.argv=["gap_per_library.py","unused",str(dest/"gap_calls.tsv")]
exec(compile(gap,"gap_per_library.py","exec"),dict(R=raw,selected=[],out=dest))
