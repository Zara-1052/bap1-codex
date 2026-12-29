"""From research/R in Astra Python -B.
Repeat animals.py with the exact retained scores, capture full-precision
effects, observed confidence masks, references and all label assignments.
A second branch changes the documented coverage variable and threshold.
The exact old script was overwritten, so this tests one change only.
"""
from pathlib import Path
import sys
import numpy as np
root=Path("../reviews/opus_audit/snp_blocks")
original=(root/"code/animals.py").read_text()
base=Path("verification/rna/iterations/67_animals")
base.mkdir(exist_ok=False)
for variant in ("shared","all_union"):
    out=base/variant
    out.mkdir()
    sys.argv=["animals.py",str(root/"results/libraries.tsv"),str(root/"results/windows.tsv.gz"),str(out)]
    code=original.replace('float_format="%.4g"','float_format="%.17g"').replace('float_format="%.3g"','float_format="%.17g"')
    code=code.replace('    n = len(libs_)','''    Dc.to_csv(odir / "confidence.tsv.gz",sep="\\t")
    D.to_csv(odir / "measured.tsv.gz",sep="\\t")
    R.to_csv(odir / "depth.tsv.gz",sep="\\t")
    n = len(libs_)''')
    code=code.replace('    minp = []','    minp = []\n    draws = []')
    code=code.replace('        lab = rng.permutation(labels)','        lab = rng.permutation(labels)\n        draws.append(lab=="mut")')
    code=code.replace('    minp = np.array(minp)','    np.save(odir / "labels.npy",np.array(draws))\n    minp = np.array(minp)')
    if variant=="all_union":
        code=code.replace("W.shared_site_reads < MIN_SHARED","W.reads_all_sites < 20")
    print(variant,flush=True)
    exec(compile(code,"animals.py","exec"),{"__name__":"__main__"})
