"""Recover transient site memberships and model inputs from the final audit version.

From research/R with the original astra interpreter run
python -B verification/contacts/replay_93e.py

Set BAP1_REVIEW_COPY to an unused folder name in verification/contacts for
another run. All original writes go to the fresh destination. Read-only
inputs are the audit programs, releases and referenced work arrays.
"""
from pathlib import Path
import hashlib
import os
import sys
import numpy as np
import pandas as pd
import scipy

root = Path.cwd()
path = root.parent/"reviews/opus_audit/astra_unreviewed/code/cerebellar_dnmt_recompute.py"
checksum = hashlib.sha256(path.read_bytes()).hexdigest()
assert checksum == "5545d43ae7f5f7de12e8f1c06fba1ac1d0e68589aa37ab4b10496d281085dee6"
print(sys.version, np.__version__, pd.__version__, scipy.__version__, flush=True)
print(path, checksum, flush=True)
tag = os.environ.get("BAP1_REVIEW_COPY", "93e_replay")
assert tag.replace("_", "").isalnum()
out = root/"verification/contacts"/tag
out.mkdir(exist_ok=False)
text = path.read_text()
output = 'OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"'
assert text.count(output) == 1
text = text.replace(output, f"OUT = {str(out)!r}")
assert str(path.parent.parent/"results") not in text

def add_after(statement, additional):
    global text
    assert text.count(statement) == 1, statement
    text = text.replace(statement, statement + "\n" + additional)

# Preserve the full set of eligible 500 bp positions and all original
# classifications. Retain the paired site coordinate in the regression data.
add_after('    okcode = (codes >= 0) & (shifted >= 0)', '''
    captures = {"position": pos, "good": good["big"], "little": good["little"],
                "okcode": okcode, "codes": codes, "shifted": shifted,
                "start": ub[prim_clean], "n": nper[prim_clean], "wide": prim_wide[prim_clean]}
    for screen, groups in labels.items():
        for key, flag in groups.items():
            captures[key + screen] = flag[prim_clean]
    np.savez_compressed(f"{OUT}/{chrom}.npz", **captures)
    print(chrom, len(pos), len(captures["start"]), flush=True)''')
add_after('                    sel = m & obs.any(1)', '''
                    if g == "all_clean" and s == "11":
                        np.savez_compressed(f"{OUT}/{chrom}_{lib}.npz", position=pos[sel],
                                            T=dT[sel], modified=p[sel], coverage=n[sel])''')
marker = "dict(chrom=chrom, screen=s, lib=lib, y=y,"
assert text.count(marker) == 1
text = text.replace(marker, marker + " position=pos[both],")
add_after("rec = pd.DataFrame(recs)", 'rec.to_csv(f"{OUT}/totals.tsv", sep="\\t", index=False)')
add_after("D = pd.concat(dyad_rows)", 'D.to_csv(f"{OUT}/paired.tsv.gz", sep="\\t", index=False)')
add_after('loo = np.array([slopes(D, c)[1] for c in chroms])',
          'pd.DataFrame(dict(chrom=chroms, effect=loo)).to_csv(f"{OUT}/leave_out.tsv", sep="\\t", index=False)')

exec(compile(text, str(path), "exec"), {"__name__": "__main__"})
print("Wrote redirected checks in", out)
