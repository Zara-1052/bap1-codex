"""Replay the archived numerical optimizer after independent R matching.

Read the original analysis.py. Its top level loads a public manifest and
segment counts. Only call read and fit functions. Never call its output
writer or main program. Isolate the reference working copy under TMPDIR.
"""
from pathlib import Path
import os
import runpy
import sys
import tempfile
import hashlib

import numpy as np
import pandas as pd
import scipy
sys.dont_write_bytecode = True

project = Path.cwd()
reference = project.parent / "reviews/opus_audit/me3_matching"
code = reference / "code/analysis.py"
work = Path(os.environ.get("BAP1_WORK", "/data2/codex/work"))
retained = work / "retained/opus/me3_matching_segments"
output = project / "verification/chromatin"
local = Path(tempfile.mkdtemp(dir=os.environ["TMPDIR"], prefix="me3_solver_"))
print("Reference", code, hashlib.sha256(code.read_bytes()).hexdigest(),
      "NumPy", np.__version__, "SciPy", scipy.__version__, flush=True)
text = code.read_text()
for key, replacement in [
    ("HERE = Path(__file__).resolve().parents[1]", f"HERE = Path({str(reference)!r})"),
    ('SCR = Path("/data2/codex/work/scratch/opus_audit/me3_matching")', f"SCR = Path({str(retained)!r})"),
    ('RES = HERE / "results"', f"RES = Path({str(local)!r})"),
]:
    assert text.count(key) == 1
    text = text.replace(key, replacement)
# Counting used the old release before laboratory BAMs were reprocessed.
assert (retained/"counts/H2AK119ubEarlyCtrl1.npy").exists()
copy = local / "analysis.py"
copy.write_text(text)
a = runpy.run_path(str(copy), run_name="historical_comparison")
assert a["SCR"] == retained and a["RES"] == local
rows = []
for pair in a["PAIRS"]:
    c, m, date = a["pair_info"](pair)
    x = a["covariates"](pair, heldout=True)
    for label, restricted in [("active", False),("active_acpeak", True)]:
        for name, control in [("none",0),("invariant",3)]:
            first = a["group_idx"](4,1,restricted)
            second = a["group_idx"](4,control,restricted)
            fit = a["matched_excess"](pair,x,first,second,a["CNT"][m],a["CNT"][c],a["TOT"][m],a["TOT"][c])
            rows.append(dict(pair=pair, contrast=f"{label}:up-vs-{name}",
                             **{key:fit[key] for key in ["converged","n_iter","max_std_gap","ess_comp","excess_adj"]}))
            print(rows[-1],flush=True)
df = pd.DataFrame(rows)
earlier = pd.read_csv(reference/"results/matched_excess.tsv",sep="\t").query("method=='ebal'")
calculated = pd.read_csv(project/"23_active_domains/tables/historical/matched_excess.tsv",sep="\t").query("method=='ebal'")
table = df.merge(earlier[["pair","contrast","converged","max_std_gap","excess_adj"]],
                 on=["pair","contrast"],suffixes=("_replay","_archive"),validate="one_to_one")
table = table.merge(calculated[["pair","contrast","max_std_gap","excess_adj"]],
                    on=["pair","contrast"],validate="one_to_one")
table["flag_agrees"] = table.converged_replay == table.converged_archive
table["R_minus_replay"] = table.excess_adj-table.excess_adj_replay
table.to_csv(output/"23b_optimizer_replay.tsv",sep="\t",index=False)
print("Reproduced stopping flags", table.flag_agrees.sum(), "of", len(table),
      "maximum absolute R vs historical effect difference", table.R_minus_replay.abs().max(), flush=True)
