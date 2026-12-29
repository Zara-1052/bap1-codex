"""Capture each library and chromosome deletion in the original side decomposition."""
import os
import ast
from pathlib import Path
import pandas as pd
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_SIDE_OMISSIONS"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response "
    "side_inference side_evidence side_contribution me1_within me1_blocks coding_joint "
    "within_contribution within_influence")
f = scratch / "fragment_quant.py"
source = f.read_text()
assert source.count("DEST.mkdir(exist_ok=True)") == 1
f.write_text(source.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
# Keep only the needed constants in me1_blocks and the interval
# function in coding_joint. This avoids unrelated mask and alignment
# imports. Neither module supplies the records being tested.
f = scratch / "me1_blocks.py"
src = f.read_text()
f.write_text("\n".join(line for line in src.splitlines() if line.startswith(("WIDTH=", "MODES=", "from side_response import K36_ALL"))))
f = scratch / "coding_joint.py"
src = f.read_text()
node = next(n for n in ast.parse(src).body if isinstance(n,ast.FunctionDef) and n.name=="interval")
f.write_text("import numpy as np\nfrom scipy.stats import t as student\n"+ast.get_source_segment(src,node))
import side_contribution as side
from within_contribution import records, METRICS

retained = []


def capture(label, data):
    for kind in ("jack","omit"):
        y = pd.DataFrame(data[kind],columns=METRICS)
        retained.append(y.assign(**label,kind=kind,deleted=range(len(y))))
    return records(label,data)


side.records = capture
side.side()
frames = pd.concat(retained)
print("Replayed deletions",len(frames))
frames.to_csv(out/"omissions.tsv.gz",sep="\t",index=False)
