"""Read individual paired-site changes before aggregation. Verification only."""
import os
from pathlib import Path
import inspect
import pandas as pd
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_SIDE_SITES"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_inference side_sites")
f = scratch / "fragment_quant.py"
source = f.read_text()
assert source.count("DEST.mkdir(exist_ok=True)") == 1
f.write_text(source.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
import side_sites as s
original = s.table
records = {}


def record(z, values, conditions):
    panel = inspect.currentframe().f_back.f_locals["mode"]
    result, slopes = original(z, values, conditions)
    rows = z[["region", "split", "landmark"]].assign(**slopes)
    records.setdefault(panel, []).append(rows)
    return result, slopes


s.table = record
for mode in ("plot", "raw"):
    s.summarize(mode)
for name, entries in records.items():
    table = pd.concat(entries)
    print("Direction checks", name, len(table))
    table.to_csv(out / (name+".tsv.gz"), sep="\t", index=False)

