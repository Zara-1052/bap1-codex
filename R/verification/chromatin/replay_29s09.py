"""Unrounded paired CG and variant inputs before the original 8-digit export."""
from pathlib import Path
import os
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_SIDE_DNA"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_dna")
f = scratch / "fragment_quant.py"
source = f.read_text()
assert source.count("DEST.mkdir(exist_ok=True)") == 1
f.write_text(source.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
import side_dna as s


def capture(table, path, **kwargs):
    print(path.name, table.shape, kwargs)
    table.to_csv(out/path.name, sep="\t", index=False, na_rep="NA")


s.write = capture
s.side_inputs()
