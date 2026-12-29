"""Restore optional region sets from isolated source functions, not from R fits.

Run with the astra Python and a new BAP1_REGIONAL_REPLAY scratch folder.
The three additional populations were coded but were not in the original main call.
"""
from pathlib import Path
import os
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_REGIONAL_REPLAY"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures regional_match")
from regional_measures import matched, descriptive

for group in ("gain", "other", "public"):
    d = matched(group)
    print(group, len(d), flush=True)
    descriptive(d, group)
    for name in (f"regional_summary_{group}.tsv.gz", f"regional_correlations_{group}.tsv"):
        (out / name).write_bytes((scratch / name).read_bytes())
    del d
