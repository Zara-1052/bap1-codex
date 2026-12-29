"""Replay paired-side choices and capture each fit before averaging. Verification only."""
import os
import inspect
from pathlib import Path
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_SIDE_REPLAY"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response "
    "side_refit side_dna side_evidence window_rna window_rna_test side_adjusted")
f = scratch / "fragment_quant.py"
source = f.read_text()
assert source.count("DEST.mkdir(exist_ok=True)") == 1
f.write_text(source.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
import side_response as s
import side_refit as refit
import side_adjusted as extra
from branches import weigh as fit

records = []
d, raw, k36 = s.prepare(s.matched("primary"))
index = pd.Index(d.landmark)
d[["landmark", "chrom", "center"]].to_csv(out/"sites.tsv", sep="\t", index=False)
for band, y in k36.items():
    y.ravel(order="F").astype("<f8").tofile(out/(band+".bin"))


def capture(target, design):
    frame = inspect.currentframe().f_back
    a = frame.f_locals
    k = len(records)
    scope = frame.f_back.f_locals.get("scope", frame.f_back.f_locals.get("label", "complete"))
    hi, lo, check = fit(target, design)
    i = index.get_indexer(a["d"].landmark)
    assert (i >= 0).all()
    use = a["use"]
    columns = ",".join(design.columns)
    records.append(dict(fit=k, series=series, scope=scope, columns=columns, **a["key"]))
    # Preserve order, orientation and full overlap weight in a fixed
    # column order. A single signed column suffices for the two arms.
    y = np.column_stack([i[use]+1, target, hi+lo, a["score"][use], a["verify"][use]])
    y.T.astype("<f8").tofile(out/f"{k}.bin")
    return hi, lo, check


s.weigh = capture
series = "response"
s.run()
series = "refit"
refit.scenarios(d.copy(), k36)
series = "adjusted"
extra.test(d.copy(), raw, k36)
pd.DataFrame(records).to_csv(out / "terms.tsv", index=False, sep="\t")
print("Independent fits and selected assignments", len(records), sum(r["used"] for r in records))

