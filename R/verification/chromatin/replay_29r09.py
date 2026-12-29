"""Verification-only restoration of RING1B chromosome refits and fixed omissions.

Set BAP1_RING_REPLAY to a fresh directory in private scratch. Run from research/R
with astra Python. Check its numerical inputs using check_29r09_replay.R.
"""
import os
from pathlib import Path
import inspect
import pandas as pd
from replay_29_panels import retained_panels, scratch

out = Path(os.environ["BAP1_RING_REPLAY"])
out.mkdir(parents=True, exist_ok=False)
retained_panels("genes_link external_response joint events fragment_quant raw_stats ring ring_rates")
fq = scratch / "fragment_quant.py"
src = fq.read_text()
assert src.count("DEST.mkdir(exist_ok=True)") == 1
fq.write_text(src.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
raw = scratch / "ring.py"
src = raw.read_text()
line = "    for mode,m in vals.items():"
assert src.count(line) == 1
raw.write_text(src.replace(line, "    capture_masks(d,omit)\n" + line))
import ring
import ring_rates as rate

def capture_masks(d, masks):
    pd.DataFrame(dict(landmark=d.landmark, **masks)).to_csv(out / "masks.tsv.gz", index=False, sep="\t")

ring.capture_masks = capture_masks
d, values = ring.raw_data()
d = ring.overlap_ledger(d)
z = ring.influence(d, values["map30"])
ring.estimates(d, values, z)
source = rate.attach(rate.classify(rate.calibrated(rate.test_frame("all"), "all")[0], "holdout"))
fit = rate.weigh
records = []
omissions = []

def capture(y, x):
    local = inspect.currentframe().f_back.f_locals
    d = local["d"]
    missing = set(rate.AUTO).difference(d.chrom.unique())
    assert len(missing) <= 1
    omitted = next(iter(missing), "all")
    h, l, balance = fit(y, x)
    records.append(pd.DataFrame(dict(landmark=d.landmark, omitted=omitted, model=local["model"],
                                     w_new=h, w_rest=l)))
    return h, l, balance

original = rate.risk

def readout(d, model):
    result = original(d, model)
    missing = set(rate.AUTO).difference(d.chrom.unique())
    if missing:
        omissions.append(result.assign(omitted=next(iter(missing))))
    return result

rate.weigh = capture
rate.risk = readout
rate.assess_match(source)
pd.concat(records).to_csv(out / "site_weights.tsv.gz", index=False, sep="\t")
pd.concat(omissions).to_csv(out / "omission_estimates.tsv.gz", index=False, sep="\t")
print("Restored", len(records), "weights fits and", len(omissions), "omission sets")
