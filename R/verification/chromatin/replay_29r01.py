"""Restore the membership matrices for the raw contrasts and earlier RING1B rates.

Run with astra Python, TMPDIR in private scratch and BAP1_RAW_REPLAY a fresh
path. No original program or output is overwritten. The copied driver reads
the retained count arrays and writes its intermediate tables only in TMPDIR.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from replay_29_panels import retained_panels, P, scratch

out = Path(os.environ["BAP1_RAW_REPLAY"])
out.mkdir(parents=True, exist_ok=False)
retained_panels("genes_link external_response joint events fragment_quant raw_stats ring ring_rates")
# The original importer attempts to create a directory in retained data.
# Require that pre-existing input tree without creating it.
fq = scratch / "fragment_quant.py"
src = fq.read_text()
assert src.count("DEST.mkdir(exist_ok=True)") == 1
fq.write_text(src.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
earlier = (P / "logs/ring_initial.py.txt").read_bytes()
(scratch / "initial_ring.py").write_bytes(earlier)
raw = scratch / "raw_stats.py"
code = raw.read_text()
marker = "                joint=h&(d.k36==1)\n"
assert code.count(marker) == 1
raw.write_text(code.replace(marker, marker + "                capture(mode,definition,scope,v,h,joint)\n"))
import raw_stats as rs
import initial_ring
import ring

d = rs.classify(rs.calibrated(rs.test_frame("all"), "all")[0], "holdout")
weights = rs.groups(d)
pd.concat([pd.DataFrame(dict(group=k, landmark=d.landmark, upper=h, lower=l))
           for k, (h, l) in weights.items()]).to_csv(out / "weights.tsv.gz", sep="\t", index=False)
early = []


def capture(mode, definition, scope, v, h, joint):
    early.append(pd.DataFrame(dict(mode=mode, definition=definition, scope=scope, landmark=d.landmark,
                                   score=v, above=h, joint=joint)))


rs.capture = capture
rs.test_early(d, *rs.matrices("early", d))
pd.concat(early).to_csv(out / "early.tsv.gz", sep="\t", index=False)
print("early assignment rows", sum(map(len, early)), "weight rows", len(weights) * len(d))
data, arrays = initial_ring.raw_data()
table = initial_ring.overlap_ledger(data)
initial_ring.summary(table)
(scratch / "ring_rates.tsv").rename(out / "initial_ring_rates.tsv")
current, signals = ring.raw_data()
assert current.equals(data.drop(columns=[k for k in data if k not in current]))
assert all(np.array_equal(signals[k], arrays[k]) for k in signals)
print("Initial and later unmasked directions and raw measurements identical", len(current))
