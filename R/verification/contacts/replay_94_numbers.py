"""Recover values before formatting in the first review.

From research/R use astra: python -B verification/contacts/replay_94_numbers.py
Set BAP1_CLAIM_COPY to a fresh folder name to preserve earlier checks.
Independent of the R analysis. All reference reads come from the archived
pre-correction version, even where the current report has the same name.
"""
from pathlib import Path
import subprocess
import hashlib
import io
import os
import sys
import numpy as np
import pandas as pd

root = Path.cwd().parent
check = root/"reviews/opus_audit/factcheck/code/recompute.py"
assert hashlib.sha256(check.read_bytes()).hexdigest() == "409562d066a3cce789beb95804cdbaca600957ba5d6ea257762dc0ff494cca24"
tag = os.environ.get("BAP1_CLAIM_COPY", "94q_replay")
assert tag.replace("_", "").isalnum()
out = Path("verification/contacts")/tag
out.mkdir(exist_ok=False)
versions = dict(row.split() for row in (root/".git/filter-repo/commit-map").read_text().splitlines()[1:])
frozen = versions["9f8c7477c814db37a5a562e0ce59099696b14715"]
print(sys.version, np.__version__, pd.__version__, frozen)
files = []
records = []
reader = pd.read_csv
def frozen_table(path, *args, **kwargs):
    relative = Path(path).relative_to(root).as_posix()
    data = subprocess.check_output(["git", "--no-optional-locks", "-c", "gc.auto=0", "-C",
                              str(root), "cat-file", "blob", f"{frozen}:{relative}"],
                              env=dict(os.environ, GIT_NO_LAZY_FETCH="1"))
    if relative.endswith(".gz"):
        kwargs["compression"] = "gzip"
    files.append(dict(file=relative, sha256=hashlib.sha256(data).hexdigest(), size=len(data)))
    return reader(io.BytesIO(data), *args, **kwargs)

# The raw arrays reach chk() before the original fixed precision print.
def capture(cid, values, stated, digits):
    assert len(values) == len(stated)
    for i, (value, target) in enumerate(zip(values, stated), 1):
        records.append(dict(id=cid, component=i, then=value, stated=target, digits=digits))

program = check.read_text()
line = "    st = np.atleast_1d(np.asarray(stated, dtype=float))"
assert program.count(line) == 1 and program.count(".to_csv(") == 1
program = program.replace(line, line + "\n    capture(cid, vals, st, digits)")
pd.read_csv = frozen_table
sys.argv = [str(check), str(out/"recompute.tsv")]
context = dict(capture=capture, __name__="__main__")
exec(compile(program, str(check), "exec"), context)
pd.read_csv = reader
# These four textual diagnostics bypassed chk() in the original.
for cid, data in [
    ("lab_vs_depth_ratio", list(context["ratios"].values())),
    ("summit_profile", [context["sz"][k] for k in ["center", "flank", "mid", "far"]]),
    ("p12_me3_weak_ip", [context["p12m"][k].mean() for k in
            ["quiet", "me3_only", "bivalent", "ov_down", "active", "ub_other", "flank", "ov_up"]]
                          + context["p12m"].quiet.tolist()),
    ("panelB_vs_text", [context[k][j] for k in ("pb", "q") for j in ("5-10kb", ">500kb")])]:
    for i, value in enumerate(data, 1):
        records.append(dict(id=cid, component=i, then=value, stated=None, digits=None))
own = context["own"]
own.to_csv(out/"map_rna_own.tsv", sep="\t", index=False)
row = own[(own["map"] == "inter") & (own["genes"] == "no own ub-up within 5 kb")]
assert len(row) == 1
capture("map_rna_own", [row.coef.iloc[0], row.se.iloc[0]], [-.05, .05], 2)
pd.DataFrame(records).to_csv(out/"values.tsv", sep="\t", index=False)
pd.DataFrame(files).to_csv(out/"files.tsv", sep="\t", index=False)
print(len(files), "recorded inputs", len(records), "components")

# Reproduce the earlier print failure at the negative precision without
# replacing the original code. Corrected script already verified above.
try:
    format(3650., "+.-1f")
except ValueError as error:
    print(type(error).__name__, str(error))
    assert "missing precision" in str(error)
else:
    raise AssertionError("negative precision was accepted")
