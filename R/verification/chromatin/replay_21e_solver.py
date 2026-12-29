"""Verify historical numerical stopping, separately from the R fit.

The data come from the preceding R export, never from a stored result.
Only the archived feature function definitions and the diagnostic's
in-memory loop are executed. No original import or output path is used.
"""
from pathlib import Path
import hashlib
import contextlib
import io
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

directory = Path(sys.argv[1])
study = Path("../investigations/asymmetry")
balance = study / "balance.py"
diagnostic = study / "check_support.py"
for path in (balance, diagnostic):
    print(path,hashlib.sha256(path.read_bytes()).hexdigest())
columns = (directory / "names.txt").read_text().splitlines()
source = np.fromfile(directory/"historical.bin",dtype="<f4").reshape(len(columns),-1).T
data = pd.DataFrame(source,columns=columns)
scope = {"np":np,"pd":pd,"d":data,"LogisticRegression":LogisticRegression,
         "ANCHORS":["atac","ac","ub","z","zub","zac","me3","k36me2","k36me3","ring"]}
text = balance.read_text()
helpers = text[text.index("def diff_mean("):text.index("def weight(")]
loop = diagnostic.read_text()
loop = loop[loop.index("for split in "):]
for code in (helpers,loop):
    assert "import " not in code and ".to_csv(" not in code and "open(" not in code
exec(helpers,scope)
stream = io.StringIO()
with contextlib.redirect_stdout(stream):
    exec(loop,scope)
report = stream.getvalue()
print(report)
results = []
for line in report.splitlines():
    fields = line.split()
    if len(fields)!=17 or fields[0] not in ("A","B"):
        continue
    results.append(dict(chip_split=fields[0],model="baseline" if fields[1]=="None" else
                        ("baseline_DNA" if fields[2]=="0" else "other_marks"),
                        penalty=float(fields[3]),ESS_replay=float(fields[5]),
                        residual_replay=float(fields[15]),worst_replay=fields[16]))
replayed = pd.DataFrame(results)
assert len(replayed)==18
previous = pd.read_csv("verification/chromatin/21e_separation.tsv",sep="\t")
joined = previous.merge(replayed,on=["chip_split","model","penalty"],validate="one_to_one")
joined["ess_replay_gap"] = joined.ESS_replay-joined.ESS_prior
joined["residual_replay_gap"] = joined.residual_replay-joined.residual_prior
joined.to_csv("verification/chromatin/21e_optimizer_replay.tsv",sep="\t",index=False)
print("Historical backend maximum ESS residual", joined.ess_replay_gap.abs().max(),
      "maximum imbalance residual", joined.residual_replay_gap.abs().max())
