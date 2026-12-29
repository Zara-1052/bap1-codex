# Restricted historical replay invoked by replay_37_failures.R.
# Only the documented name collisions and empty-input correlation run here.
from pathlib import Path
import ast
import hashlib
import sys
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

local = Path(sys.argv[1])
out = Path(sys.argv[2])
prior = Path("../investigations/nuclear")
measurements = pd.read_csv(local / "timing.tsv", sep="\t")
rows = []

def historical(name, code, log):
    recorded = Path("../logs", log).read_text().splitlines()[3].split()[0]
    fresh = hashlib.sha256(code.encode()).hexdigest()
    assert recorded == fresh, (name, recorded, fresh)
    ast.parse(code)
    return dict(source=name, log=log, sha256=fresh)

def failure(record, calculation, message, size):
    try:
        calculation()
    except Exception as exc:
        assert message in str(exc), repr(exc)
        rows.append({**record, "n":size, "error":type(exc).__name__, "message":str(exc)})
        print(rows[-1], flush=True)
    else:
        raise RuntimeError("Pre-fix statement unexpectedly succeeded")

# All primary settings were retained except the two attribute lookups.
s = (prior / "trajectory.py").read_text()
s = s.replace("tmp.groupby('group')['level']", "tmp.groupby('group').level")
s = s.replace("f.groupby('group')['feature']", "f.groupby('group').feature")
r = historical("trajectory.py", s, "nuclear_time.log")
line = next(x.strip() for x in s.splitlines() if "sub=tmp.groupby" in x)
assert line == "sub=tmp.groupby('group').level.transform(lambda s:pd.qcut(s,width,labels=False,duplicates='drop'))"
tmp = pd.DataFrame(dict(group=0, level=np.log2(measurements.loc[measurements.d8 >= .07, "d8"] + .05)))
width = 10
failure(r, lambda: exec(line, globals()), "has no attribute 'transform'", len(tmp))

s = (prior / "crossing.py").read_text().replace(".rename(columns={'strength':'log_endpoint_mean'})", "")
r = historical("crossing.py", s, "nuclear_midpoint.log")
line = next(x.strip() for x in s.splitlines() if "support.append(" in x)
assert line == "support.append(dict(**data,**dict(zip(extra.columns,w@extra.to_numpy(float)))))"
extra = np.log2(measurements[["d4","d8","d14","etv","brd","wt_brd"]] + .05)
extra.columns = ["ctrl4","ctrl8","ctrl14","KD_Etv1","KD_Brd4","P22_Brd4"]
extra["timing"] = extra.ctrl14 - extra.ctrl4
extra["time1"] = extra.ctrl8 - extra.ctrl4
extra["time2"] = extra.ctrl14 - extra.ctrl8
extra["Etv1"] = extra.ctrl8 - extra.KD_Etv1
extra["Brd4"] = extra.ctrl8 - extra.KD_Brd4
extra["strength"] = (extra.ctrl14 + extra.ctrl4)/2
extra["nref"] = measurements.nref
extra["ncg"] = measurements.ncg
extra["overlap_etv"] = measurements.etv_bound.astype(float)
extra["overlap_enh"] = measurements.inside_enh.astype(float)
w = measurements.weight.to_numpy()
data = dict(panel="lineage", adjustment="unweighted", strength="tails", activity="strong", direction=1,
            n=int((w>0).sum()), ess=1/(w@w), max_weight=w.max(), imbalance=np.nan, supported=True)
support = []
failure(r, lambda: exec(line, globals()), "multiple values for keyword argument 'strength'", data["n"])

s = (prior / "public_cross.py").read_text()
s = s[:s.index("                # Extended Data 9g")] + s[s.index("                c=matrix"):]
r = historical("public_cross.py", s, "trans_seven.log")
q = pd.read_csv("37_nuclear/historical/absent_day8.tsv.gz", sep="\t")
assert len(q) == 334 and not q.included.any()
# The archived corr function calls pearsonr first, which rejects an empty pair.
u = q.loc[q.included, "ref_ctrl"]
v = q.loc[q.included, "obs_ctrl"]
failure(r, lambda: pearsonr(u, v), "must have length at least 2", len(u))
pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
