"""Independent eligibility and failure receipts for regional matches. Verification only."""
from pathlib import Path
import os
import inspect
import pandas as pd
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_REGIONAL_MATCH"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
                          "regional_match events fragment_quant raw_stats")
f = scratch / "fragment_quant.py"
source = f.read_text()
assert source.count("DEST.mkdir(exist_ok=True)") == 1
f.write_text(source.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
import regional_match as regional
from branches import weigh as fit

records = []
members = []


def capture(target, design):
    here = inspect.currentframe().f_back.f_locals
    label = here["label"]
    x = here["x"]
    if label["model"] == "unadjusted":
        members.append(pd.DataFrame(dict(score=label["score"], scope=label["scope"],
            landmark=x.landmark, value=x[label["score"]], high=target)))
    records.append(dict(**label, n=len(x), columns=",".join(design.columns)))
    return fit(target, design)


regional.weigh = capture
regional.run()
pd.concat(members).to_csv(out / "members.tsv.gz", index=False, sep="\t")
pd.DataFrame(records).to_csv(out / "terms.tsv", index=False, sep="\t")
(out / "balance.tsv").write_bytes((scratch / "regional_balance.tsv").read_bytes())
print(len(records), "regional matching attempts", sum(map(len, members)), "selected sites")
