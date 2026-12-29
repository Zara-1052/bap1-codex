"""Reference-only selection records omitted by claim2_activity.py.
Run in research/R with the astra interpreter. Keep the reference away from
the numbered R scripts. This uses only the archived input and count files.
"""
from pathlib import Path
import os
import pandas as pd
import numpy as np
from scipy.stats import pearsonr

ref = Path("../reviews/opus_redteam/results")
data = Path("../investigations")
counts = Path(os.getenv("BAP1_WORK", "/data2/codex/work")) / "scratch/opus/redteam/counts"
out = Path("verification/chromatin/fields")

samples = pd.read_csv(ref / "claim2_fragment_length_by_library.tsv", sep="\t", index_col="srr")
el = pd.read_csv(data / "temporal_order/results/element_effects.tsv.gz", sep="\t", index_col=0)
el = el[el.base_ok].copy()
bound = el.index.str.extract(r"^chr\d+:(\d+)-(\d+)$")
el["width"] = bound[1].astype(int).to_numpy() - bound[0].astype(int).to_numpy()
el["ac_density"] = el.ctrl_adult_ac_cpm / (el.width/1000.)
el["ac_cpm_decile"] = pd.qcut(el.ctrl_adult_ac_cpm, 10, labels=False) + 1
el["ac_density_decile"] = pd.qcut(el.ac_density, 10, labels=False) + 1
el["ac_density_quintile"] = pd.qcut(el.ac_density, 5, labels=False) + 1
el["width_tertile"] = pd.qcut(el.width, 3, labels=["narrow", "mid", "wide"])
cols = ["width", "ctrl_adult_ac_cpm", "ac_density", "ac_cpm_decile", "ac_density_decile",
        "ac_density_quintile", "width_tertile"]
el[cols].to_csv(out / "28r05_assignments.tsv.gz", sep="\t")
print("Base", len(el), "rows")
groups = []
for dates in [["2023-09-27", "2024-07-25"], ["2024-01-03", "2025-05-14"]]:
    eligible = samples[(samples.mark=="H2AK119ubLate") & (samples.genotype=="ctrl") & samples.date.isin(dates)]
    def body(s):
        x = pd.read_csv(counts / f"elem_{s}.tsv.gz", sep="\t", index_col="id").loc[el.index]
        return x[["body_sub", "body_mono", "body_di"]].sum(axis=1)
    def total(s):
        return pd.read_csv(counts / f"tot_{s}.tsv", sep="\t").readable_total.iloc[0]
    level = sum(body(s) for s in eligible.index)/sum(total(s) for s in eligible.index)/(el.width/1000)
    ranks = level.rank(method="first")
    groups.append(pd.DataFrame({"split":"|".join(dates), "initial_share_per_kb":level,
             "initial_rank": ranks, "ctrl_ub_tertile":pd.qcut(ranks,3,labels=["low","mid","high"]),
             "ac_density_quintile":el.ac_density_quintile}))
print("Initial", sum(len(x) for x in groups), "assignments")
pd.concat(groups).to_csv(out / "28r06_assignments.tsv.gz",sep="\t")
pairs = pd.read_csv(ref / "claim2_library_pairs.tsv",sep="\t")
rows = []
for field in ["all_elements_all","top_minus_bottom_all","all_elements_mono","top_minus_bottom_mono"]:
    b = np.polyfit(pairs.d_sub,pairs[field],1)
    rows.append(dict(measure=field,r=pearsonr(pairs.d_sub,pairs[field])[0],intercept=b[1],slope=b[0]))
pd.DataFrame(rows).to_csv(out / "28r07_regressions.tsv",sep="\t",index=False)
print("Regression summaries",len(rows))
