# From research/R   /data2/codex/work/environments/astra/bin/python -B verification/rna/check_63w34.py
# Validate the original labels against the archived table and recalculate
# intervals using the independently implemented SciPy distribution.
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.stats import binom,poisson,nchypergeom_fisher
from scipy.stats.contingency import odds_ratio

base = Path("63_chromatin_identity")
audit = Path("../reviews/opus_audit/genotype_sweep_chromatin")
out = Path("verification/rna")
source = out/"iterations/63_original_full"
def table(folder,label):
    return pd.read_table(folder/(label+".tsv"),float_precision="round_trip")
data = table(source,"genotype_chromatin_full")
terms = table(base/"corrected","retention_complement")
scope = table(base/"tables","control_scope")
printed = (audit/"README.md").read_text().splitlines()

# The prose refers explicitly to the 14 entries in the short table.
a = next(i for i,line in enumerate(printed) if line.startswith("The recombined-allele fraction"))
b = next(i for i,line in enumerate(printed) if line.startswith("About 70"))
assert "pooled retention" in printed[a] and "0.11 and 0.30" in printed[a]
assert "70–90%" in printed[b]
body = [line for line in printed[a:b] if line.startswith("| ")]
assert "retention" in body[0].lower() and len(body)==5
# Parse numerical cells only. Mark names and age labels contain numbers.
pairs = []
for line in body[1:]:
    fields = [x.strip() for x in line.strip("|").split("|")]
    for i in (1,3):
        for string in fields[i].split(" / "):
            pairs.append([float(x) for x in re.findall(r"0\.\d+",string)])
prior = terms.loc[terms.policy=="historical"]
assert len(pairs)==len(prior)==14
for r,listed in zip(prior.itertuples(),pairs):
    assert listed==[round(v,2) for v in (r.retention,r.retention_lo,r.retention_hi)[:len(listed)]]
    assert listed[0]!=round(r.relative_loss,2)

# Direct membership and interval checks. Both policy variants have the
# same 248 libraries, with the recorded Cre+ control restored exactly
# once. Require exact integer cells, 1e-12 on division and other basic
# arithmetic and 1e-9 on the two independent conditional root searches.
measurements = table(base/"corrected","retention_members")
initial = table(source,"mark_levels").set_index("group")
assert set(measurements.policy)=={"historical","recorded_control"}
evidence = []
for policy,grouped in measurements.groupby("policy"):
    assert list(grouped.library)==list(data.library)
    assert list(grouped.label)==list(data.label)
    assert list(grouped.group)==list(data.group)
    assert list(grouped.core)==list(data.core)
    assert list(grouped.flank_B)==list(data.flank_B)
    eligible = data.label.isin(["ctrl","mut"]) & data.group.isin(prior.group) & ~data.excluded_from_reference
    if policy=="recorded_control":
        eligible |= data.library.eq("H2AK119ubLateCtrl3")
    assert list(grouped.included)==list(eligible)
    for row in terms.loc[terms.policy==policy].itertuples():
        d = data.loc[eligible & data.group.eq(row.group)]
        matrix = np.array([[d.loc[d.label.eq(label),k].sum() for k in ("core","flank_B")] for label in ("mut","ctrl")])
        assert np.array_equal(matrix,[[row.mut_core,row.mut_flankB],[row.ctrl_core,row.ctrl_flankB]])
        assert (d.label=="mut").sum()==row.n_mut and (d.label=="ctrl").sum()==row.n_ctrl
        ratio = matrix[0,0]*matrix[1,1]/(matrix[1,0]*matrix[0,1])
        low,high=odds_ratio(matrix.astype(int),kind="conditional").confidence_interval()
        ratios = max(abs(ratio-row.retention),abs(1-ratio-row.relative_loss))
        limits = max(abs(low-row.retention_lo),abs(high-row.retention_hi),
                     abs(1-low-row.loss_hi),abs(1-high-row.loss_lo))
        assert ratios<=1e-12 and limits<=1e-9
        if policy=="historical":
            earlier = initial.loc[row.group]
            assert abs(earlier.pooled_mut_retB-ratio)<=1e-12
            assert max(abs(earlier.lo-low),abs(earlier.hi-high))<=1e-9
        evidence.append(dict(policy=policy,group=row.group,controls=row.n_ctrl,mutants=row.n_mut,
                             max_rate_gap=ratios,max_interval_gap=limits))
assert np.array_equal(prior.group.values,terms.loc[terms.policy=="recorded_control","group"].values)
after = terms.loc[terms.policy=="recorded_control"].reset_index(drop=True)
assert list(prior.loc[prior.retention.values!=after.retention.values,"group"])==["H2AK119ub|adult|counts"]
assert [round(prior.retention.min(),2),round(prior.retention.max(),2)]==[.11,.30]
assert [round(prior.relative_loss.min(),1),round(prior.relative_loss.max(),1)]==[.7,.9]
print("14 printed retentions and",sum(len(v)>1 for v in pairs),"printed interval pairs checked.")

# Use the control comparator columns of the historical model to
# reconstruct all three zero probabilities under both relative odds.
z = table(base/"tables","zero_models")
ctrl = data.loc[data.library.eq("H2AZ_adult_ctrl5")].iloc[0]
assert ctrl.core==0 and ctrl.flank_B==33 and ctrl.core_ref==28 and ctrl.flankB_ref==168
assert all(z.reference_core==ctrl.core_ref) and all(z.reference_flank==ctrl.flankB_ref)
rate = z.retention*ctrl.core_ref/ctrl.flankB_ref
library = binom.pmf(0,ctrl.flank_B,rate/(1+rate))
fixed = poisson.pmf(0,ctrl.flank_B*rate)
conditional = nchypergeom_fisher.pmf(0,ctrl.core_ref+ctrl.flankB_ref+ctrl.flank_B,
                                     ctrl.core_ref,ctrl.flank_B,z.retention)
probabilities = np.column_stack([library,fixed,conditional])
gaps = np.abs(probabilities-z[["given_library_total","given_flank_depth","given_both_margins"]].values)
assert gaps.max()<1e-12
print("Zero probability maximum gap",gaps.max())
assert list(scope.library)==list(data.loc[data.label.eq("ctrl"),"library"])
assert list(scope.compared)==list(data.loc[data.label.eq("ctrl"),"retB"].notna())
population = data.loc[data.label.eq("ctrl") & data.retB.notna()]
expected = [80,population.count_source.str.startswith("bam").sum(),
            (~population.count_source.str.startswith("bigwig")).sum(),len(population)]
exp = table(base/"tables","zero_expectation")
assert expected==list(exp.libraries)
assert np.max(abs(exp.iloc[:,2:].values-np.outer(expected,probabilities[0])))<1e-12
print("Eligible control counts among BAM, observed fragments, all",expected[1:])

# Reconstruct pooled Pearson dispersion directly at the library level.
# Whole groups with deterministic fractions or no residual observations
# do not contribute. The source did not preserve its approximation.
estimated = table(base/"tables","dispersion_by_mark")
check = []
for row in estimated.itertuples():
    d = data.loc[data.group.eq(row.group) & data.label.isin(["ctrl","mut"])].copy()
    assert not d.stage.eq("unknown").any()
    denominator = d.core+d["flank_"+row.flank]
    d = d.loc[denominator>0].copy()
    d["total"] = denominator.loc[d.index]
    classes = d.groupby("label")
    n = classes.total.transform("sum")
    p = classes.core.transform("sum")/n
    valid = (classes.total.transform("size")>=2) & (p>0) & (p<1)
    variance = p*(1-p)*d.total
    squared = ((d.core-p*d.total)**2)/variance
    degrees = valid.sum()-d.loc[valid,"label"].nunique()
    pearson = squared.loc[valid].sum()
    assert row.n_libraries==valid.sum() and row.residual_df==degrees
    assert abs(row.dispersion-pearson/degrees)<1e-12
    check.append(dict(group=row.group,flank=row.flank,df=degrees,dispersion=row.dispersion,
                      gap=abs(row.dispersion-pearson/degrees),named=row.discussed))
print("Pooled scatter",len(check),"groups and flanks")
pd.DataFrame(check).to_csv(out/"63w4.tsv",sep="\t",index=False)
pd.DataFrame(evidence).to_csv(out/"63w3.tsv",sep="\t",index=False)
