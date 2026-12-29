# From research/R after 17e2 and 67p12, using Astra Python
# /data2/codex/work/environments/astra/bin/python -B verification/rna/check_history_diagnostics.py
# The surviving inputs identify the two older diagnostics. Keep the
# intron assertion separate from the empty-table error. The archived
# error log and the earlier k6 comparison are checked in check_67p13.py.
from io import StringIO
from pathlib import Path
import numpy as np
import pandas as pd

out = Path("verification/rna")
logs = Path("../logs")
tables = Path("17_introns/tables")
flanks = Path("67_snp_blocks/earlier")
review = Path("../reviews/opus_audit/snp_blocks/verify")

def read(f):
    return pd.read_csv(f,sep="\t",float_precision="round_trip")

def same(a,b):
    pd.testing.assert_frame_equal(a.reset_index(drop=True),b.reset_index(drop=True),check_exact=True,
                                  check_dtype=False,check_names=True)

# Intron check. The older hash appears in the failed log and all rows
# had already been written. Compare exact order, totals, frequencies,
# first ten differences and the original assertion.
text = (logs/"intron_check.log").read_text().splitlines()
versions = read(out/"history_programs.tsv")
v = versions.loc[versions.source.str.endswith("/intron_check.py")].iloc[0]
assert text[3].startswith(v.sha256)
assert "assert q.difference.eq(0).all()" in [line.strip() for line in text]
assert "AssertionError" in text and text[-1].startswith("exit 1")
trial = read(tables/"intron_check.tsv.gz")
record = read("../investigations/long_genes/results/intron_check.tsv.gz")
same(trial,record)
order = trial.groupby("sample",sort=False).size().cumsum()
assert [f"{name} {n}" for name,n in order.items()] == text[4:8]
totals = trial.groupby(["direction","strand"])[["direct","featureCounts"]].sum()
assert totals.to_string().splitlines() == text[8:14]
assert str(trial.difference.value_counts().head(15)).splitlines() == text[14:31]
diff = trial.loc[trial.difference.ne(0)].head(10)
assert diff.to_string(index=False).splitlines() == text[31:42]
same(totals.reset_index(),read(tables/"orientation_totals.tsv").drop(columns="aligned"))
same(diff,read(tables/"first_difference.tsv").drop(columns="htslib"))
aligned = read(tables/"intron_pairs_check.tsv.gz")
same(trial,aligned.drop(columns="htslib"))
gaps = [trial.difference.ne(0).sum(),trial.difference.lt(0).sum(),aligned.direct.ne(aligned.htslib).sum()]
guards = read(tables/"first_intron_check.tsv")
assert gaps == guards.violations.tolist()
assert [v==0 for v in gaps] == guards["pass"].tolist()
print("Intron assertion, directional sums, ten Rims1 records and differences",gaps)

# The archived earlier program inferred fields from the rows. The later
# program explicitly retains six columns. Exercise the frame operation
# without loading either program or inferring the missing SNP identities.
schema = ["segment","lib","genotype","alt","reads","alt_frac_capped"]
support = read(flanks/"flank_support.tsv")
fields = read(flanks/"empty_fields.tsv")
windows = read(flanks/"whole_window_fractions.tsv")
details = []
events = []

for version in ["first","s11","k6"]:
    branch = ("s11" if version=="first" else version)
    log = (review/"logs"/f"analyze_regional_{branch}.log").read_text().splitlines()
    a = next(i for i,x in enumerate(log) if "window 49 detail (alt fraction)" in x)
    b = next(i for i,x in enumerate(log) if "Bap1 chr14:30-32" in x)
    original = read(review/"results"/branch/"window49_detail.tsv")
    assert list(original.columns)==schema
    observed = windows.loc[windows.version==version].copy()
    for mb in [49,50]:
        rows = observed.loc[observed.mb==mb]
        r = support.loc[(support.mb==mb) & (support.version==version)].iloc[0]
        assert r.libraries==len(rows) and r.reads==rows.reads.sum() and r.alt==rows.alt.sum()
    # The equality of the whole-Mb totals with the displayed downstream
    # segment is a check on all nonnegative counts, conditional on the
    # saved segment definition. No upstream site list remains.
    assert not original.segment.eq("49.00-49.66").any()
    observed["segment"] = observed.mb.map({49:"49.835-50.00",50:"50-51"})
    shown = observed[schema].sort_values(["segment","lib"]).copy()
    shown["alt_frac_capped"] = shown.alt_frac_capped.map(lambda x:float("%.4g"%x))
    same(shown,original)
    records = observed[schema].to_dict("records")
    early = pd.DataFrame(records)
    later = pd.DataFrame(records,columns=schema)
    definition = fields.loc[fields.version==version]
    assert list(early.columns)==definition.loc[definition.inferred,"field"].tolist()
    assert list(later.columns)==definition.loc[definition.declared,"field"].tolist()
    def pivot(x):
        return x.pivot_table(index="lib",columns="segment",values="alt_frac_capped")
    error = ""
    try:
        unlabelled = pivot(early)
    except KeyError as exc:
        error = str(exc)
    table = pivot(later)
    table["genotype"] = table.index.map(dict(zip(later.lib,later.genotype)))
    if len(observed):
        assert not error
        same(unlabelled,table.drop(columns="genotype"))
    else:
        assert error and table.empty
    printed = table.sort_values("genotype").round(3).to_string()
    assert printed.splitlines()==log[a+1:b], version
    events.append(dict(version=version,header_source=branch,rows=len(records),
                       early_fields=len(early.columns),early_error=error,declared_fields=len(later.columns),
                       displayed_libraries=len(table),observed_reads=later.reads.sum(),
                       used_comparator="later s11" if version=="first" else branch))
    details.append(shown)
print(pd.DataFrame(events).to_string(index=False))
guards.to_csv(out/"history_introns.tsv",sep="\t",index=False)
pd.DataFrame(events).to_csv(out/"history_flanks.tsv",sep="\t",index=False)
pd.concat(details).to_csv(out/"history_window_totals.tsv",sep="\t",index=False)
