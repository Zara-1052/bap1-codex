# From research/R using Astra Python
# /data2/codex/work/environments/astra/bin/python -B verification/rna/check_15q.py
# Match the earlier diagnostic logs and reconstruct the two documented
# read failures using only in-memory queries, without starting the old scripts.
from pathlib import Path
from math import comb,prod
from io import StringIO
import numpy as np
import pandas as pd
import pyBigWig

old=Path("../investigations/cell_identity")
r=Path("15_cell_identity/tables")
superseded=Path("15_cell_identity/historical")
out=Path("verification/rna")
def read(name,path=r):
    return pd.read_table(path/name,float_precision="round_trip")
def logs(name):
    return (old/"logs"/(name+".log")).read_text().splitlines()
checks=[]
def record(test,note,n):
    checks.append(dict(test=test,rows=n,comparison=note))
# 1. Group and detection summaries in the earlier builds. The reference
# log predates the Sepp denominator revision and shows adult measurements.
# The ambient report added three dissection correlations after its first run.
for name in ["ambient","reference"]:
    initial=logs(name+"_0")[4:-2]
    final=logs(name)[4:-2]
    assert final[:len(initial)]==initial
    record(name,"earlier lines preserved",len(initial))
first=logs("ambient_0")
initial=pd.read_csv(StringIO("\n".join(first[6:13])),sep=r"\s+")
pd.testing.assert_frame_equal(initial,read("codetection.tsv"),check_dtype=False,check_exact=True)
for lab in ("Granule","UBC"):
    source=read("codetection_by_sample.tsv")
    totals=source.loc[source.label.eq(lab)&source.positive].groupby("mouse").sum(numeric_only=True)
    a=next(i for i,s in enumerate(first) if s.startswith(lab+" ") and "positive" in s)
    historical=pd.read_csv(StringIO("\n".join([first[a],*first[a+2:a+2+len(totals)]])),sep=r"\s+",index_col=0)
    historical.index.name="mouse"
    pd.testing.assert_frame_equal(historical,totals,check_dtype=False,check_exact=True)
    record(lab,"all per-mouse positive counts",len(totals))
assert logs("verify_0")[4:-2]==logs("verify_1")[4:-2]==logs("verify")[4:-2]
assert all(len(logs(name))==6 and logs(name)[-1]=="status 0" for name in ["tracks","tracks_0","tracks_1"])
record("tracks","three successful logs. earlier captions not retained",3)

# 2. The older lookup used gene names. The current output and independent
# chromosome-wide measurements include the additional Tafa2 promoter.
sorted_log=logs("sorted_chromatin_0")
names=read("promoter_names.tsv",superseded)
assert set(names.loc[~names.old_lookup,"early_name"])=={"Fam19a2"}
assert set(names.loc[~names.old_lookup,"current_name"])=={"Tafa2"}
assert "Missing vM25 names {'Fam19a2'}" in sorted_log
current=read("sorted_promoters.tsv",old/"results")
previous=read("earlier_promoters.tsv",superseded)
expected=current.loc[current.gene.isin(names.early_name)].reset_index(drop=True)
pd.testing.assert_frame_equal(previous,expected,check_dtype=False,atol=1e-12,rtol=5.01e-10)
assert len(current)==72 and len(previous)==66
observed=previous.loc[previous.gene=="Eomes"].reset_index(drop=True)
assert observed.to_string(index=False).splitlines()==sorted_log[5:-2]
assert sorted_log[5:-2]==logs("sorted_chromatin")[5:-2]
record("name lookup","six identical Eomes rows and six earlier omissions",len(previous))

# 3. Recover each invariant tile from the source library data.
signal=read("locus_libraries.tsv.gz",old/"results")
dna=read("locus_dna.tsv.gz",old/"results")
signal["group"]=signal.batch.astype(str)
dna["group"]=dna.sex+"_"+dna.batch.astype(str)
d=pd.concat([signal,dna])
keys=["start","end","mark","stage","scale"]
constants=read("constant_windows.tsv",superseded)
expected=[]
for key,group in d.loc[d.region=="tile"].groupby(keys):
    if group.value.nunique()!=1:
        continue
    counts=group.groupby("group").size()
    expected.append([*key,len(counts),prod(comb(v,v//2) for v in counts)])
independent=pd.DataFrame(expected,columns=keys+["strata","balanced_labels"])
pd.testing.assert_frame_equal(independent,constants[independent.columns],check_dtype=False,check_exact=True)
assert (constants.balanced_labels==constants.tied_labels).all() and not constants.defined_t.any()
archived=read("locus_effects.tsv",old/"results")
undefined=archived.loc[archived.lo.isna()]
assert len(undefined.merge(constants,on=keys,validate="one_to_one"))==len(constants)==len(undefined)
lines=logs("chromatin_0")[4:-2]
without=[]
for i,line in enumerate(lines):
    if "RuntimeWarning:" in line or i and "RuntimeWarning:" in lines[i-1]:
        continue
    without.append(line)
assert without==logs("chromatin")[4:-2]
record("invariant tiles","unchanged printed effects outside the warnings",len(constants))

# 4. The first allele-pair lookup used a shortened condition name.
# The final comparison checks complete paired membership at all six loci.
local=read("cg_local.tsv.gz",old/"results")
try:
    unused=local.adult_mut_sum
except AttributeError:
    pass
else:
    raise AssertionError("incorrect condition accepted")
assert "adult_mutant_sum" in local and any("AttributeError: " in x for x in logs("flanks_0"))
details=read("pilot_overlap.tsv",superseded)
pair=read("cg_wgbs.tsv",old/"results")
for k in ["region","ctrl","mut"]:
    assert list(details[k])==list(pair[k])
assert np.array_equal(details.overlap,pair.shared)
np.testing.assert_allclose(details.evoC_pp,pair.delta_evoC,atol=1e-5,rtol=2e-6,equal_nan=True)
record("flank labels","full pilot overlaps and evoC deltas",len(pair))

# 5. Missing boundaries in two difference rows convert columns to float.
# Confirm the original BigWig failure before the integer repair.
regions=read("cg_local_samples.tsv",old/"results")
physical=regions.loc[regions.start.notna(),["region","start","end","ncg"]].drop_duplicates()
assert physical.start.dtype.kind=="f" and len(physical)==6
tracks=read("evoc_samples.tsv",Path("../manifests"))
first_path=Path("/data2/codex/repos")/tracks.mc.iloc[0]
recorded=(Path("../logs")/"eomes_audit.log").read_text()
with pyBigWig.open(str(first_path)) as handle:
    row=next(physical.itertuples())
    try:
        handle.values("chr9",row.start,row.end,numpy=True)
    except RuntimeError as exc:
        assert str(exc) in recorded
        print("Historical BigWig error",exc)
    else:
        raise AssertionError("expected historical coordinate error")
    for row in physical.itertuples():
        assert int(row.start)==row.start and int(row.end)==row.end
        heights=handle.values("chr9",int(row.start),int(row.end),numpy=True)
        assert len(heights)==row.end-row.start
record("coordinate validation","failure repeated and six integer intervals retrieved",len(physical))
print(pd.DataFrame(checks).to_string(index=False))
pd.DataFrame(checks).to_csv(out/"15q.tsv",sep="\t",index=False)
