# From research/R after 67p13 with Astra Python
# /data2/codex/work/environments/astra/bin/python -B verification/rna/check_67p13.py
# Independent comparisons against archived earlier results. No historical
# program is imported. The published window totals were rounded to four
# significant digits. Report resulting discrepancies separately from tests
# on exactly the same sums. Counts, labels, ordering and thresholds are exact.
import ast
import gzip
import re
from pathlib import Path
from hashlib import sha256
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

out = Path("verification/rna")
data = Path("67_snp_blocks/earlier")
restricted = data / "restricted"
archive = out / "iterations/history/earlier_snp"
audit = Path("../reviews/opus_audit/snp_blocks")
release = audit / "verify/results"
source = audit / "results"
keys = ["lib","chrom","mb"]
sums = ["a","nn","nq","nalt","n"]
checks = []
rounding = []

def read(path):
    return pd.read_table(path,float_precision="round_trip")

def compare(table,field,x,y,tol=0,units=""):
    a,b = np.asarray(x),np.asarray(y)
    assert a.shape==b.shape,(table,field,a.shape,b.shape)
    missing = pd.isna(a)!=pd.isna(b)
    present = ~(pd.isna(a) | pd.isna(b))
    if a.dtype.kind in "OSUb" or b.dtype.kind in "OSUb":
        gap = (a[present]!=b[present]).astype(float)
    else:
        gap = np.abs(a[present].astype(float)-b[present].astype(float))
    differences = (gap>tol)
    row = dict(table=table,field=field,n=a.size,units=units,missing_changes=int(missing.sum()),
               max_abs=max(gap,default=0),tolerance=tol,outside=int(differences.sum()))
    checks.append(row)
    if differences.any() or missing.any():
        print(row)
        for k in np.flatnonzero(differences)[:4]:
            print(a[present][k],b[present][k])
        raise AssertionError((table,field))

def sig(values,k):
    return np.asarray([float(f"{x:.{k}g}") for x in values])

def rounding_gap(stage,label,field,key,observed,reference,k=4):
    x = np.asarray(observed)
    y = np.asarray(reference)
    xx = sig(x,k)
    assert np.array_equal(pd.isna(x),pd.isna(y))
    for i in np.flatnonzero((xx!=y)&~np.isnan(xx)):
        rounding.append(dict(stage=stage,series=label,field=field,key=key[i],recomputed=x[i],
                             printed_from_retained=xx[i],historical=y[i],abs_difference=abs(xx[i]-y[i])))

# 1. The two archived reports precede the second regional pileup.
# Validate correspondence with the logged frame error, without treating
# the unlabelled initial s11-positions run as the run that stopped.
oldlogs = archive / "logs"
newlogs = audit / "verify/logs"
versions = read(out/"history_records.tsv")
receipt = versions[versions.source.str.startswith("reviews/opus_audit/snp_blocks/verify/")]
for r in receipt.itertuples():
    if r.kind=="program":
        continue
    f = archive / r.source.split("/verify/")[1]
    assert sha256(f.read_bytes()).hexdigest()==r.sha256
def lines(path):
    return path.read_text().splitlines()
def remove_time(text):
    return [re.sub(r"2026-12-19T\d\d:\d\d:\d\dZ","UTC",s) for s in text]
def start(v,folder):
    return lines(folder / f"analyze_regional_{v}.log")[0].split()[1]
second = lines(newlogs/"run_pileups_regional_allsites.log")
assert start("k6",oldlogs) < start("s11",oldlogs) < second[0].split()[0]
assert second[-1].split()[0] < start("k6",newlogs) < start("s11",newlogs)
s11 = remove_time(lines(oldlogs/"analyze_regional_s11.log"))
s11_end = s11.index("Traceback (most recent call last):")
assert s11[1:s11_end] == remove_time(lines(newlogs/"analyze_regional_s11.log"))[1:s11_end]
assert s11[-1] == "KeyError: 'alt_frac_capped'"
assert (archive/"results/s11/window49_detail.tsv").read_bytes()==b"\n"
assert gzip.decompress((archive/"results/s11/window_calls.tsv.gz").read_bytes()) == gzip.decompress((release/"s11/window_calls.tsv.gz").read_bytes())
print("Shared11 before the frame error",s11_end-1,"lines identical apart from launch and UTC.")
earlier_k6 = remove_time(lines(oldlogs/"analyze_regional_k6.log"))
later_k6 = remove_time(lines(newlogs/"analyze_regional_k6.log"))
tail = lambda a: a[next(i for i,t in enumerate(a) if "Bap1 chr14" in t):]
assert tail(earlier_k6)==tail(later_k6)
print("Bap1, B6NJ and gap tables",len(tail(earlier_k6)),"identical lines after stripping timestamps.")

# Nine previous parse totals survived in distinct .err files. The
# snapshot belongs to a time when the current run was incomplete.
# None is used as a replacement for a missing pileup.
progress = oldlogs/"run_pileups_regional_allsites.log"
assert (newlogs/progress.name).read_bytes().startswith(progress.read_bytes())
done = [line.split()[1] for line in lines(progress) if line.endswith(" done")]
parses = []
for file in sorted((oldlogs/"pile").glob("*.regional.err")):
    old = re.findall("positions parsed (\\d+)",file.read_text())
    new = re.findall("positions parsed (\\d+)",(newlogs/"pile"/file.name).read_text())
    lib = file.name.split(".")[0]
    assert lib not in done and len(new)==1
    parses.append(dict(lib=lib,earlier=int(old[0]) if old else None,later=int(new[0]),
                       evidence="older count" if old else "in progress"))
assert sum(v["earlier"] is not None for v in parses)==9

# 2. Independently recompute classification, animal selection and
# Fisher tests on the released depths. Exact ordered IDs and tied
# selections are required. Independent double-precision ratios permit
# 1e-12 absolute error and two-sided Fisher probabilities 1e-10.
assigned = read(source/"animals.tsv")
animal = {lib:r.animal for r in assigned.itertuples() for lib in r.libraries.split(",")}
genotype = read(source/"libraries.tsv").set_index("lib").genotype
primary = read(source/"windows.tsv.gz")
primary = primary.loc[primary.chrom.eq("chr8") & primary.mb.between(30,71) & (primary.shared_site_reads>=10), keys+["dose"]]
changes = read(data/"call_changes.tsv")
animal_changes = read(data/"animal_changes.tsv")
stages = {}
for label in ("first","s11","k6","expanded"):
    version = label if label!="expanded" else "k6"
    path = (archive/"results"/label if label in ("k6","s11") else release/("k6" if label=="expanded" else ""))
    old = read(path/"window_calls.tsv.gz")
    frame = old[keys+["a","nn","nalt","n"]].copy()
    frame["nq"] = old.nn if label=="first" else old.nq
    assert not frame.duplicated(keys).any() and (frame.nn>0).all()
    frame["alt_frac"] = frame.a/frame.nn
    frame["het_expect"] = frame.nq/(2*frame.nn)
    frame["r"] = frame.alt_frac/frame.het_expect
    ratio = frame.r if version=="k6" else frame.alt_frac
    lower,upper = (.15,.4) if version=="k6" else (.05,.15)
    frame["call"] = np.select([frame.nn<20,ratio<lower,ratio>=upper],["unmeasured","B6","carrier"],default="ambiguous")
    frame["animal"] = frame.lib.map(animal)
    frame["genotype"] = frame.lib.map(genotype)
    folder = (Path("67_snp_blocks/regional") if label=="expanded" else restricted)/version
    observed = read(folder/"window_calls.tsv.gz")
    unique_keys = ["|".join(map(str,k)) for k in frame[keys].values]
    for field in frame.columns:
        compare(label+" R vs same totals",field,observed[field],frame[field],1e-12 if field in ("r","het_expect","alt_frac") else 0)
        if field not in old:
            continue
        if field in ("r","alt_frac","het_expect"):
            rounding_gap("windows",label,field,unique_keys,observed[field],old[field])
        else:
            compare(label+" R vs stored",field,observed[field],old[field])
    stages[label]=frame
    measurable = frame.loc[(frame.chrom=="chr8") & frame.genotype.isin(["mut","ctrl"]) & (frame.call!="unmeasured")]
    winners = []
    for ix,chunk in measurable.groupby("mb"):
        sorted_chunk = chunk.sort_values("nn",ascending=False).copy()
        sorted_chunk["chosen"] = ~sorted_chunk.duplicated("animal")
        sorted_chunk["tied"] = sorted_chunk.duplicated(["animal","nn"],keep=False)
        winners.append(sorted_chunk)
    ranked = pd.concat(winners,ignore_index=True)
    choices = read(folder/"animal_choices.tsv")
    for field in ["mb","lib","animal","genotype","call","nn","chosen","tied"]:
        compare(label+" ordered animals",field,choices[field],ranked[field])
    selected = ranked.loc[ranked.chosen]
    if label in ("k6","expanded"):
        suffix = "early" if label=="k6" else "later"
        a = selected.sort_values(["mb","animal"])
        b = animal_changes[animal_changes[f"lib_{suffix}"].notna()].sort_values(["mb","animal"])
        for field in ["lib","nn","call"]:
            compare(label+" version membership",field,a[field],b[field+"_"+suffix])
    tests = []
    for mb in range(28,75):
        d = selected.loc[selected.mb==mb]
        table = dict(mb=mb)
        for g in ("mut","ctrl"):
            z = d.loc[d.genotype==g]
            for value in ("carrier","B6","ambiguous"):
                table[g+"_"+("ambig" if value=="ambiguous" else value)] = int(z.call.eq(value).sum())
        for scenario,include in (("as_noncarrier",True),("dropped",False)):
            cells = np.array([[table[g+"_carrier"],table[g+"_B6"]+int(include)*table[g+"_ambig"]] for g in ("mut","ctrl")])
            table["fisher_p_ambig_"+scenario] = fisher_exact(cells).pvalue if cells.sum(axis=1).min()>0 else np.nan
        tests.append(table)
    expected = pd.DataFrame(tests)
    rtests = read(folder/"chr8_carrier_tables.tsv")
    for field in expected:
        compare(label+" Fisher tests",field,rtests[field],expected[field],1e-10 if field.startswith("fisher") else 0)
        if field.startswith("fisher"):
            compare(label+" Fisher decisions",field,rtests[field]<.05,expected[field]<.05)
    release_table = path/"chr8_carrier_tables.tsv"
    if not release_table.exists():
        release_table=release/"s11/chr8_carrier_tables.tsv"
    saved = read(release_table)
    for field in saved:
        x = sig(rtests[field],3) if field.startswith("fisher") else rtests[field]
        compare(label+" Fisher printed",field,x,saved[field])

    # 3. Match the reported agreement and all ambiguous libraries.
    if label not in ("k6","s11"):
        continue
    text = lines(oldlogs/f"analyze_regional_{label}.log")
    agreement = next(s for s in text if "library-window agreement" in s)
    paired = frame.loc[frame.call.isin(["B6","carrier"])].merge(primary,on=keys,validate="one_to_one")
    paired["disagree"] = (paired.dose>0) != paired.call.eq("carrier")
    assert f"{1-paired.disagree.mean():.4f} of {len(paired)};" in agreement
    shown = read(restricted/"disagreements.tsv")
    d = paired.loc[paired.disagree].sort_values(keys)
    r = shown.loc[shown.version==label].sort_values(keys)
    for field in keys+["dose","nn"]:
        compare(label+" discordance",field,d[field],r[field])
    amb = frame.loc[frame.chrom.eq("chr8") & frame.call.eq("ambiguous")].lib.value_counts()
    printed = next(s.split("by lib: ")[1] for s in text if "ambiguous chr8 library-windows" in s)
    assert amb.to_dict()==ast.literal_eval(printed)
    # 4. Recheck the seven regional comparisons from all 12 ATAC sums.
    ids = [f"ATAC{g}{i}" for g in ("mut","ctrl") for i in range(1,7)]
    raw_areas = read(folder/"atac_area_depth.tsv")
    grouped = read(folder/"atacmut1_core.tsv")
    for r in grouped.itertuples():
        interval = r.interval
        first,last=map(int,interval.split(":")[1].split("-"))
        active = frame.loc[frame.chrom.eq("chr8") & frame.mb.between(first,last-1)]
        sums_by_lib = active.groupby("lib")[sums].sum().reindex(ids)
        area = raw_areas.loc[raw_areas.interval==interval]
        compare(label+" "+interval,"ATAC order",area.lib,ids)
        for field in sums:
            compare(label+" "+interval,field,area[field],sums_by_lib[field],1e-10 if field in ("a","nq") else 0)
        with np.errstate(invalid="ignore"):
            individual=sums_by_lib.a/sums_by_lib.nn
            others=sums_by_lib.iloc[1:6].sum()
            values=[.5*others.nq/others.nn,individual.iloc[0],sums_by_lib.n.iloc[0],others.a/others.nn,
                    individual.iloc[0]/(others.a/others.nn)]
        fields=["het_expect_mut2_6","ATACmut1","ATACmut1_reads","ATACmut2_6_pooled","ratio_mut1_to_mut2_6"]
        compare(label+" "+interval,"ATAC summary",[getattr(r,k) for k in fields],values,1e-12)
    old_areas = read((archive/"results/k6" if label=="k6" else release/"s11")/"atacmut1_core.tsv")
    for field in fields:
        rounding_gap("ATAC",label,field,list(grouped.interval),grouped[field],old_areas[field])
    for field in ("ATACmut2_6_each","ATACctrl_each"):
        for name,x,y in zip(grouped.interval,grouped[field],old_areas[field]):
            if x!=y:
                for k,(u,v) in enumerate(zip(x.split(","),y.split(","))):
                    if u!=v:
                        rounding.append(dict(stage="ATAC typed",series=label,field=field,key=f"{name} {k}",
                           recomputed=np.nan,printed_from_retained=u,historical=v,abs_difference=abs(float(u)-float(v))))

# 5. Verify the two different window displays in the earlier run.
old_detail = read(archive/"results/k6/window49_detail.tsv")
assert old_detail.segment.eq("49.835-50.00").all()
regional = stages["k6"]
detail = regional.loc[(regional.chrom=="chr8") & regional.mb.isin([49,50])]
assert detail.mb.eq(49).all()
for field,original in (("lib","lib"),("nalt","alt"),("n","reads"),("genotype","genotype"),("alt_frac","alt_frac_capped")):
    compare("early Mb 49",field,detail[field],old_detail[original])
log_pivot = earlier_k6[next(i for i,v in enumerate(earlier_k6) if "window 49 detail" in v)+1:]
table = old_detail.pivot_table(index="lib",columns="segment",values="alt_frac_capped")
table["genotype"] = table.index.map(genotype.to_dict())
display = table.sort_values("genotype").round(3).to_string().splitlines()
assert display==log_pivot[:len(display)]
try:
    pd.DataFrame([]).pivot_table(index="lib",columns="segment",values="alt_frac_capped")
except KeyError as exc:
    assert s11[-1]==f"KeyError: {exc}"
else:
    raise AssertionError("No KeyError on empty input")

# 6. Confirm the ordered differences without selecting positions by
# their agreement with historical calls.
assert len(changes)==62*(47+7) and not changes.duplicated(keys).any()
cells = {}
for name,stage in (("early","k6"),("later","expanded"),("shared","s11")):
    mapping = changes[keys].merge(stages[stage],how="left",on=keys,validate="one_to_one")
    for field in sums+["call"]:
        compare("whole grid "+name,field,changes[name+"_"+field],mapping[field])
    cells[name] = mapping
for status,comparison in (("same_shared","shared"),("same_expanded","later")):
    equal=(cells["early"][sums].fillna(-1)==cells[comparison][sums].fillna(-1)).all(axis=1)
    compare("whole grid",status,changes[status],equal)
summary = pd.DataFrame(checks)
print("Tests",len(checks),"comparisons",summary.n.sum(),"largest absolute difference",summary.max_abs.max())
rounded = pd.DataFrame(rounding)
print(rounded.groupby(["series","stage"]).agg(n=("field","size"),largest=("abs_difference","max")))
summary.to_csv(out/"67p13.tsv",sep="\t",index=False)
rounded.to_csv(out/"67p13_rounding.tsv",sep="\t",index=False)
pd.DataFrame(parses).to_csv(out/"67p13_previous_parse.tsv",sep="\t",index=False)
