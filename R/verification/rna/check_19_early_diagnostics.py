# From research/R using the installed Astra interpreter
# /data2/codex/work/environments/astra/bin/python -B verification/rna/check_19_early_diagnostics.py
# Compare the failed checks to their original logs and raw measurements.
# Use all entries. No earlier program is executed.
from pathlib import Path
import re
import numpy as np
import pandas as pd
import openpyxl

tables = Path("19_long_genes/tables")
logs = Path("../logs")
atlas = Path("/data2/codex/work/downloads/mellen")
reference = Path("../investigations/long_genes/results")
checks = []
out = Path("verification/rna")
def read(name,base=tables):
    return pd.read_table(base/name,float_precision="round_trip")
def log(name):
    return (logs/f"long_{name}.log").read_text().splitlines()
def compare(name,field,x,y,tol=0):
    a,b=np.asarray(x),np.asarray(y)
    assert a.shape==b.shape,(name,field,a.shape,b.shape)
    na = pd.isna(a)!=pd.isna(b)
    present = ~(pd.isna(a)|pd.isna(b))
    if a.dtype.kind in "OUSb" or b.dtype.kind in "OUSb":
        delta=(a[present]!=b[present]).astype(float)
        outside=delta>0
    else:
        delta=np.abs(a[present]-b[present])
        outside=delta>tol*(1+np.abs(b[present]))
    record=dict(table=name,field=field,n=a.size,missing_difference=int(na.sum()),
                 maximum=float(np.max(delta,initial=0)),outside=int(outside.sum()),absolute_relative_tolerance=tol)
    if outside.any() or na.any():
        print(record)
        for i in np.flatnonzero(outside)[:3]:
            print(a[present][i],b[present][i])
        raise AssertionError(name)
    checks.append(record)

# 1. Earlier weights and extra eligible genes. The column that failed
# at 1e-8 absolute and 1e-7 relative tolerance is from the 25 kb fit.
pair = read("resolution_first_check.tsv")
profile = read("resolution_weight_mass.tsv")
letters = log("neighbors")
saved = {}
for scale in (100,25):
    d=read(f"lab{scale}_weights.tsv.gz",reference)
    mask=d.primary!=0
    saved[scale]=d.set_index("gid")
    selected=pair.loc[pair[f"selected{scale}"]]
    compare("contact weights","selected "+str(scale),selected.gid,d.gid[mask])
    compare("contact weights","external "+str(scale),pair[f"external{scale}"],
            saved[scale].loc[pair.gid,"external"],1e-12)
for r in profile.itertuples():
    baseline = saved[100].query("panel==@r.panel and primary!=0").index
    high = saved[25].query("panel==@r.panel and primary!=0")
    compare("contact weight sums",r.panel,[r.mass25,r.included_25,r.omitted_25],
        [high.external.sum(),high.loc[baseline].external.sum(),high.drop(baseline).external.sum()],1e-12)
common=pair.loc[pair.both]
assert f"Mismatched elements: {sum(common.failed_original)} / {len(common)} (100%)" in letters
assert f"Max absolute difference among violations: {abs(common.delta).max():.8f}" in letters
assert f"Max relative difference among violations: {common.relative.max():.8f}" in letters
# Match the 18 displayed entries in both vectors at the reported
# six-decimal precision, including negative signed weights.
previews = " ".join(letters[letters.index(next(x for x in letters if "ACTUAL: array" in x)):])
for text,field in zip(previews.split("DESIRED:"),["external25","external100"]):
    printed = [float(x) for x in re.findall(r"-?0\.\d+",text.split("...")[0])]
    assert len(printed)==18
    compare("contact weights",field+" printed",np.round(common[field][:18],6),printed)

# 2. The first, second and third stops in the purified-cell reference.
assert not list(atlas.glob("GSE95583_Nuclear*genes.txt.gz"))
assert len(list(atlas.glob("GSE95583_Nuclear*genes.bed.txt.gz")))==1
assert "GSE95583_Nuclear*genes.txt.gz" in "\n".join(log("reference_check"))
assert "assert (z.length==z.end-z.start).all()" in "\n".join(log("reference_suffix"))
assert "assert select.refseq.is_unique" in "\n".join(log("reference_length"))
selected=read("mellen_selection_steps.tsv").set_index("step").n
qualifying=read("mellen_candidates.tsv.gz")
valid=qualifying.loc[qualifying.minimum_overlap.ge(.8)&qualifying.sum_ref.between(.000001,1.000001)
                     &qualifying.m_ref.ge(0)&qualifying.h_ref.ge(0)]
ranked=valid.sort_values(["gid","jaccard","refseq"],ascending=[True,False,True])
before=ranked.drop_duplicates("gid")
after=ranked.loc[ranked.consistent_ref].drop_duplicates("gid")
dups=after.loc[after.refseq.duplicated(keep=False)]
compare("reference labels","before length",read("mellen_before_length_filter.tsv.gz").refseq,before.refseq)
compare("reference labels","ambiguous IDs",read("mellen_ambiguous.tsv").gid,dups.gid)
matched=read("mellen_matched.tsv.gz",reference)
compare("reference labels","unique IDs",matched.gid,after.drop(dups.index).gid)
assert selected.iloc[0]==qualifying.gid.nunique() and selected.iloc[-1]==len(matched)
assert selected.iloc[2]==len(read("mellen_length_conflicts.tsv.gz",reference))
success=log("reference_unique")
assert "matched no threshold 2296 invalid CG sum 0" in success
distribution=read("mellen_overlap_summary.tsv")
for r in distribution.itertuples():
    z=matched.loc[matched.strand==r.strand,"jaccard"]
    compare("reference matches",r.strand,[r.genes,r.smallest,r.q01,r.median,r.q99],
        [len(z),z.min(),*z.quantile([.01,.5,.99])],1e-9)
assert f"matched {len(matched)} minimum Jaccard {distribution.smallest.min()}" in success
recorded = [float(s.split()[-1]) for s in success if re.match(r"^[+-]?\s+0\.(01|50|99)\s+",s)]
compare("reference summary","six Jaccard quantiles",
        distribution[["q01","median","q99"]].values.flatten().round(6),recorded)

# 3. The effect field and signed group difference are distinct.
book=openpyxl.load_workbook(atlas/"pnas.1708044114.sd02.xlsx",data_only=True,read_only=True)
sheet=pd.DataFrame(book.active.iter_rows(min_row=3,max_col=17,values_only=True)).dropna(how="all")
book.close()
dnmt=read(next(atlas.glob("GSE95583_Dnmt*genes.bed.txt.gz")).name,atlas).dropna(how="all")
data = [sheet[[0,1,14,15,16]].copy(),dnmt[["Gene name","Refseq ID","Dnmt3a cKO Effect size",
                         "Dnmt3a wt RNA-Seq RPKM","Dnmt3a cKO RNA-Seq RPKM"]].copy()]
observed = read("mellen_effect_rows.tsv.gz")
stats = read("mellen_effect_summary.tsv")
for label,raw in zip(["MeCP2_null","Dnmt3a_cKO"],data):
    raw.columns=["name","refseq","effect","wt","mut"]
    raw["difference"]=raw.mut-raw.wt
    current=observed.loc[observed.target==label]
    for field in raw:
        compare(label,field,current[field],raw[field],1e-12 if field not in ["name","refseq"] else 0)
    reliable = raw.difference.notna()
    compare(label,"direction",current.sign_agrees.dropna(),np.sign(raw.effect[reliable])==np.sign(raw.difference[reliable]))
    expected=raw[["effect","difference"]].describe()
    result=stats.loc[stats.target==label,["effect","difference_rpkm"]].values
    compare(label,"unrounded moments",result,expected,1e-12)
    i=next(i for i,x in enumerate(success) if x.startswith(label+" "))
    fields=np.array([[float(t) for t in line.split()[1:]] for line in success[i+1:i+9]])
    compare(label,"printed moments",result.round(4),fields)

# 4. All printed baseline correlations and all pair-count settings.
trial=log("baseline100")
later=log("baseline100_overlap")
assert trial[4:19]==later[4:19]
assert any("assert len(low)>10" in s for s in trial)
corr=read("lab100_reference_correlations.tsv").pivot(index="outcome",columns="feature",values="rho")
fields=trial[4].split()[1:]
for row in trial[6:19]:
    key,*values=row.split()
    compare("baseline correlations",key,np.round(corr.loc[key,fields],3),list(map(float,values)))
pairs=read("lab100_baseline_pairs.tsv")
details=read("lab100_baseline_pair_ids.tsv.gz")
support=[s.split()[2:] for s in later if s.startswith("match support ")]
assert len(pairs)==len(support)
for r in pairs.itertuples():
    chosen=details.loc[(details.batch==r.batch)&(details["tail"]==r.tail)&(details.caliper==r.caliper)&(details.sequence==r.sequence)]
    assert len(chosen)==r.n and len(set(chosen.low).union(chosen.high))==2*r.n
    assert [str(x) for x in [r.batch,r.tail,r.caliper,r.sequence,r.n]] in support
compare("pairs","support warning",pairs.poor_support,pairs.n<=10)

# 5. The earlier junction check included a text field in a numeric
# comparison. Then the second validation subtracted noise with G in
# the denominator where the off-diagonal calculation used G minus one.
labels=read("component_genes.tsv.gz",reference)
junction=read("junction_counts.tsv.gz",reference)
a,b=[junction.loc[junction.rule==name].set_index("gene_id").loc[labels.gene_id] for name in ["all","universal"]]
invalid=(a<b).sum()
original=read("junction_subset_fields.tsv").set_index("field")
compare("junction check","failed per column",original.loc[invalid.index,"failed"],invalid)
assert invalid.rule==len(labels) and invalid.drop("rule").sum()==0
assert any("assert (b>=u).all().all()" in x for x in log("components"))
fitted=read("initial_variance_checks.tsv")
failed=log("components_columns")
r=fitted.iloc[0]
assert r.genes_n==1219 and r.assay=="intron" and r.omitted=="none"
assert f"Max absolute difference among violations: {r.absolute:.8e}" in failed
assert f"Max relative difference among violations: {r.relative:.8e}" in failed
assert any(f"ACTUAL: array({r.direct:.6f})" in x for x in failed)
assert any(f"DESIRED: array({r.earlier:.6f})" in x for x in failed)

# Independently project all pair measurements from the archived gene
# records. Its 12-digit boundary is covered by the same 1e-9 allowance
# as 19m. No tolerance on population, chromosome or prior rejection.
basic=["log_length","density","log_bp","log_junctions","mean_intron","mean_junction","mean_exon","mean_salmon"]
ext=["normal_ex","P7_ex","P14_ex","adult_GC_defined_specificity","d4_signal","d8_signal","d14_signal"]
other=["adult_ac_mean","adult_ub_mean","adult_PC1_mean","adult_enh_mean","adult_atac_mean"]
terms=dict(none=[],abundance=basic,normal=basic+ext,average_state=basic+ext+other)
membership=read("component_eligibility.tsv.gz")
spec=["specification","read_cut","control"]
rows=[]
for key,selection in membership.groupby(spec,sort=False):
    design=terms[key[2]]
    assert list(selection.gid)==list(labels.gid)
    selected=labels.loc[selection.keep.to_numpy()]
    for chrom in ["none",*(f"chr{i}" for i in range(1,20))]:
        values=selected.loc[selected.chrom!=chrom]
        x=values[design].values.astype(float)
        if design:
            x=(x-x.mean(0))/x.std(0)
        for assay in ["intron","junction","exon","salmon","share","total"]:
            source = ({"universal":{"junction":"universal"},"plain":{"intron":"plain"}}
                      .get(key[0],{}).get(assay,assay))
            n=4 if assay in ("share","total") else 7
            y=values[[f"{source}_pair{j}" for j in range(1,n+1)]].values
            y=y-y.mean(0)
            if design:
                y-=x@np.linalg.lstsq(x,y,rcond=1e-9)[0]
            y-=y.mean(0)
            total=y.T@y/(len(y)-1)
            direct=(total.sum()-total.trace())/(n*(n-1))
            between=np.var(y.mean(1),ddof=1)
            noise=np.var(y,ddof=1,axis=1).mean()/n
            earlier=between-noise
            revised=between-noise*len(y)/(len(y)-1)
            rows.append((*key,chrom,assay,source,len(y),n,direct,between,noise*len(y),earlier,revised,
                         not np.isclose(direct,earlier,atol=1e-11,rtol=1e-7)))
independent=pd.DataFrame(rows,columns=spec+["omitted","assay","measurement","genes_n","pairs",
                        "direct","between","noise","earlier","revised","failed"])
assert len(independent)==2880
for k in independent:
    compare("repeatability",k,fitted[k],independent[k],1e-9 if k in ("direct","between","noise","earlier","revised") else 0)
assert fitted.corrected_gap.max()<1e-11
print("Validation expression originally stopped on",r.assay,r.absolute)
print(len(fitted),"rows tested. Largest revised gap",fitted.corrected_gap.max())
result=pd.DataFrame(checks)
print("Compared",len(result),"fields and",result.n.sum(),"values")
result.to_csv(out/"19_early_diagnostics.tsv",sep="\t",index=False)
