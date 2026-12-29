"""From research/R with Astra Python -B. Check the exploratory interval
comparison using the original adult and P12 tables and all laboratory peaks.
The fresh 10d model is a separate input for a second sensitivity branch.
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
from statsmodels.stats.multitest import multipletests
import itertools

out=Path("verification/rna/iterations/67_boundaries")
out.mkdir(exist_ok=False)
rna=Path("../investigations/rna/tables")
stages={"retained":rna,"requantified":Path("10_rna/requantified/models")}
areas=dict(initial_core=(49_000_000,69_000_000),minority_core=(47_500_000,69_000_000),
           extended_test=(44_000_000,69_000_000),review_flag=(30_000_000,72_000_000))
reg=pd.read_table("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",header=None,names=["chrom","lo","hi","lab"])
genome=[f"chr{i}" for i in range(1,20)]
adult={name:pd.read_table(folder/"salmon_adult_adjusted_genes.tsv") for name,folder in stages.items()}
original=adult["retained"]
young=pd.read_table(rna/"p12_early_modality_genes.tsv")
young=young.merge(original[["gene_symbol","chrom","start","end"]].drop_duplicates("gene_symbol"),on="gene_symbol",validate="many_to_one")
for matrix in adult.values():
    assert matrix[matrix.padj.notna()].in_model.all()
young=young[young.padj.notna()].copy()
def label(x,field):
    z=x[x.padj.notna()].copy()
    z["positive"]=z.padj < .05
    z["assay"]=field
    return z
paths=Path("/data2/codex/repos/early-modality/data/PI/adult")
peaks=[]
for key in ["up","down","invariant"]:
    x=pd.read_table(paths/f"K119ub_fullpeak_{key}.bed",header=None,names=["chrom","start","end"],usecols=[0,1,2])
    x=x[x.chrom.isin(genome)].copy()
    x["start"]-=1
    x["positive"]=key=="up"
    x["assay"]="adult_H2AK119ub"
    peaks.append(x)
def membership(d,span,rule):
    c=d.chrom.eq("chr8")
    left,right=span
    if rule=="midpoint":
        twice=d.start+d.end
        return c & twice.between(2*left,2*right,inclusive="left")
    if rule=="overlap": return c & d.end.gt(left) & d.start.lt(right)
    if rule=="contained": return c & d.start.ge(left) & d.end.le(right)
    raise KeyError(rule)

def test(d,inside):
    a=(inside&d.positive).sum(); b=inside.sum()-a
    c=(~inside&d.positive).sum(); e=(~inside).sum()-c
    matrix=np.array([[a,b],[c,e]])
    sample,p=fisher_exact(matrix)
    cond=odds_ratio(matrix)
    ci=cond.confidence_interval()
    return dict(inside=a+b,hits=a,outside=c+e,other_hits=c,odds=cond.statistic,lo=ci.low,hi=ci.high,p=p,sample_or=sample)

merged=pd.concat([label(original,"adult"),label(young,"p12"),*peaks],ignore_index=True)
merged["listed"]=False
for region in reg[reg.chrom=="chr8"].itertuples():
    merged["listed"]|=membership(merged,(region.lo,region.hi),"midpoint")
stats=[]
for area,span in areas.items():
    merged[area]=membership(merged,span,"midpoint")
    for assay,d in merged.groupby("assay"):
        z=test(d,d[area])
        z["conditional_or"]=z.pop("odds")
        stats.append(dict(assay=assay,rule=area,flagged=int((d[area]&d.listed).sum()),
                          extra_hits=int((d[area]&~d.listed&d.positive).sum()),**z))
merged[["assay","gene_symbol","chrom","start","end","positive","listed",*areas]].to_csv(out/"members.tsv.gz",sep="\t",index=False)
pd.DataFrame(stats).to_csv(out/"results.tsv",sep="\t",index=False,float_format="%.17g")
trials=[]
nearby=[]
for model,data in adult.items():
    x=label(data,"adult")
    assigned=x.loc[(x.chrom=="chr8") & (x.start<72e6) & (x.end>30e6),
       ["gene_id","gene_symbol","chrom","start","end","strand","padj","positive","log2FoldChange"]].copy()
    assigned["model"]=model
    for part,span in areas.items():
        for rule in ("midpoint","overlap","contained"):
            assigned[part+"_"+rule]=membership(assigned,span,rule)
    nearby.append(assigned)
    for rule,bg in itertools.product(["midpoint","overlap","contained"],["genome","autosomes"]):
        d=x if bg=="genome" else x[x.chrom.isin(genome)]
        tests=[]
        for name,span in areas.items():
            z=test(d,membership(d,span,rule))
            z.pop("sample_or")
            tests.append(dict(model=model,assignment=rule,background=bg,rule=name,**z))
        table=pd.DataFrame(tests)
        table["holm_four"]=multipletests(table.p,method="holm")[1]
        trials.append(table)
pd.concat(nearby).to_csv(out/"local.tsv",sep="\t",index=False,float_format="%.17g")
check=pd.concat(trials)
check.to_csv(out/"alternatives.tsv",sep="\t",index=False,float_format="%.17g")
print(check[(check.model=="retained")&(check.background=="genome")&(check.rule=="minority_core")].to_string(index=False))
print("all positions",len(merged),"local adult rows",sum(map(len,nearby)),"tests",len(check),flush=True)
