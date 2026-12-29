"""Astra python -B verification/rna/replay_65gg_sensitivity.py from research/R.
Independent check of the corrected data in 65gg19/20. It begins with
the cell labels from the separate three-control annotation in 65gg16.
The 5mCG, 5hmCG, annotated peaks and workbook measurements are reread.
"""
import sys,os
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score
root=Path.cwd()
source=root.parent/"reviews/audit_methylation"
sys.path.insert(0,str(source))
from gst_legacy_overlap import ROOT,DOWNSTREAM,read_dmr
from compartment_audit import batch_variables
from model_audit import ols_r2
base=root/"verification/rna/iterations/gst"
out=base/os.environ.get("GST_ALIGN_PROOF","matched_features")
out.mkdir(exist_ok=False)
key=["gene","chr","start","end"]
read=lambda p:pd.read_table(p,float_precision="round_trip")
extract=read(DOWNSTREAM/"modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/Extract_20260402_190326/Extract_hmc_regional-frac_20260402_190326.tsv.gz")
extract=extract.rename(columns={"Name":"gene","Chromosome":"chr","Start":"start","End":"end"})
extract["chr"]="chr"+extract.chr.astype(str)
extract["wt_hmc"]=(extract.iloc[:,3]+extract.iloc[:,5])/2
ub=read(DOWNSTREAM/"data/k119ub_gene_signal.tsv").rename(columns={"symbol":"gene"})
rna=pd.read_excel(ROOT/"repos/mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx",
                  sheet_name="Output",usecols=["ensembl_gene_id","baseMean"]).rename(columns={"ensembl_gene_id":"gene"})
rna["log_expression"]=np.log10(rna.baseMean+1)
links=read(base/"raw_consensus/atac_baseline_links.tsv.gz")
results=[]
def run(data,label,target,models):
    data=data.copy()
    for field in set(sum(models.values(),[])):
        data[field]=data[field].map(lambda x:float(f"{x:.15g}"))
    y=data[target].astype(int)
    data[key+[target]+sorted(set(sum(models.values(),[])))].to_csv(out/(label+".tsv.gz"),sep="\t",index=False)
    for name,cols in models.items():
        x=data[cols].to_numpy(dtype=float)
        x=sm.add_constant((x-x.mean(0))/x.std(0))
        beta=sm.GLM(y,x,family=sm.families.Binomial()).fit().params
        v,idx=np.unique(x,axis=0,return_inverse=True)
        score=(v@beta.to_numpy())[idx]
        r=roc_auc_score(y,score)
        results.append(dict(label=label,model=name,n=len(data),called=int(y.sum()),auc=r,
                         first_slope=beta.iloc[1],ties_shared=len(x)-len(v)))
        print(label,name,len(x),r,flush=True)
form_h={"baseline_hmc":["wt_hmc"],"baseline_K119ub":["gb_ctrl_signal"],"both":["wt_hmc","gb_ctrl_signal"]}
form_m={"baseline_K119ub_and_ATAC_and_density":["k119ub","atac_count","cpg_density"],
        "baseline_hmc_and_ATAC":["baseline_hmc","atac_count"],"baseline_K119ub_only":["k119ub"],
        "full":["k119ub","atac_count","cpg_density","baseline_mc","baseline_hmc","log_gene_length","log_expression"]}
for assay in ("hmc","mc"):
    calls=read_dmr(assay).sort_values("dmr_qvalue",kind="stable").drop_duplicates("gene")
    calls=calls.merge(ub[["gene","gb_ctrl_signal"]],on="gene",validate="one_to_one")
    calls["significant"]=calls.dmr_qvalue<.05
    calls["hyper_dmr"]=calls.significant & (calls.mod_difference>0)
    for paired in [False,True]:
        if paired:d=calls.merge(extract[key+["wt_hmc"]],on=key,validate="one_to_one")
        else:d=calls.merge(extract[["gene","wt_hmc"]].drop_duplicates("gene"),on="gene",validate="one_to_one")
        d=d.dropna(subset=["wt_hmc","gb_ctrl_signal"])
        if assay=="hmc":
            run(d,"paired_h" if paired else "original_h","significant",form_h)
            continue
        d=d.merge(rna[["gene","log_expression"]].dropna().drop_duplicates("gene"),on="gene",validate="one_to_one")
        d=d.rename(columns={"gb_ctrl_signal":"k119ub","wt_hmc":"baseline_hmc","mean_mod_group_1":"baseline_mc"})
        d["cpg_density"]=d.num_contexts/(d.end-d.start)
        d["log_gene_length"]=np.log10(d.end-d.start)
        for mode in ["as_written","half_open"]:
            for release in (["v321"] if paired else ["v320","v321","v322"]):
                counts=links.loc[links.geometry==mode,release].dropna().value_counts()
                t=d.join(counts.rename("atac_count"),on="gene",how="inner",validate="one_to_one")
                name=("paired_first" if mode=="as_written" else "paired_bed") if paired else mode+"_"+release
                run(t,name,"hyper_dmr",form_m)
                if name=="paired_bed":corrected=t.copy()
pd.DataFrame(results).to_csv(out/"predictions.tsv",index=False,sep="\t")

# The continuous comparison uses the batch means in place of the
# section-24 predictor. Check the altered ATAC count on those loci too.
full=batch_variables(pd.read_table(root.parent/"investigations/spatial/legacy/adult_genes.tsv.gz"))
full=full.rename(columns={"chrom":"chr","name":"gene"})
q=corrected.merge(full,on=key,validate="one_to_one").merge(ub[["gene","gb_log2fc"]],on="gene",validate="one_to_one")
q=q[q.analysis]
columns=["k119ub","atac_count","cpg_density","gb_log2fc"]+[f"{a}_{b}_b{i}" for a in ["ctrl","delta"] for b in ["mc","hmc"] for i in [1,2]]
q=q.dropna(subset=columns)
q[key+columns].to_csv(out/"continuous.tsv.gz",sep="\t",index=False)
rows=[]
for b in (1,2):
    for a in (1,2):
        h=f"ctrl_hmc_b{a}"
        m=f"ctrl_mc_b{a}"
        for features in [["k119ub","cpg_density","atac_count"],["gb_log2fc","cpg_density","atac_count"],
                         [h,"atac_count"],[h,m,"atac_count"],[h,m,"atac_count","gb_log2fc"]]:
            rows.append(dict(target_batch=b,predictor_batch=a,n=len(q),R2=ols_r2(q,f"delta_mc_b{b}",features)))
pd.DataFrame(rows).to_csv(out/"continuous.tsv",index=False,sep="\t")
print("Checked",len(results),"binary and",len(rows),"continuous models")
