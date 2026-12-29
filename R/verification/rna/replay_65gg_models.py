"""Astra python -B verification/rna/replay_65gg_models.py from research/R.
Capture the populations, coefficients, predictions and genomic omissions
that were not exported by the original verification programs."""
import sys,inspect,os
from pathlib import Path
import numpy as np
import pandas as pd
root=Path.cwd()
source=root.parent/"reviews/audit_methylation"
sys.path.insert(0,str(source))
import compartment_audit as c
import model_audit as m
import emseq_handoff_audit as e
out=root/"verification/rna/iterations/gst"/os.environ.get("GST_MODEL_CHECK","gene_models")
out.mkdir(parents=True,exist_ok=False)
def write(d,name):
    d.to_csv(out/name,sep="\t",index=False)
def recover(module,fn,edits,extra):
    text=inspect.getsource(getattr(module,fn))
    for old,new in edits:
        assert text.count(old)==1,old
        text=text.replace(old,new)
    ns=dict(vars(module),**extra)
    exec(compile(text,str(module.__file__),"exec"),ns)
    return ns[fn]

# Save both genotype means, each subtraction and leave-one estimates.
source_rows=pd.read_table(root.parent/"investigations/spatial/legacy/adult_genes.tsv.gz")
shift=pd.read_table(c.TABLES/"91_per_gene_shift_stoichiometry.tsv")
snapshots=[]
def trace_omissions(frame,func):
    auto=frame[frame.chrom.isin(c.AUTOSOMES)]
    values=[func(auto[auto.chrom!=chr]) for chr in c.AUTOSOMES]
    snapshots.append(values)
    return c.loo_interval(frame,func)
def trace_means(d,name):
    keys=["name","chrom","start","end","analysis"]
    values=[f"{kind}_{mark}_b{batch}" for batch in (1,2) for mark in ["mc","hmc","share"] for kind in ["ctrl","mut","delta"]]
    write(d[keys+values],name+".tsv.gz")
f=recover(c,"baseline_checks",[("b=batch_variables(data)","b=batch_variables(data)\n    trace_means(b,'baseline')")],
          dict(trace_means=trace_means,loo_interval=trace_omissions))
f(shift,source_rows)
# The original computed the same interval three times per baseline.
assert len(snapshots)==15
for i in range(0,15,3):assert snapshots[i]==snapshots[i+1]==snapshots[i+2]
snapshots=snapshots[::3]
f=recover(c,"slopes_by_group",[("d=d.dropna(subset=cols)","d=d.dropna(subset=cols)\n    trace_means(d,'slopes')")],
          dict(trace_means=trace_means,loo_interval=trace_omissions))
f(source_rows)
write(pd.DataFrame(snapshots,columns=c.AUTOSOMES),"omissions.tsv")

# Preserve the order of each regression matrix and full coefficients.
def capture(label,df,result,x,y):
    frame=df[["gene","chr","start","end"]].copy()
    frame["target"]=y
    frame["linear"]=x@result.params
    frame["fitted"]=result.fittedvalues
    write(frame,label+"_fit.tsv.gz")
    np.save(out/(label+"_matrix.npy"),x)
    np.save(out/(label+"_beta.npy"),result.params)
test=recover(m,"logistic_aucs",[("assert result.converged","assert result.converged\n        capture(label,df,result,x,y)")],
             dict(capture=capture))
def save_continuous(q):
    trace_means(q.rename(columns={"gene":"name","chr":"chrom"}),"matched")
    write(q[["gene","k119ub","atac_count","cpg_density","gb_log2fc"]],"continuous.tsv.gz")
fn=recover(m,"section23_and_24",[("q=q.dropna(subset=required)","q=q.dropna(subset=required)\n    save_continuous(q)"),
        ("exact=pd.read_table(out/'GST_no_mC_count_reanalysis.tsv')","return\n    exact=None")],
            dict(save_continuous=save_continuous,logistic_aucs=test))
fn(out)
m.section62(out)
def save_cut(name,marker,z,a,b):
    write(pd.DataFrame(dict(gene_name=z.gene_name,focal=a,positive=b)),name+"_"+marker+".tsv.gz")
fn=recover(e,"main",[("odds=odds_ratio(t)","save_cut(name,marker,z,a,b)\n            odds=odds_ratio(t)")],
           dict(save_cut=save_cut))
sys.argv=["replay","--output",str(out)]
fn()
print("Saved",len(snapshots),"sets of chromosome omissions, all seven AUC fits, continuous design and EM selections")
