"""Astra python -B verification/rna/replay_65gg_audit.py from research/R.
Capture historical internal selections and model arrays in a fresh folder.
Use the original endpoints for the original run. Then check the separate
terminal-base correction using the same arithmetic at restored ends.
"""
import os,sys
from pathlib import Path
import pandas as pd
import numpy as np
root=Path.cwd()
source=root.parent/"reviews/audit_methylation"
sys.path.insert(0,str(source))
import gst_legacy_overlap as o
import gst_gene_audit as g
out=root/"verification/rna/iterations/gst"/os.environ.get("GST_GENE_CHECK","gene_audit")
out.mkdir(exist_ok=False,parents=True)
def write(d,name):
    d.to_csv(out/name,index=False,sep="\t",compression="infer")
def recover(module,func,edits,globals_extra):
    import inspect
    code=inspect.getsource(getattr(module,func))
    for old,new in edits:
        assert code.count(old)==1,old
        code=code.replace(old,new)
    ns=dict(vars(module),**globals_extra)
    exec(compile(code,str(module.__file__),"exec"),ns)
    return ns[func]
# Fixed calls, with the GTF terminal base restored independently here.
legacy=o.read_dmr("mc")
peak=pd.read_table(o.PEAKS/"MeCP2_annotated.txt").rename(columns={"seqnames":"chr"})
peak.start-=1
d=legacy.drop_duplicates(["chr","start","end","gene"])
d=d[d.chr.isin(o.AUTOSOMES)].copy()
d["end"]+=1
up=(peak.FDR<.05)&(peak.Fold>0)
dn=(peak.FDR<.05)&(peak.Fold<0)
for field,records in [("up_count",peak[up]),("down_count",peak[dn]),("tested_count",peak)]:
    d[field]=o.intervals_hit(d,records)
d["gst_class"]=np.select([(d.up_count>0)&(d.down_count>0),d.up_count>0,d.down_count>0],
                        ["both","up_only","down_only"],default="neither")
name="interval_records_autosomal_gtf"
write(d[["chr","start","end","gene","direction","up_count","down_count","tested_count","gst_class"]],name+".tsv.gz")
jack=[]
# Save deleted values in their original order, in addition to interval summaries.
def collect(t,c,pop,est):
    jack.append(dict(population=pop,estimand=est,removed=c,hyper_event1=t[0,0],
             hyper_event2=t[0,1],hypo_event1=t[1,0],hypo_event2=t[1,1],
             log_OR=np.log(t[0,0]*t[1,1]/(t[0,1]*t[1,0]))))
report=recover(o,"odds_report",[("if (t == 0).any():","collect(t,chrom,population,estimand)\n        if (t == 0).any():")],dict(collect=collect))
rows=[]
for label in ["legacy_q_dedup_inclusive","legacy_q_dedup_half_open","interval_records_half_open",
              "interval_records_autosomal_half_open",name]:
    x=d if label==name else pd.read_table(source/"results"/(label+".tsv.gz"))
    for tag,y in [(label,x),(label+"_GST_tested",x[x.tested_count>0])]:
        for event in ["legacy_events","any_up","any_down","up_only_given_unambiguous"]:
            rows.append(report(y,tag,event))
write(pd.DataFrame(rows),"all_odds.tsv")
write(pd.DataFrame(jack),"jack.tsv")

# The original join lost its index name. Replay only the failing line
# on these measured rows, then use the documented repair in the driver.
genes,annot=g.peak_aggregate(pd.read_table(g.PEAKS/"MeCP2_annotated.txt"))
write(genes.reset_index(),"all_genes.tsv.gz")
write(annot[["SYMBOL","distanceToTSS","old_weight","linear_weight","up","down"]].assign(
      input_row=annot.index+1,nearest=annot.index.isin(annot.sort_values("abs_distance",kind="stable").drop_duplicates("SYMBOL").index)),
      "assignments.tsv.gz")
mc=legacy.sort_values("dmr_qvalue",kind="stable").drop_duplicates("gene").set_index("gene").join(genes,how="inner",validate="one_to_one")
shown=set(pd.read_table(g.TABLES/"65_mecp2_bound_no_methylation_genes.tsv").gene)
try:
    mc.loc[mc.index.intersection(shown)].reset_index()[["gene","chr","start","end"]]
    raise AssertionError("Missing original failure")
except KeyError as e:
    print("Initial failure",repr(e),flush=True)
    assert "gene" in str(e)
def ratio_rows(x):
    write(x[["gene","mc_diff","hmc_diff","mean_fold","gb_log2fc","quadrant","log_ratio"]],"ratio_inputs.tsv.gz")
ratio=recover(g,"ratio_analysis",[("selected = d[d.log_ratio.notna()]","ratio_rows(d)\n    selected = d[d.log_ratio.notna()]")],dict(ratio_rows=ratio_rows))
ratio(genes,out)
print("Replayed 760 omissions, all assigned peaks, selected loci and the observed index failure",flush=True)
