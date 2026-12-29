"""Astra python -B verification/rna/replay_65gd_local.py from research/R.
Keep the original gene universe, re-run local estimands with all assignments
and chromosome omissions, and recover both versions of the verifier."""
from pathlib import Path
import os,sys
import pandas as pd
import numpy as np
root=Path.cwd()
research=root.parent
study=research/"reviews/opus_audit/gst_runs"
base=root/"verification/rna/iterations/gst"
tables=base/os.environ.get("GST_HANDOFF_CHECK","handoffs")
destination=base/os.environ.get("GST_LOCAL_PROOF","local_review")
assert (tables/"feb_reannotated.tsv.gz").is_file()
destination.mkdir(exist_ok=False)
result=destination/"results"
result.mkdir()
sys.path[:0]=[str(research/"code/core"),str(research/"reviews/final")]
os.environ.update(RESEARCH=str(research),WORK="/data2/codex/work",REPOS="/data2/codex/repos")
old_scr="/data2/codex/work/scratch/opus_audit/gst_runs"
def put(frame,name):
    frame.to_csv(destination/name,sep="\t",index=False)
def once(code,old,new):
    assert code.count(old)==1,old
    return code.replace(old,new)
def local_script(file):
    text=(study/"code"/file).read_text()
    text=text.replace(old_scr,str(destination))
    text=text.replace("Path(__file__).resolve().parents[1]","destination")
    assert old_scr not in text and "__file__" not in text
    return text
def sample(table,peak,keep):
    z=peak[["SYMBOL","seqnames","start","end","Fold","FDR"]].copy()
    z["keep"]=keep
    put(z,"peak_filter_"+table+".tsv.gz")
code=local_script("local_gst.py")
code=once(code,"    n_local = peak[clean]",'    sample(sys.argv[1],peak,clean)\n    n_local = peak[clean]')
local=dict(__name__="local_review",destination=destination,sample=sample)
exec(compile(code,"local_gst.py","exec"),local)
assert local["HERE"]==destination
helper=local["check"]
est=helper.estimands
record=[]
def capture(q,flag,call,fields):
    r=est(q,flag,call,fields)
    omitted=set(local["AUTO"])-set(q.chrom)
    assert len(omitted)<2
    record.append(dict(table=sys.argv[1],strata="+".join(fields) or "none",
        omitted=next(iter(omitted),"none"),**dict(zip(
          ["gain_coord","n_gain","rest_coord","n_rest","pct_gain","pct_rest","gap_pp","log_odd","n_strata","ess_gain","ess_rest"],r))))
    return r
helper.estimands=capture
feb=Path("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt")
aug=tables/"aug_annotated.tsv.gz"
reannot=tables/"feb_reannotated.tsv.gz"
for label,path in [("feb_lab",feb),("aug",aug),("feb_reannot",reannot),("feb_lab_restricted_to_aug_local",feb)]:
    sys.argv=["local_gst.py",label,str(path)]
    if label.endswith("_local"):
        sys.argv.append(str(destination/"aug_local_genes.txt"))
    local["main"]()
    if label=="aug":
        names=local_script("gene_lists.py")
        names=once(names,"S / 'aug_annotated.tsv.gz'","tables / 'aug_annotated.tsv.gz'")
        for variant in ["symbols","local"]:
            sys.argv=["gene_lists.py",variant]
            exec(compile(names,"gene_lists.py","exec"),dict(destination=destination,tables=tables))
put(pd.DataFrame(record),"deletions.tsv")
code=local_script("gene_label_agreement.py")
exec(compile(code,"gene_label_agreement.py","exec"),dict(destination=destination))
v=study/"verify/code"
source=(v/"v_g3_local.py").read_text()
path=str(study/"verify/results/v_g3_local.tsv")
for variant in ("written","restored"):
    output=destination/(variant+".tsv")
    code=once(source,path,str(output))
    if variant=="restored":
        code=once(code,"def labels(p, rule):","def labels(p, rule):\n    p=p.copy()\n    p.start-=1")
    def record_links(rule,ov):
        name="feb" if len(traces)%2==0 else "aug"
        traces.append(name)
        put(ov[["gene","chrom","start","end","SYMBOL_p","start_p","end_p","gain_p"]],
            f"{variant}_{rule}_{name}_hits.tsv.gz")
    traces=[]
    code=once(code,"    g = ov.groupby","    record_links(rule,ov)\n    g = ov.groupby")
    assert path not in code
    ns=dict(record_links=record_links)
    exec(compile(code,"v_g3_local.py","exec"),ns)
    assert len(traces)==4
code=(v/"v_g3_gate_diff.py").read_text()
assert "to_csv" not in code and "write" not in code
exec(compile(code,"v_g3_gate_diff.py","exec"),{})
print("Finished",len(record),"deletion and full comparisons")
