"""Reference-only instrumentation of the original programs. Run once from research/R."""
from pathlib import Path
import os,sys
import pandas as pd
import numpy as np
import shutil
src=Path("../reviews/opus_audit/crossmark_diffbind")
root=Path("verification/rna/iterations/65_cross")
out=root/"row_checks"
out.mkdir(exist_ok=False)
(out/"results").mkdir()
os.environ["MPLCONFIGDIR"]=str(Path(os.environ["TMPDIR"])/"histone65_mpl")
def save(df,name):
    df.to_csv(out/f"{name}.tsv.gz",sep="\t",index=False)
def run(source,modify,review=False):
    program=src/("verify/code" if review else "code")/(source+".py")
    code=program.read_text().replace("Path(__file__).resolve().parents[1]","destination")
    code=code.replace('Path("/data2/codex/work/scratch/opus_audit/crossmark_diffbind")','scratch')
    for old,new in modify:
        assert old in code,(source,old)
        code=code.replace(old,new)
    assert "__file__" not in code and "/data2/codex/work/scratch/" not in code
    env=dict(__name__="reference",destination=out,scratch=root/"audit/scratch",save=save)
    sys.argv=[str(program),str(root/"review"),str(out/"results")]
    exec(compile(code,str(program),"exec"),env)
    if "main" in env: env["main"]()
for file in ["library_sizes.tsv","counts_inK27ac.tsv.gz","counts_inK27me3.tsv.gz"]:
    shutil.copyfile(root/"audit/results"/file,out/"results"/file)
mask="mm10_blacklist_greylistchip.bed"
shutil.copyfile(src/"results"/mask,out/"results"/mask)
run("lab_tables",[
 ('print(name, summary[-1])','save(t.assign(plus1=[x in bset for x in tk],start0=[x in bset0 for x in tk],dConc=dconc),name+"_lab")\n        print(name, summary[-1])'),
 ('m = merge_bed(b, gap)','m = merge_bed(b, gap)\n            save(m,k+"_merge"+str(gap))')])
run("dropped_vs_blacklist",[('    rest = b[','    save(b,name+"_candidates")\n    rest = b[')])
run("pca_and_filter",[
 ('sc, var = pca(cpm[keep])','sc, var = pca(cpm[keep])\n            save(pd.DataFrame(sc,columns=["PC1","PC2","PC3"]).assign(sample=L["sample"].values),name+"_"+subset)'),
 ('    d = nb[','    save(nb[["peak_id","max_me3","w","in_lab","max_me3_per_kb","rank_max"]],"filter_q15")\n    d = nb[')])
run("filter_and_labstats",[('    for col, thr in','    save(fc.reset_index(),"filter_q0")\n    for col, thr in')])
run("pca_check",[('        for k in range(3):','        save(pd.DataFrame(scores[:,:3],columns=["PC1","PC2","PC3"]).assign(sample=cc["sample"].values),key+"_"+sel_name)\n        for k in range(3):')],True)
run("overlap_subset",[('rows=[]','save(pk[["seqnames","start","end"]].assign(overlap_ac=ov),"overlap")\nrows=[]'),
 ('    rows.append(dict','    save(pd.DataFrame(dict(sh=sh)).rename_axis("sample").reset_index(),name+"_shares")\n    save(pd.DataFrame(dict(index=lr.index,ratio=lr.values)),name+"_ratio")\n    rows.append(dict')],True)
print("Saved",len(list(out.glob("*.gz"))),"instrumented measurement tables.")
