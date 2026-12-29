"""Astra Python -B from research/R. Expose the split and PCA inputs before rounding."""
from pathlib import Path
import os,sys
import numpy as np
import pandas as pd
root=Path("65_histones/01_runs")
study=Path("../reviews/opus_audit/diffbind_runs")
folder=Path("verification/rna/iterations/65_partitions")
folder.mkdir(exist_ok=False)
os.environ["MPLCONFIGDIR"]=str(Path(os.environ["TMPDIR"])/"histone65_mpl")

def run(path,args,changes=(),**kwargs):
    code=path.read_text()
    for old,new in changes:
        assert code.count(old)==1,old
        code=code.replace(old,new)
    sys.argv=[str(path)]+[str(a) for a in args]
    exec(compile(code,str(path),"exec"),dict(destination=folder,__name__="__main__",**kwargs))

paths=pd.read_table(root/"tables/run_paths.tsv").set_index("label").path
marks={"H2AK119ub":("p12_ub_250823",dict(may2025="p12_ub_early_2025-05",aug2025="p12_ub_08052025",oct2026="p12_ub_261008_originaldb")),
       "H3K27me3":("p12_me3_261031_fullpeak",dict(may2025="p12_me3_early_2025-05",aug2025_CT="p12_me3_08052025_CT"))}
for mark,(name,labels) in marks.items():
    file=paths[name].replace("_diffbind_results.txt","_normalized_counts.csv")
    comparisons=[tag+"="+paths[label] for tag,label in labels.items()]
    output=folder/(mark+"_program.tsv")
    changes=[('res.sort(key=lambda t: -t[0])','''pd.DataFrame([dict(groupA="+".join(g),groupB="+".join(h),r=r) for _,r,g,h in res]).to_csv(
        destination/(mark+"_"+label+"_signed.tsv"),index=False,sep="\\t",float_format="%.17g")
    res.sort(key=lambda t: -t[0])''')]
    run(study/"code/partition_from_fullpeak.py",[file,output]+comparisons,changes,mark=mark)
one='    X = np.log2(C.loc[ov.cid_c.values, libs].values+1)'
two='''    ov[["wid","cid_c","olen"]].to_csv(destination/(mark+"_chosen.tsv"),index=False,sep="\\t")
'''+one
old='    out.append(R)'
new='''    R.to_csv(destination/(mark+"_overlap.tsv"),index=False,sep="\\t",float_format="%.17g")
    out.append(R)'''
run(study/"verify/code/v_may_partition.py",[folder/"v_may_partition.tsv"],[(one,two),(old,new)])
for mode in ("first_end","all_mates"):
    current=pd.read_table(root/"partitions"/(mode+".tsv.gz"))
    tag=folder/(mode+"_input.tsv")
    current.to_csv(tag,header=False,index=False,sep="\t")
    run(study/"code/label_partition.py",[tag,",".join(current.columns[3:]),folder/(mode+"_grouped.tsv")]+comparisons)
old='        pcs = U * s'
new=old+'''
        np.savez_compressed(destination/(mark+("_all" if label.startswith("all") else "_called")+".npz"),
                            mask=mask,scores=pcs[:,:2],var=ve[:2])'''
run(study/"code/pca_p12_marks.py",[folder/"pca_p12_marks.tsv"],[(old,new)])
run(study/"verify/code/v_pca.py",[folder/"v_pca.tsv"])
