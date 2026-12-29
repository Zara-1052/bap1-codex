"""Independent checks for 30j2–4. Run from research/R under astra.

Read native summary and raw BigWig means independently. Evaluate only the
two pure plotting functions from the inspected lab script in memory, never
its I/O. Keep numerical reference data separate from the R calculations.
"""
from pathlib import Path
import ast, hashlib, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pyBigWig
import scipy
from scipy import stats

lab=Path(os.environ.get("LAB_RS","/data2/rs_256"))
folder=lab/"hic/cool/paper/Figure2_active_cis_loops"
script=folder/"scripts/k27ac_contact_scatter.py"
book=lab/"hic/cool/paper/reference/diffbind/fullpeak_diffbind/adult_H3K27ac_annotated.xlsx"
plot=folder/"Figure2_plot.ipynb"
ac=lab/"hic/ref_bigwigs/H3K27acCtrl.bw"
source=folder/"results/F2K_k27ac_contact_bins.csv"
root=Path("30_loops/tables")
out=Path("verification/contacts")
print(np.__version__,pd.__version__,scipy.__version__,pyBigWig.__version__,matplotlib.__version__)
for p in [ac,script,book,plot,source,lab/"hic/merged_all_results.tsv"]:
    print(p,hashlib.sha256(p.read_bytes()).hexdigest())

# Read one call per distinct interval. This API does not expose the
# zoom payloads used independently in 30j2.
arms=pd.read_csv(root/"ac_signal_arms.tsv.gz",sep="\t",usecols=["chrom","start","end"])
track=pyBigWig.open(str(ac))
print("Header",track.header())
arms["k27ac_bw"]=[track.stats(ch,int(s),int(e),type="mean")[0] for ch,s,e in arms.itertuples(index=False)]
arms["native_mean"]=[track.stats(ch,int(s),int(e),type="mean",exact=True)[0]
                     for ch,s,e in arms[["chrom","start","end"]].itertuples(index=False)]
track.close()
arms.to_csv(out/"30j2_decoder.tsv.gz",sep="\t",index=False)

# The former annotated matrix has been removed. Obtain the observed
# fold per VC winner from the old merged release, score acetylation
# directly against the control BED, and intersect all summit rows.
import bioframe as bf
peaks=pd.read_excel(book,usecols=["seqnames","start","end","FDR","Fold","Conc_ctrl"])
peaks=peaks.rename(columns={"seqnames":"chrom"})
peaks["peak_row"]=np.arange(len(peaks))+2
marks=pd.read_table(lab/"workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed",
                    header=None,usecols=[0,1,2],names=["chrom","start","end"])
old=pd.read_table(lab/"hic/merged_all_results.tsv")
pieces=[]
for arm in [1,2]:
    t=str(arm)
    q=old.loc[:,["loop_id","chr"+t,"start"+t,"end"+t,"logFC"]].copy()
    q.columns=["loop_id","chrom","start","end","logFC"]
    q["anchor"]=arm
    # Legacy overlap treats the BED start as inclusive 1-based.
    left=q[["chrom","start","end"]].copy()
    left["start"]-=1
    positive=bf.overlap(left,marks,how="inner",return_index=True)["index"].unique()
    pieces.append(q.loc[positive])
previous=pd.concat(pieces,ignore_index=True)
overlap=bf.overlap(previous,peaks,how="inner",return_index=True)
matches=overlap.loc[overlap.groupby("index")["FDR_"].idxmin()].set_index("index")
previous["peak_row"]=matches["peak_row_"]
previous["k27ac_fold"]=matches["Fold_"]
previous["k27ac_db"]=matches["Conc_ctrl_"]
previous=previous.merge(arms,on=["chrom","start","end"],how="left",validate="m:1")
previous.to_csv(out/"30j2_old.tsv.gz",index=False,sep="\t",na_rep="NA")

# Extract the two drawing functions without launching the script.
assert hashlib.sha256(script.read_bytes()).hexdigest()=="a92d862a44f72d26e531ca2232e184d9b60c45d8473eac52b3b516a0692f8ceb"
source_text=script.read_text()
ns={"np":np,"pd":pd,"stats":stats,"NEUTRAL":"#777777","KO":"#123456","MARK":{"K27ac":"#998877"}}
for function in ast.parse(source_text).body:
    if isinstance(function,ast.FunctionDef) and function.name in ("panel","spearman_pstr"):
        exec(compile(ast.Module([function],type_ignores=[]),str(script),"exec"),ns)
current=pd.read_csv(source).merge(arms.drop(columns="k27ac_bw"),on=["chrom","start","end"],how="left",validate="m:1")
print("Rows",len(current),"earliest",len(previous))
stats_rows=[]
points=[]
grades=[]
other=pd.read_csv(root/"ac_grade_input.tsv.gz",sep="\t",float_precision="round_trip")
for edition in ["mariner","earlier","earlier_wide","later_lab","finest"]:
    frame=other[other.edition==edition]
    if edition=="later_lab":frame=current
    if edition=="mariner":frame=previous
    for axis,field in zip(["delta_fold","bigwig","diffbind","native"],["k27ac_fold","k27ac_bw","k27ac_db","native_mean"]):
        logx=axis in ("bigwig","native")
        fig,ax=plt.subplots(figsize=(4,3))
        rho,_,n,g=ns["panel"](ax,frame[field].values,frame.logFC.values,"axis",logx)
        x=frame[field]
        x=np.log10(x) if logx else x
        d=frame.loc[np.isfinite(x),["loop_id","chrom","start","end"]].copy()
        d["x"]=x.loc[d.index]
        d["y"]=frame.logFC.loc[d.index]
        q,bounds=pd.qcut(d.x,10,duplicates="drop",retbins=True,labels=False)
        d["decile"]=q+1
        tails=np.percentile(d.y,[.5,99.5])
        d["visible"]=d.y.between(*tails)
        visible=d.loc[d.visible,["x","y"]].to_numpy()
        np.testing.assert_array_equal(visible,ax.collections[0].get_offsets())
        d["edition"]=edition
        d["x_axis"]=axis
        points.append(d)
        g=g.reset_index(drop=True)
        g["edition"]=edition
        g["x_axis"]=axis
        g["decile"]=np.arange(len(g))+1
        g["n"]=d.groupby("decile").size().values
        g["shown"]=d.groupby("decile").visible.sum().values
        g["left"]=bounds[:-1]
        g["right"]=bounds[1:]
        grades.append(g)
        xx,yy=ax.lines[1].get_data()
        slope=(yy[1]-yy[0])/(xx[1]-xx[0])
        intercept=yy[0]-slope*xx[0]
        title=ns["spearman_pstr"](rho,n)
        print(edition,axis,n,rho,title,len(visible))
        stats_rows.append([edition,axis,n,len(visible),rho,slope,intercept,*xx,*tails,*ax.get_ylim(),title])
        plt.close(fig)
pd.DataFrame(stats_rows,columns=["edition","x_axis","n","shown","rho","slope","intercept","xmin","xmax",
    "tail_low","tail_high","ymin","ymax","reported"]).to_csv(out/"30j3_labels.tsv",sep="\t",index=False)
pd.concat(grades,ignore_index=True).to_csv(out/"30j3_grades.tsv",sep="\t",index=False)
pd.concat(points,ignore_index=True).to_csv(out/"30j3_points.tsv.gz",sep="\t",index=False)
