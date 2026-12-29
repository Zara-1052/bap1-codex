# Independent reference check, run with the retained astra interpreter.
# Input is the original fragment table and autosomal bin label release.
# Neither the R memberships nor the R results enter this calculation.
import csv, os, platform
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyBigWig as bw
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
retained = Path(os.getenv("BAP1_WORK","/data2/codex/work"))/"retained"
folder = Path("verification/chromatin/discussion") / os.getenv("BAP1_BIVALENT_CHECK","source1")
folder.mkdir(exist_ok=False,parents=True)
peak = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K4me3_ctrl.bed")
k4=pd.read_csv(peak,sep="\t",usecols=[0,1,2],names=["chrom","start","end"])
chromosomes = ["chr"+str(n) for n in range(1,20)]
print(platform.python_version(),np.__version__,pd.__version__,pa.__version__,bw.__version__)
# Encode no bivalent evidence, K27me3 plus other activity, and
# K27me3 plus K4me3 separately. Derive every retained index directly.
labels={}
blocks={}
members=[]
with np.load(retained/"opus/ub_composition/labels_50bp.npz") as lab:
    for chrom in chromosomes:
        value=(lab["lab_"+chrom]==5).astype(np.uint8)
        mark=np.zeros(len(value),dtype=bool)
        for region in k4[k4.chrom==chrom].itertuples():
            mark[region.start//50:(region.end-1)//50+1]=True
        value[mark & (value==1)] = 2
        labels[chrom] = value
        idx=np.flatnonzero(value)
        members.append(pd.DataFrame(dict(chrom=chrom,start=idx*50,k4=value[idx]==2)))
        # Get the actual BigWig intervals for the union of nearby domains.
        # Each block spans at most the gap between neighboring query bins.
        splits=np.split(idx,np.flatnonzero(np.diff(idx)>200)+1)
        blocks[chrom]=[(int(v[0])*50,int(v[-1]+1)*50,v) for v in splits]
pd.concat(members).to_csv(folder/"bins.tsv.gz",index=False,sep="\t")
observations=[]
for sample in csv.DictReader(open("../investigations/ub_composition/lab_trace/results/factors.tsv"),delimiter="\t"):
    # IDs come directly from the public sample sheet. Do not use filename arithmetic.
    names=pd.read_csv("../investigations/ub_composition/results/library_shares.tsv",sep="\t")
    entry=names[names.public_name=="H2AK119ubLate"+sample["lib"]].iloc[0]
    run=entry.srr
    path=retained/"fragments"/(run+".parquet")
    fragments=pq.read_table(path,columns=["ch","left","span","mapq"],use_threads=False).to_pandas()
    eligible=fragments.loc[fragments.mapq>=30].drop_duplicates(["ch","left","span"])
    del fragments
    track=bw.open("/data/rs_256/genomewide_plots/H2AK119ub"+sample["lib"]+".bw")
    for number,d in eligible.groupby("ch"):
        chrom="chr"+str(number)
        midpoint=((d.left.to_numpy(dtype=np.int64)+d.span.to_numpy(dtype=np.int64)//2)//50)
        which=labels[chrom][midpoint]
        total=np.zeros(3)
        for start,end,ix in blocks[chrom]:
            signal=track.values(chrom,start,end,numpy=True)
            heights=np.nan_to_num(signal.reshape(-1,50)).sum(axis=1,dtype=float)
            total += np.bincount(labels[chrom][ix],weights=heights[ix-start//50],minlength=3)
        observations.append(dict(lib=sample["lib"],chr=chrom,srr=run,n_all=len(d),
               broad=(which>0).sum(),narrow=(which==2).sum(),
               signal_broad=total[1]+total[2],signal_narrow=total[2]))
    track.close()
    del eligible
    print(sample["lib"],run,len(observations),"completed chromosome rows",flush=True)
pd.DataFrame(observations).to_csv(folder/"bivalent.tsv",sep="\t",index=False,float_format="%.17g")

