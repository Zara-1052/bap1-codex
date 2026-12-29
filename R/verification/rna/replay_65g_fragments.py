"""From research/R use astra Python -B verification/rna/replay_65g_fragments.py.
Restore missing region memberships, read-rule observations and counts in
memory from the original library indices. Retain ordered integer hashes.
Only the six source modules' read-only steps run. No original main writer
is reached. All local writes are restricted to a new verification folder.
"""
from pathlib import Path
import os, sys, types, hashlib
import numpy as np, pandas as pd, h5py

sys.dont_write_bytecode = True
root = Path("../reviews/opus_audit").resolve()
out = Path(os.environ.get("GST_REFERENCE", "verification/rna/iterations/gst/original")).resolve()
out.mkdir(parents=True, exist_ok=False)
os.environ["MPLCONFIGDIR"] = str(Path(os.environ["TMPDIR"])/"mpl")
def load(relative, cut=None, edits=()):
    p=root/relative
    code=p.read_text()
    print(relative,hashlib.sha256(code.encode()).hexdigest(),flush=True)
    if cut:
        assert code.count(cut)==1
        code=code.split(cut)[0]
    for a,b in edits:
        assert code.count(a)==1
        code=code.replace(a,b)
    obj=types.ModuleType(p.stem)
    obj.__file__=str(p)
    obj.records=[]
    exec(compile(code,str(p),"exec"),obj.__dict__)
    return obj
sampling=load("gst_runs/code/count_regions.py")
draw=sampling.sample_regions()
draw.to_csv(out/"sampled.tsv",sep="\t",index=False)
lengths=load("gst_young/verify/code/frag_len.py","for b in sorted(glob.")
pd.DataFrame(lengths.wins,columns=["chrom","start0"]).to_csv(out/"lengths.tsv",sep="\t",index=False)
rules=load("gst_runs/verify/code/v_s48_rules.py",edits=[
    ('    return d\n','    records.append(d.assign(label=label,column=col,source_row=pick+1))\n    return d\n')])
pd.concat(rules.records).to_csv(out/"s48.tsv",sep="\t",index=False)

# Rebuild the original genome intervals, including tied promoter
# assignments and book-ended overlaps, before counting any molecules.
y=load("gst_young/code/count.py")
sets={k:y.read_set(k,p) for k,p in y.SETS.items()}
sets["union"]=y.union(sets)
f=load("gst_scale/code/frags.py")
lab=pd.read_table("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt",quoting=3,low_memory=False)
lab["peak_id"]=np.arange(len(lab))
lab=lab.loc[lab.seqnames.isin(f.AUT)].copy()
lab=lab.assign(chrom=lab.seqnames,a=lab.start-1,b=lab.end)
gene=pd.read_table("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_mc_control__mutant_20260402_191818.bed")
gene=gene.sort_values("dmr_qvalue",kind="stable").drop_duplicates("Name")
gene=gene.assign(chrom="chr"+gene.Chromosome.astype(str),a=gene.Start,b=gene.End)
gene=gene[gene.chrom.isin(f.AUT)]
for label,d in (("feb",lab),("genes",gene)):
    d[["peak_id" if label=="feb" else "Name","chrom","a","b"]].to_csv(out/(label+".tsv.gz"),sep="\t",index=False)
lib=pd.read_table(root/"gst_scale/results/lib_table.tsv")
rows=[]
def record(track,label,kind,values):
    data=np.asarray(values,dtype="<i4")
    rows.append([track,label,kind,len(data),data.sum(),hashlib.sha256(data.tobytes()).hexdigest()])
for r in lib.itertuples():
    print("Recovering",r.track,flush=True)
    with h5py.File(r.h5,"r") as h:
        assert h.attrs["path"]==r.bam
    fragments=y.load(r.h5)
    for kind,q,u in (("q15",15,False),("q30u",30,True),("q0",0,False)):
        processed={}
        for c,(s,e,quality,unique) in fragments.items():
            mask=quality>=q
            if u: mask &= unique
            processed[c]=(np.sort(s[mask]),np.sort(e[mask]),np.sort((s[mask]+e[mask])//2))
        record(r.track,"feb",kind,f.count_table(processed,lab))
        if kind=="q30u":
            record(r.track,"genes",kind,f.count_table(processed,gene,how="mid"))
            record(r.track,"genes","restored",f.count_table(processed,gene.assign(b=gene.b+1),how="mid"))
        if kind!="q0":
            for name,d in sets.items(): record(r.track,name,kind,y.count(fragments,d,q,u))
    del fragments,processed
pd.DataFrame(rows,columns=["track","set","rule","n","sum","sha256"]).to_csv(out/"matrices.tsv",sep="\t",index=False)
print("Recovered",len(rows),"vectors")
