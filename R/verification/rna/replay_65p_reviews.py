"""From research/R in astra, python -B verification/rna/replay_65p_reviews.py.
Inputs from replay_65p_inputs.R. Run the audit then the independent verifier.
Recover original full-precision tables, interval memberships and random streams.
The only file writers are redirected to a new directory before execution.
"""
from pathlib import Path
import sys,os,hashlib,types,gzip
import numpy as np
import pandas as pd

root=Path("../reviews/opus_audit/meth_result5").resolve()
inputs=Path(os.environ.get("METH5_REPLAY","verification/rna/iterations/65_panels/source")).resolve()
out=Path(os.environ.get("METH5_CAPTURE","verification/rna/iterations/65_panels/reviews")).resolve()
out.mkdir(parents=True,exist_ok=False)
res=out/"results"
ver=out/"verify"
hist=out/"first"
for folder in (res,ver,hist): folder.mkdir()
os.environ["MPLCONFIGDIR"]=str(Path(os.environ["TMPDIR"])/"mpl")
sys.dont_write_bytecode=True
wire=[]
arrays={}
original_read=pd.read_csv
original_save=pd.DataFrame.to_csv
def restored(path,*a,**kw):
    p=Path(path)
    if inputs in p.parents and not p.exists(): p=Path(str(p)+".gz")
    return original_read(p,*a,**kw)
pd.read_csv=restored
def logged(frame,path,*a,**kw):
    p=Path(path)
    assert p.parent in (res,ver,hist,out),p
    if p.name=="gst_peaks_ctrl_signal.tsv.gz":
        # Historical scratch file, now retained as arrays below.
        return
    if p.parent!=hist and len(frame)<1000:
        value=frame.reset_index() if kw.get("index",True) else frame.reset_index(drop=True)
        if p.name=="verify_key_numbers.tsv": value["value"]=value["value"].astype(str)
        value.to_parquet(out/(p.name+".parquet"),index=False,compression="zstd")
    original_save(frame,p,*a,**kw)
    if p.parent==hist: return
    old=root/("results" if p.parent==res else "verify/results")/p.name
    def checksum(f):
        data=gzip.open(f,"rb").read() if f.suffix==".gz" else f.read_bytes()
        return hashlib.sha256(data).hexdigest()
    if old.exists():
        wire.append([p.name,len(frame),checksum(p),checksum(old)])
        print("Archive exact after decoding",p.name,wire[-1][-1]==wire[-1][-2],flush=True)
pd.DataFrame.to_csv=logged

def run(file,name,edits=(),args=()):
    src=root/file
    code=src.read_text()
    print(file,hashlib.sha256(code.encode()).hexdigest(),flush=True)
    for old,new in edits:
        assert code.count(old)==1,old
        code=code.replace(old,new)
    mod=types.ModuleType(name)
    mod.__file__=str(src)
    mod.__dict__.update(outdir=out,inputs=inputs,arrays=arrays,record_fit=record_fit,
                        record_chrom=record_chrom,chrom_names=chrom_names)
    sys.modules[name]=mod
    sys.argv=[str(src),*map(str,args)]
    exec(compile(code,file,"exec"),mod.__dict__)
    return mod

def record_fit(name,m):
    print(name,m.mle_retvals["converged"],m.mle_retvals["iterations"],m.params)
    arrays[name+"_coef"]=m.params.to_numpy()
    arrays[name+"_CI"]=m.conf_int().to_numpy()
    arrays[name+"_design"]=m.model.exog
    arrays[name+"_outcome"]=m.model.endog.astype(np.int8)
    arrays[name+"_idx"]=m.model.data.row_labels.to_numpy(np.int32)
    arrays[name+"_fitted"]=np.asarray(m.predict())
    arrays[name+"_iter"]=np.array([m.mle_retvals["iterations"],m.mle_retvals["converged"]],np.int32)

chrom_names=[]
def record_chrom(values,draws,keys):
    i=len(chrom_names)+1
    chrom_names.append(keys)
    ids={k:j for j,k in enumerate(keys)}
    arrays[f"draws{i}"]=np.array([[ids[k] for k in row] for row in draws],np.uint8)
    arrays[f"values{i}"]=np.asarray(values)
    arrays[f"keys{i}"]=np.asarray(keys)
common=run("code/common.py","common",[
    ('OUT = ROOT / "research/reviews/opus_audit/meth_result5"','OUT = outdir'),
    ('SCRATCH = ROOT / "work/scratch/opus_audit/meth_result5"','SCRATCH = inputs'),
    ('    vals = []','    vals = []\n    draws=[]'),
    ('        boot = pd.concat','        draws.append(pick)\n        boot = pd.concat'),
    ('    vals = np.asarray(vals)','    vals = np.asarray(vals)\n    record_chrom(vals,draws,keys)')])
p1=run("code/part1_selection.py","p1",[
    ('    g = d.assign(bin=cut)','    arrays["bin_"+mark]=cut.cat.codes.to_numpy()\n    g = d.assign(bin=cut)')])
for mark in ("mc","hmc"):
    arrays[mark+"_q"]=getattr(p1,mark)["dmr_qvalue"].to_numpy()
    arrays[mark+"_effect"]=getattr(p1,mark)["mod_difference"].to_numpy()
    arrays[mark+"_paired"]=p1.paired[mark+"_diff"].to_numpy()
arrays["analysis"]=p1.ana.to_numpy()
arrays["model_q"]=p1.er["q"].to_numpy()
arrays["model_beta"]=p1.er["beta"].to_numpy()
arrays["model_delta"]=p1.er["delta"].to_numpy()
p1b=run("code/part1b_null_coupling.py","p1b")
p2=run("code/part2_states.py","p2")
arrays["cpg5"]=p2.gm2.cpg_quintile.cat.codes.to_numpy()
arrays["state_join"]=p2.j.source_idx.to_numpy()
p2b=run("code/part2b_promoter_pairs.py","p2b",[
    ('    for s in ["Active_Promoter"', '    arrays[mark+"_prom_idx"]=j.Start.to_numpy()\n    for s in ["Active_Promoter"')])
p3=run("code/part3_gst_polycomb.py","p3",[
    ('    s = cells[idx].sum(axis=1)','    i=len(chrom_names)+1\n    chrom_names.append(list(t.chr.unique()))\n    arrays[f"or_samples{i}"]=idx.astype(np.uint8)\n    arrays[f"or_cells{i}"]=cells\n    s = cells[idx].sum(axis=1)'),
    ('    return np.exp(np.quantile(lor','    arrays[f"or_log{i}"]=lor\n    return np.exp(np.quantile(lor')])
arrays["peak10"]=p3.g.conc_decile.to_numpy()
arrays["genes5"]=p3.u.npk_q.to_numpy()
arrays["gene_order"]=p3.u.gene.to_numpy(str)
p3b=run("code/part3b_k27me3_signal.py","p3b",[
    ('STATES.parent / "gst_peaks_ctrl_signal.tsv.gz"','outdir / "gst_peaks_ctrl_signal.tsv.gz"')])
for mark in ("k27me3","k119ub"): arrays[mark]=p3b.g[mark+"_ctrl"].to_numpy()
arrays["k27me3_bins"]=p3b.g.k27me3_decile.cat.codes.to_numpy()
p63=run("code/check_63_states.py","p63")
common.RES=hist
initial=run("code/part4_sections68_70.py","p4first",[
    (f'm["{k}"] = m.{k}.astype(str).str.upper() == "TRUE"',f'm["{k}"] = m["{k}"].astype(str) == "TRUE"')
    for k in ("mc_sig","hmc_sig")])
assert initial.out.n_dots_sec70.sum()==0
common.RES=res
p4=run("code/part4_sections68_70.py","p4")
p4.m.to_parquet(out/"joined.parquet",compression="zstd",index=False)
fig=run("code/figure.py","fig5")
for j,axis in enumerate(fig.ax):
    for i,bar in enumerate(axis.patches):
        arrays[f"panel{j}_bar{i}"]=bar.get_xy() if j<2 else np.array([bar.get_x(),bar.get_width(),bar.get_height()])
    for i,line in enumerate(axis.lines): arrays[f"panel{j}_line{i}"]=line.get_xydata()
np.savez_compressed(out/"panels.npz",**arrays)
arrays.clear()
v=run("verify/code/verify.py","v",[
    ('"/data2/codex/research/reviews/opus_audit/meth_result5/results/gst_peaks_states.tsv.gz"','inputs / "states/gst_peaks_states.tsv.gz"')],
    [inputs/"tss",ver])
record_fit("m0",v.m0)
record_fit("m1",v.m1)
for k in ("gdist","pdist","gst_dist","pc2"): arrays[k]=getattr(v,k)
for k in ("gov","pov","gst_ov","gov2"):
    for f,t in getattr(v,k).items(): arrays[k+"_"+f]=t
for k in ("rm","rh"):
    for field in ("q","diff","sig"): arrays[k+"_"+field]=getattr(v,k)[field].to_numpy()
extra=run("verify/code/verify_extra.py","extra",[
    ('    ci = np.exp(m.conf_int()', '    record_fit("peak"+str(sum(k.startswith("peak") and k.endswith("_iter") for k in arrays)),m)\n    ci = np.exp(m.conf_int()'),
    ('    print(f"   adjusted', '    record_fit("gene"+str(sum(k.startswith("gene") and k.endswith("_iter") for k in arrays)),m)\n    print(f"   adjusted'),
    ('ors = []','ors = []\nimport hashlib\nidx_hash=hashlib.sha256()'),
    ('    s = cells[rng.integers(0, len(cells), len(cells))].sum(0)',
     '    draw=rng.integers(0,len(cells),len(cells))\n    idx_hash.update(draw.astype("<i4").tobytes())\n    s = cells[draw].sum(0)')],
    [ver,inputs/"handoff/mecp2_gene_level_all_assigned.tsv.gz"])
arrays["cluster_digest"]=np.array([extra.idx_hash.hexdigest()])
arrays["clusters"]=extra.sub.clu.to_numpy()
arrays["domain_cells"]=extra.cells
arrays["domains"]=extra.clu
arrays["domain_or"]=np.asarray(extra.ors)
mh=run("verify/code/verify_mh_k27.py","mh",args=[ver])
arrays["v0"]=mh.v0
arrays["v2"]=mh.v2
for k in ("Conc","Conc_ctrl"):
    arrays[k+"_dec"]=mh.t[k+"_dec"].to_numpy()
    arrays[k+"_dec_all"]=mh.t[k+"_dec_all"].to_numpy()
vp=run("verify/code/verify_pairs.py","vp",args=[ver])
arrays["vp_gene"]=vp.j.source_idx.to_numpy()
arrays["vp_prom"]=vp.k.Start.to_numpy()
np.savez_compressed(out/"verification.npz",**arrays)
original_save(pd.DataFrame(wire,columns=["file","n","rerun","original"]),out/"wire.tsv",sep="\t",index=False)
assert all(x==y for k,n,x,y in wire)
print("All rerun printed tables agree with originals",len(wire))
