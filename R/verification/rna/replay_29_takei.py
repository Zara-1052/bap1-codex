"""Private verification. Instrument original Takei scripts in isolated copies.
Read the retained inputs only. No retrieval code or source-side output directory
creation is invoked. Use Astra Python -B from research/R. One argument selects
a new destination under TAKEI_REPLAY (default iterations/29_takei).
"""
import os,sys,json,hashlib,gzip,traceback,inspect,importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path("verification/chromatin").resolve()))
from replay_29_panels import retained_panels,W,P
step=sys.argv[1]
root=Path(os.environ.get("TAKEI_REPLAY","verification/rna/iterations/29_takei")).resolve()
out=root/(step+os.environ.get("TAKEI_REPLAY_SUFFIX",""))
out.mkdir(parents=True,exist_ok=False)
os.environ["MARINER"]=str(W/"environments/mariner_env")
work=retained_panels("genes_link external_response joint regional_grid regional_measures "
 "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
 "side_inference side_counts coding_counts coding_contrasts me1_sides gene_fragments me1_blocks "
 "gene_sets gene_sets_masks mask_intervals takei_reference takei_tiles takei_association takei_references "
 "takei_predict takei_sites takei_spots takei_rebuild takei_selected_spots takei_conditional takei_paircheck "
 "takei_genes takei_granule_profiles takei_granule_tests takei_equal_depth")
def replace(name,old,new):
    file=work/(name+".py")
    assert file.read_text().count(old)==1
    file.write_text(file.read_text().replace(old,new))

replace("mask_intervals","from mask_compare import STORE, verify_indices",
        "from helpers import RET\nSTORE=RET/'mask_pairs'")
replace("takei_reference","from takei_sources import STUDY","from helpers import RET\nSTUDY=RET/'takei'")
replace("takei_spots","from takei_archive import verified, note","")
replace("takei_spots","SPOTS.mkdir(exist_ok=True)","assert SPOTS.is_dir()")
replace("takei_genes","frame.to_parquet(STUDY/", "frame.to_parquet(Path(__file__).parent/")
replace("takei_tiles","d.to_parquet(COVERAGE","d.to_parquet(Path(__file__).parent/COVERAGE.name")
replace("takei_tiles","panel.to_parquet(SAMPLE","panel.to_parquet(Path(__file__).parent/SAMPLE.name")
replace("takei_tiles","full.to_parquet(LAB","full.to_parquet(Path(__file__).parent/LAB.name")
import common
hash_bytes=lambda data: hashlib.sha256(data).hexdigest()
int_digest=lambda x:hash_bytes(np.asarray(x,dtype="<i4").tobytes())
receipts=[]
def receipt(table,path,**kwargs):
    name=Path(path).name
    assert name.startswith("takei_")
    prior=P/"results"/name
    if step=="conditional_old":
        prior=P/"results"/name.replace("stratified","allspots")
    current=table.to_csv(None,sep="\t",index=False,na_rep="NA",**kwargs).encode()
    if name=="takei_depth_inputs.tsv":
        (out/name).write_bytes(current)
        return
    old=(gzip.open(prior,"rb").read() if prior.name.endswith(".gz") else prior.read_bytes())
    receipts.append(dict(name=name,rows=len(table),columns=len(table.columns),
       current=hash_bytes(current),expected=hash_bytes(old),identical=current==old))
    print(name,table.shape,"byte identity",current==old,flush=True)
common.write=receipt

def previous(name,subdir="",log=None,target=None):
    file=P/"earlier"/subdir/(name+".py")
    digest=hash_bytes(file.read_bytes())
    if log:
        assert f"{digest}  {P}/code/{target}.py" in (P/"logs"/(log+".log")).read_text()
    print("earlier",file,digest)
    text=file.read_text()
    # Restrict generated Parquets and compressed count arrays to this
    # replay directory before executing the file as an imported module.
    text=text.replace("frame.to_parquet(STUDY/", "frame.to_parquet(Path(__file__).parent/")
    text=text.replace("OUTPUT=STUDY/'equal_depth.npz'","OUTPUT=Path(__file__).parent/'equal_depth.npz'")
    copy=work/("prior_"+name+".py")
    copy.write_text(text)
    spec=importlib.util.spec_from_file_location("prior_"+name,copy)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

# Save all original multinomial draws once for each distinct seed.
# In particular 3,000 chromosome totals use byte order, whereas
# 4,000 prediction draws use chromosome number order.
rng_original=np.random.default_rng
draws=[]
class Trace:
    def __init__(self,seed):
        self.seed=seed
        self.rng=rng_original(seed)
    def __getattr__(self,name):
        return getattr(self.rng,name)
    def multinomial(self,*args,**kwargs):
        w=self.rng.multinomial(*args,**kwargs)
        digest=int_digest(w)
        file=out/f"draws_{self.seed}_{w.shape[1]}_{w.shape[0]}.npz"
        if not file.exists():np.savez_compressed(file,w=w.astype("i4"))
        draws.append(dict(seed=self.seed,rows=w.shape[0],columns=w.shape[1],sha=digest))
        return w

if step=="history":
    first=previous("takei_association_first",log="takei_association",target="takei_association")
    try:first.main()
    except NameError as e:
        assert e.name=="hash_file"
        (out/"missing_import.txt").write_text(traceback.format_exc())
    else:raise RuntimeError("Early association did not stop")
    first=previous("takei_genes_first",log="takei_genes_median",target="takei_genes")
    try:first.candidates()
    except AssertionError as e:
        panel,missing=e.args[0]
        assert panel=="lab25_primary" and len(missing)==9
        missing.to_frame().to_csv(out/"missing_gene_ids.tsv",sep="\t",index=False)
        (out/"missing_long.txt").write_text(traceback.format_exc())
    else:raise RuntimeError("Early gene population did not stop")
    initial=previous("takei_equal_depth","takei_threshold")
    try:initial.check_rule()
    except ValueError as e:
        assert "threshold rule" in str(e)
        (out/"first_spot_definition.txt").write_text(traceback.format_exc())
    else:raise RuntimeError("All-spot definition unexpectedly passed")
elif step=="tiles":
    # Capture the vertices and mask classifications on the actual
    # input objects. Leave every original calculation intact.
    old="    accepted=blocks[keep];index=bins[keep]"
    new=old+"\n    np.savez_compressed(Path(__file__).parent/(chrom+'.npz'),blocks=blocks.astype('i4'),bins=bins.astype('i4'),keep=keep)"
    replace("takei_tiles",old,new)
    import takei_tiles as module
    import pysam
    bins=pd.read_parquet(module.CROSSWALK,use_threads=False)
    loci=pd.read_parquet(module.LOCI,use_threads=False)
    mask=module.get_mask()
    files=module.public_tracks()
    lab=sum(module.lab_tracks().values(),[])
    checks=[]
    with pysam.FastaFile(str(module.FA)) as genome:
        for chr0 in module.AUTO:
            d,y,trace=module.by_chrom(chr0,bins[bins.chrom==chr0],loci,files,lab,genome,mask[chr0])
            with np.load(work/(chr0+".npz")) as z:
                checks.append(dict(chrom=chr0,tiles=len(z["blocks"]),retained=int(z["keep"].sum()),
                   tile_sha=int_digest(z["blocks"]),bin_sha=int_digest(z["bins"]),keep_sha=int_digest(z["keep"])))
    pd.DataFrame(checks).to_csv(out/"membership.tsv",sep="\t",index=False)
elif step in ("depth","earlier_depth"):
    if step=="depth":
        import takei_equal_depth as module
    else:module=previous("takei_equal_depth_assigned","takei_threshold")
    module.OUTPUT=out/"equal_depth.npz"
    sampled=[]
    original=module.select_cells
    def selection(*args):
        result=original(*args)
        if step=="depth":
            prepared,cell,draw,rep,fov=args
            frame=prepared[0]
            obs,info=result
        else:
            frame,obs,info=result
            _,cell,draw,rep,fov=args
        for i,rows in enumerate(obs):
            sampled.append(dict(rep=rep,fov=fov,contrast=cell,draw=draw,arm=i,n=len(rows),
                        row_sha=int_digest(rows),bin_sha=int_digest(frame.bin_number.to_numpy()[rows])))
        return result
    module.select_cells=selection
    module.samples()
    pd.DataFrame(sampled).to_csv(out/"spot_ids.tsv",sep="\t",index=False)
    archive=module.STUDY/"equal_depth.npz"
    with np.load(archive) as a,np.load(module.OUTPUT) as b:
        np.testing.assert_array_equal(a["sums"],b["sums"])
        print("all sampled counts",a["sums"].size,"exact")
else:
    import takei_association as assoc
    import takei_predict as models
    import takei_sites as sites
    import takei_conditional as conditional
    import takei_paircheck as paircheck
    import takei_granule_tests as granule
    import takei_genes as genes
    import takei_equal_depth as depth
    np.random.default_rng=lambda seed:Trace(seed)
    original=sites.weigh
    fits=[]
    def weigh(y,design):
        i=len(fits)+1
        np.savez_compressed(out/f"design_{i:03d}.npz",x=design.to_numpy(dtype=float),
            y=np.asarray(y,dtype="i4"),fields=np.asarray(design.columns.tolist(),dtype="U"))
        line=dict(index=i,n=len(y),high=sum(y),features=len(design.columns))
        fits.append(line)
        try:return original(y,design)
        except (sites.BalanceFailure,sites.PerfectSeparationWarning) as e:
            line["error"]=str(e)
            raise
    sites.weigh=weigh
    conditional.weigh=weigh
    if step in ("sites_median","sites_fraction"):
        profile=step.split("_")[1]
        all_sites,chosen,sets=models.sites(profile)
        rows=list(dict.fromkeys(["landmark","bin_id","chrom","center","held","relative_new","cross","GT1",
                  "me3_a_c","me3_b_c",*sets["joint"],*models.TARGETS_COMMON,"focal_d",
                  *[cell+"_"+k for cell in assoc.CELLS for k in assoc.MAIN]]))
        all_sites[rows].to_parquet(out/"all_sites.parquet",index=False,compression="zstd")
        chosen[["landmark","bin_id"]].to_csv(out/"selected.tsv",sep="\t",index=False)
        for method in ("map30","unique"):
            measured,labels=sites.observed(all_sites,method)
            np.savez_compressed(out/f"counts_{method}.npz",values=measured,labels=np.array(labels))
        sites.run(profile)
    elif step in ("conditional_assigned","conditional_all"):
        conditional.main(step.split("_")[1])
    elif step=="conditional_old":
        old=previous("takei_conditional","takei_threshold")
        old.main()
    elif step=="paircheck":
        paircheck.main()
    elif step=="granule":
        granule.main()
    elif step=="depth_fit":
        depth.model()
    elif step in ("genes_median","genes_fraction"):
        # Leave the historical gene Parquet in the archive. The analysis
        # table is identical to its text counterpart and checked in R.
        mode=step.split("_")[1]
        gene,weights=genes.candidates()
        atlas,data=genes.atlas(mode)
        mapped,matrix=genes.blocks(gene,atlas)
        effect,support,mass=genes.estimate(mapped,matrix,data,weights)
        coo=matrix.tocoo()
        np.savez_compressed(out/"probe_weights.npz",i=coo.row,j=coo.col,x=coo.data)
        for label,table in (("effects.tsv.gz",effect),("support.tsv",support),("weights.tsv.gz",mass)):
            receipt(table,Path(f"takei_gene_{mode}_{label}"))
    elif step in ("ridge_median","ridge_fraction"):
        profile=step.split("_")[1]
        definitions=[]
        run=models.scores
        def score(d,variants,targets,settings):
            for label,columns in variants.items():
                definitions.append(dict(**settings,model=label,features="|".join(columns),targets="|".join(targets)))
            return run(d,variants,targets,settings)
        models.scores=score
        models.main(profile)
        pd.DataFrame(definitions).to_csv(out/"specifications.tsv",index=False,sep="\t")
    else:raise ValueError(step)
    if fits:pd.DataFrame(fits).to_csv(out/"fits.tsv",index=False,sep="\t")
if receipts:pd.DataFrame(receipts).to_csv(out/"receipts.tsv",index=False,sep="\t")
if draws:pd.DataFrame(draws).to_csv(out/"draws.tsv",index=False,sep="\t")
print(step,"complete",flush=True)
