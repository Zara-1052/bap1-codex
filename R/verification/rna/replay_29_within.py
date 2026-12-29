"""Isolated historical verification for 29_within_rna.
Run Astra Python -B with count_history, sensitivity_history, models or
sensitivity. Only the first consumes archived completion records, to
replay a collection error after the independent 29r02 BAM recount.
"""
from pathlib import Path
import os, sys, traceback, hashlib, inspect, shutil, importlib.util
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path("verification/chromatin").resolve()))
from replay_29_panels import retained_panels, W, P
step=sys.argv[1]
assert step in ("count_history","sensitivity_history","models","sensitivity")
base=Path(os.environ.get("WITHIN_REPLAY","verification/rna/iterations/29_within")).resolve()
out=base/step
out.mkdir(exist_ok=False,parents=True)
os.environ["MARINER"]=str(W/"environments/mariner_env")
tmp=retained_panels("genes_link external_response joint regional_grid regional_measures "
 "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
 "side_inference side_counts coding_counts coding_contrasts me1_sides gene_fragments me1_blocks "
 "gene_sets gene_sets_masks peak_support mask_intervals marker_regions marker_parts me1_within "
 "coding_joint within_influence within_contribution window_rna within_rna_counts within_rna_test "
 "within_rna_sensitivity")
mask=tmp/"mask_intervals.py"
old="from mask_compare import STORE, verify_indices"
assert mask.read_text().count(old)==1
mask.write_text(mask.read_text().replace(old,"from helpers import RET\nSTORE=RET/'mask_pairs'"))
# The module creates its output directory on import. Redirect this and
# the build proof before loading even when only constants are needed.
def redirect(file):
    src=file.read_text()
    old_folder="STORE=RET/'within_rna'"
    old_proof="PROOF=TAB/'within_rna_source.json'"
    assert src.count(old_folder)==src.count(old_proof)==1
    file.write_text(src.replace(old_folder,"STORE=Path(__file__).parent/'counts'")
                    .replace(old_proof,"PROOF=STORE/'within_rna_source.json'"))
redirect(tmp/"within_rna_counts.py")
import common
def output(table,path,**kwargs):
    file=out/Path(path).name
    assert file.name.startswith("within_rna_") and not file.exists()
    table.to_csv(file,sep="\t",index=False,na_rep="NA",**kwargs)
    print("saved",file.name,table.shape,flush=True)
common.write=output

def previous(name,script,log):
    path=P/"earlier"/"within_rna"/(name+".py")
    sha=hashlib.sha256(path.read_bytes()).hexdigest()
    assert f"{sha}  {P}/code/{script}.py" in (P/"logs"/(log+".log")).read_text()
    print("prior source",name,sha,flush=True)
    file=tmp/("prior_"+name+".py")
    shutil.copyfile(path,file)
    if script=="within_rna_counts":
        redirect(file)
    spec=importlib.util.spec_from_file_location("prior_"+name,file)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

if step=="count_history":
    import within_rna_counts as now
    source=W/"retained/polycomb/within_rna"
    proof="within_rna_source.json"
    shutil.copyfile(P/"results"/proof,now.STORE/proof)
    shutil.copyfile("29_within_rna/tables/within.saf",now.STORE/"within.saf")
    for label in now.LIBS:
        # The R recount must match before testing the old collector.
        file=Path("29_within_rna/pairs")/(label+".tsv")
        assert common.hash_file(file)==common.hash_file(source/file.name)
        shutil.copyfile(file,now.STORE/file.name)
        shutil.copyfile(source/(label+".json"),now.STORE/(label+".json"))
    old=previous("within_rna_initial","within_rna_counts","within_rna_step_15")
    try:
        old.run("step")
    except TypeError as exc:
        assert "measurements" in str(exc) and "multiple values" in str(exc)
        (out/"first_collection.txt").write_text(traceback.format_exc())
        print("Verified duplicate measurements keyword")
    else:
        raise AssertionError("first collection did not stop")
    now.run("step")
elif step=="sensitivity_history":
    old=previous("within_rna_sensitivity","within_rna_sensitivity","within_rna_sensitivity")
    try:
        old.run()
    except NameError as exc:
        assert exc.name=="delta"
        (out/"first_sensitivity.txt").write_text(traceback.format_exc())
        print("Verified missing delta import")
    else:
        raise AssertionError("first sensitivity did not stop")
else:
    import within_rna_test as main
    infer0=main.infer
    chromosomes0=main.chromosome_draws
    design0=main.design
    eligible0=main.eligible
    keys=[]
    calls=[]
    weight_rows=[]
    genes=[]
    hash_int=lambda z:hashlib.sha256(np.asarray(z,dtype="<i4").tobytes()).hexdigest()

    def chromosomes(chrom):
        fn=chromosomes0(chrom)
        state=inspect.getclosurevars(fn).nonlocals
        calls.append(dict(n=len(chrom),codes=hash_int(state["codes"]),sample=hash_int(state["w"])))
        if len(calls)==1:
            pd.DataFrame(state["w"],columns=np.unique(chrom)).to_csv(out/"chromosomes.tsv",sep="\t",index=False)
        return fn

    def design(meta):
        fn=design0(meta)
        x=inspect.getclosurevars(fn).nonlocals["x"]
        file=out/("design_"+meta.key.iloc[0]+".tsv")
        if not file.exists():
            pd.DataFrame(x,index=meta.key).to_csv(file,sep="\t")
        return fn

    def weights(d,q,p,threshold,key):
        value,result=eligible0(d,q,p,threshold,key)
        used=value.sum(axis=1)>0
        frame=d.loc[used,["id","block","chrom"]].assign(high=value[used,0],low=value[used,1],**key)
        weight_rows.append(frame)
        return value,result

    def infer(matrix,method,d,w,g,fn,s,key):
        result,samples,gene=infer0(matrix,method,d,w,g,fn,s,key)
        keys.append(key)
        genes.append(gene.assign(index=len(keys))[["index","id","local_difference","mass"]])
        return result,samples,gene

    main.chromosome_draws=chromosomes
    main.eligible=weights
    main.design=design
    main.infer=infer
    if step=="models":
        main.run()
    else:
        import within_rna_sensitivity as sensitivity
        original=sensitivity.diagnostics
        def diagnostics(q,y,s):
            for source,name,method,matrix in original(q,y,s):
                np.savez_compressed(out/f"{source}_{name}.npz",values=matrix)
                yield source,name,method,matrix
        sensitivity.diagnostics=diagnostics
        sensitivity.run()
    pd.DataFrame(calls).to_csv(out/"draws.tsv",sep="\t",index=False)
    pd.DataFrame(keys).to_csv(out/"keys.tsv",sep="\t",index=False)
    pd.concat(genes,ignore_index=True).to_csv(out/"contributions.tsv.gz",sep="\t",index=False)
    pd.concat(weight_rows,ignore_index=True).to_csv(out/"input_weights.tsv.gz",sep="\t",index=False)
    print(len(calls),"draw requests",len(keys),"models",len(weight_rows),"selections")
print(step,"complete")
