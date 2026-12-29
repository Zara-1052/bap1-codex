"""Historical me1 failures. Real retained inputs and private destinations.
Set BAP1_MD_HISTORY to a new private EC2 directory. Any provisional
output of a previously interrupted procedure stays here for comparison.
"""
from replay_29_panels import retained_panels,P,W
from pathlib import Path
import inspect,hashlib,os,types,traceback
folder = Path(os.environ["BAP1_MD_HISTORY"])
folder.mkdir(exist_ok=False)
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
       "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence side_inference side_counts "
       "coding_counts coding_contrasts gene_sets gene_sets_masks figure_shapes me1_pca me1_check")
path = scratch/"fragment_quant.py"
path.write_text(path.read_text().replace("DEST.mkdir(exist_ok=True)","assert DEST.is_dir()"))
import common
import pandas as pd

def write(table,path,**kwargs):
    name = folder/Path(path).name
    table.to_csv(name,sep="\t",index=False,na_rep="NA",**kwargs)
    print("isolated",name.name,table.shape,flush=True)

common.write=write
def load(name):
    source=P/"earlier"/(name+".py")
    print(source,hashlib.sha256(source.read_bytes()).hexdigest(),flush=True)
    copy=scratch/(name+".py")
    copy.write_bytes(source.read_bytes())
    module=types.ModuleType(name)
    exec(compile(copy.read_text(),str(copy),"exec"),module.__dict__)
    return module

for phase in ("me1_pca_first","me1_pca_offset","me1_check_exact","gene_sets_initial"):
    mod=load(phase)
    try:
        if phase=="me1_check_exact":
            mod.run("coding")
        elif phase=="gene_sets_initial":
            mod.compare()
        else:
            mod.main()
    except Exception as exc:
        traceback.print_exc()
        if phase=="me1_check_exact": assert isinstance(exc,AssertionError) and "Mismatched elements: 1 /" in str(exc)
        if phase=="gene_sets_initial": assert isinstance(exc,AssertionError)
        if phase=="me1_pca_first": assert "PosixPath" in str(exc)
        if phase=="me1_pca_offset": assert "method" in str(exc)
    else:
        raise ValueError("Missing historical exception: "+phase)

earlier=load("figure_match_initial")
# Direct execution of the earlier redundant sweep was interrupted
# after the same slowdown as the archived run. Preserve the first
# complete matching. A full matching is maximum at all larger
# tolerances. Check every edge of this explicit witness.
unmodified=earlier.maximum_bipartite_matching
known={}
def maximal(graph,perm_type):
    n=graph.shape[0]
    if n in known:
        ids=known[n]
        assert (graph[np.arange(n),ids].A1==1).all()
        print("reused complete solution",n,graph.nnz,flush=True)
        return ids
    ids=unmodified(graph,perm_type=perm_type)
    if np.all(ids>=0):
        known[n]=ids.copy()
    return ids
import numpy as np
earlier.maximum_bipartite_matching=maximal
v=earlier.read(earlier.TAB/"figure_s5_vectors.tsv.gz")
v["x"]=(v.x0+v.x1)/2
v["y"]=(v.y0+v.y1)/2
earlier.pca(v)
dots=v[v.fill.isin([earlier.MAGENTA,earlier.PURPLE])]
b=dots[dots.x0.gt(260)&dots.y0.lt(195)]
c=dots[dots.x0.lt(240)&dots.y0.gt(200)&dots.y0.lt(411)]
calls=earlier.read(earlier.PATH["v2"])
earlier.match(c[c.fill.eq(earlier.MAGENTA)],calls[calls.FDR.le(.05)],"C")
earlier.match(b,calls,"B")

