"""Recreate original site selections for the 25 kb blocks, separately from the R run.
Use only the archived membership function. Read retained DNA and public counts in
their native orientation, with integer masks and no re-export of external material.
"""
import ast, os
from pathlib import Path
import numpy as np
import pandas as pd

src = Path("../investigations/inside_genes/blocks.py")
tree = ast.parse(src.read_text())
only = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name=="membership"]
assert len(only)==1
exec(compile(ast.Module(only,type_ignores=[]),str(src),"exec"))
base = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))/"retained"
poly = Path("../investigations/polycomb/results")
out = Path("verification/external/48e_replay")
out.mkdir(exist_ok=True)
cases = pd.read_csv(poly/"me1_blocks_positions.tsv.gz",sep="\t")
pieces = pd.read_csv(poly/"me1_blocks_parts.tsv.gz",sep="\t").sort_values(["chrom","start"])
for number in range(1,20):
    c="chr"+str(number)
    x=cases[cases.chrom==c].reset_index(drop=True)
    p=pieces[pieces.chrom==c]
    with np.load(base/"sequence"/(c+".npz")) as saved: pos=saved["pos"]
    with np.load(base/"cg"/(c+".npz")) as lab: ref=lab["pos"]
    sub,g=membership(p,x,pos)
    locus=pos[sub]
    ix=ref.searchsorted(locus)
    assert np.array_equal(locus,ref[ix])
    visible=np.unpackbits(np.load(base/"masking"/(c+".npy")))
    same=np.unpackbits(np.load(base/"sequence"/(c+"_good9.npy")),count=len(pos))[sub]>0
    depth5=np.ones(len(sub),bool)
    for stage in ["P12","adult"]:
        lab=np.load(base/"quant"/stage/(c+".npz"))["raw"][ix].astype("i4")
        depth5&=(lab[:,:,2]+lab[:,:,3]).min(1)>=5
    p39=np.ones(len(sub),bool)
    for s in range(6346236,6346240):
        with np.load(base/"ring_dna/li"/f"GSM{s}.npz") as inp: p39&=inp[c][ix,1]>=5
    with np.load(base/"ring_dna/gu"/(c+".npz")) as neurons:
        j=neurons["pos"].searchsorted(locus)
        assert np.array_equal(neurons["pos"][j],locus)
        common=(neurons["values"][j]>=0).all(1)&same&p39
    for s in range(5005415,5005423):
        with np.load(base/"sequence/gu_cortex"/f"GSM{s}.npz") as cortex: common&=cortex[c][j]>=0
    view=pd.DataFrame(dict(index=sub+1,position=locus,block=x.block.to_numpy()[g],depth5=depth5,
                 visible=(visible[locus]&visible[locus+1])>0,P39=p39,tissues=common))
    print(c,len(view),common.sum(),flush=True)
    view.to_parquet(out/(c+".parquet"),index=False,compression="zstd")
