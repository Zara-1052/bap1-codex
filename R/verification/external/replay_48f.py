"""Independent verification only. Capture the exact selection and weight arrays
from the initial, frozen 25 kb nomination code without running the command entry.
"""
from pathlib import Path
import numpy as np, pandas as pd, ast, hashlib

directory=Path("../investigations/inside_genes")
POLY=Path("../investigations/polycomb/results")
TAB=directory/"results"
dest=Path("verification/external/48f_replay")
dest.mkdir(exist_ok=True)
def read(path):
    return pd.read_csv(path,sep="\t")

code=directory/"effects.py"
tree=ast.parse(code.read_text())
func=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ("assign","permitted","normalize")]
assert len(func)==3
print(code,hashlib.sha256(code.read_bytes()).hexdigest())
exec(compile(ast.Module(func,type_ignores=[]),str(code),"exec"))
p=read(POLY/"me1_blocks_positions.tsv.gz")
x=pd.read_parquet(TAB/"dna.parquet",use_threads=False)
assert np.array_equal(p.block,x.block)
for f in ("cre","artifact","gap"):
    p[f]=x[f]
w,splits,roles=assign(p)
roles.to_csv(dest/"roles.tsv",sep="\t",index=False)
wkeys=[" ".join(key) for key in w]
np.savez_compressed(dest/"weights.npz",split=splits,models=np.stack(list(w.values())),names=wkeys,blocks=p.block.values)
work=Path("/data2/codex/work/retained/inside_genes")
input_files=read(TAB/"coverage_files.tsv")
parts=[]
for row in input_files.itertuples():
    path=work/(row.chrom+".parquet")
    assert hashlib.sha256(path.read_bytes()).hexdigest()==row.sha256
    parts.append(pd.read_parquet(path,columns=["block","mode","n"],use_threads=False))
blocks=pd.concat(parts,ignore_index=True)
main=("k36","sequence")
records=[]
for key,weight in w.items():
    for unit,frame in blocks.groupby("mode"):
        if key!=main and unit!="all": continue
        frame=frame.set_index("block").loc[p.block].reset_index()
        for rule in (["clean","covered","nonempty","ample"] if unit=="all" and key==main else ["clean"]):
            valid=permitted(p,frame,weight,rule)
            z=pd.DataFrame(dict(block=p.block,id=p.id,keep=valid,driver=key[0],model=key[1],
                                 unit=unit,rule=rule,n=frame.n))
            z.loc[valid,["high","low"]]=normalize(weight,valid)
            records.append(z)
selections=pd.concat(records,ignore_index=True)
selections.to_parquet(dest/"membership.parquet",index=False,compression="zstd")
print(wkeys,splits.shape,len(selections),int(selections.keep.sum()))
