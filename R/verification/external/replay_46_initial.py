"""Isolated failure checks and an independent source selection replay.

Run with the astra Python from research/R. Reconstruct the two earlier
source versions and require the exact hashes in their command logs. Only
pure membership and model definitions are loaded. No driver can write
to an original destination.
"""
from pathlib import Path
import ast, hashlib, os
import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge

R = Path.cwd().parent
W = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
here = R/"investigations/ring_dna"
TAB = here/"results"
out = Path("verification/external/iterations/ring_source")
out.mkdir(parents=True,exist_ok=True)
def read(f,**opts):
    return pd.read_csv(f,sep="\t",**opts)
def properties():
    return pd.read_parquet(W/"retained/ring_dna/properties.parquet",use_threads=False)
def version(file,now,then,log):
    text = (here/file).read_text()
    assert text.count(now)==1
    early = text.replace(now,then)
    version = hashlib.sha256(early.encode()).hexdigest()
    assert version in (R/"logs"/log).read_text()
    print(file,version,flush=True)
    (out/Path(file).name).write_text(early)
    return early

earlier = version("earlier/balance_iteration_limit.py","from itertools import product\n","","ring_balance_main.log")
tree = ast.parse(earlier)
execute_node = next(f for f in tree.body if isinstance(f,ast.FunctionDef) and f.name=="execute")
# Truncate the loop body at its first attempted access. The loop header
# is the original operation that fails, before any analysis or file write.
loop = next(i for i,s in enumerate(execute_node.body) if isinstance(s,ast.For))
execute_node.body = execute_node.body[:loop+1]
execute_node.body[loop].body = [ast.copy_location(ast.Pass(),execute_node)]
exec(compile(ast.Module(body=[execute_node],type_ignores=[]),str(out/"balance_iteration_limit.py"),"exec"))
try:
    execute("main")
    raise AssertionError("missing initial error")
except NameError as exc:
    assert "name 'product' is not defined" in str(exc)
    print(type(exc).__name__,exc,flush=True)

earlier = version("continuous.py",".reshape(test.sum(),y.shape[1])","","ring_continuous_linear.log")
def definitions(text):
    tree = ast.parse(text)
    tree.body = [node for node in tree.body if isinstance(node,ast.Assign) or
        (isinstance(node,ast.FunctionDef) and node.name in ("neighbors","sets","variables","ridge","predict","specs"))]
    exec(compile(tree,str(out/"continuous.py"),"exec"),globals())

definitions(earlier)
frame = neighbors(properties())
cohorts = sets(frame)
x = frame[cohorts["RING"]]
controls,proteins,targets = variables("early","all",0,False)
a = x[controls+[proteins[0]]].to_numpy(float)
y = x[[targets[0]]].to_numpy(float)
fold = x.chrom.str.slice(3).astype(int).mod(5).values
try:
    predict(a,y,fold,"linear")
    raise AssertionError("missing initial error")
except ValueError as exc:
    assert "shape mismatch" in str(exc) and "2509" in str(exc)
    print(type(exc).__name__,exc,flush=True)
definitions((here/"continuous.py").read_text())
new = predict(a,y,fold,"linear")
assert new.shape==y.shape and np.isfinite(new).all()
print("Restored shape",new.shape,flush=True)

# Fingerprint every ordered vector of population indices and fold
# assignments. The reference did not retain the linear fit membership.
rows=[]
for method in ("linear","tree"):
    for label,stage,source in specs(cohorts,method):
        for half in [0,1]:
            cov,protein,target = variables(stage,source,half,label.endswith("_gene"))
            ok = cohorts[label] & frame[cov+protein+target].notna().all(axis=1)
            idx = np.flatnonzero(ok)
            folds = frame.loc[ok,"chrom"].str.slice(3).astype(int).mod(5)
            content = np.column_stack([idx,folds]).astype("<i4").tobytes()
            rows.append(dict(method=method,panel=label,stage=stage,source=source,select=half+1,
                n=len(idx),mask=hashlib.sha256(content).hexdigest(),
                variables=",".join(cov+protein+target)))
pd.DataFrame(rows).to_csv(out/"source_sets.tsv",sep="\t",index=False)
print("Independent masks",len(rows))
