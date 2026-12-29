"""Recapture the review's fragment totals and bootstrap outcomes before percentiles.
Run from research/R using the astra environment. Load only inspected definitions.
The three source modules are copied to a unique temporary directory. No original
entry point or write helper is invoked. The small evidence tables live here.
"""
import ast, hashlib, os, sys, tempfile, shutil
from pathlib import Path
import numpy as np
import pandas as pd

source = Path("../reviews/gu_critique")
dest = Path("verification/external/54r_replay")
dest.mkdir(exist_ok=True)
work = Path(os.environ.get("BAP1_WORK", "/data2/codex/work"))
repos = Path(os.environ.get("BAP1_REPOS", "/data2/codex/repos"))
os.environ.update(WORK=str(work), REPOS=str(repos), RESEARCH=str(Path("..").resolve()))
tmp = Path(tempfile.mkdtemp(prefix="gu_review_", dir=os.environ["TMPDIR"]))
for file in ("collect.py","transfer.py","heldout.py"):
    content = (source/file).read_text()
    print(file, hashlib.sha256(content.encode()).hexdigest())
    tree = ast.parse(content)
    tree.body = [n for n in tree.body if not isinstance(n, ast.If) or "__name__" not in ast.unparse(n.test)]
    if file == "heldout.py":
        for f in tree.body:
            if isinstance(f, ast.FunctionDef) and f.name == "control_report":
                for item in f.body:
                    if isinstance(item, ast.For):
                        frag = item
                        frag.body.insert(1,ast.parse("fragment_log.append(z.reset_index().assign(run=row.run,subset=which,name=name))").body[0])
                        loop = next(x for x in frag.body if isinstance(x,ast.For))
                        loop.body.append(ast.parse("draw_log.append(pd.DataFrame(dict(run=row.run,subset=which,name=name,batch=_+1,draw=np.arange(1,101),calls=y[:,1],kept=y[:,0],pct=y[:,0]/y[:,1]*100)))").body[0])
    (tmp/file).write_text(ast.unparse(tree))
sys.path[:0] = [str(tmp),str(Path("../code/core").resolve())]
import heldout as h
import transfer as t
assert h.HERE == tmp
h.fragment_log, h.draw_log = [], []
rng = np.random.default_rng(7630)
for row in h.META.query('material=="neurons"').itertuples():
    data = h.calls(row)
    for subset, slots, q, edge in [("quarter",h.SLOTS[:2],20,10),("heldout",h.SLOTS[2:],30,15)]:
        calls = h.filter_calls(data[data.slot.isin(slots)], q, edge)
        h.control_report(calls,row,subset,rng)
for label, tables in [("fragments",h.fragment_log),("draws",h.draw_log)]:
    values = pd.concat(tables,ignore_index=True).rename(columns={"size":"calls","sum":"kept"})
    print(label,len(values))
    values.to_csv(dest/(label+".tsv.gz"),sep="\t",index=False)
# Recover the original qcut decisions, including ties and excluded words.
t.HERE=source.resolve()
fam=np.minimum(t.RC,np.arange(len(t.WORD)))
words=t.KEY[6]
family=np.where(words<=words[t.RC],words,words[t.RC])
records=[]
for tag in ("quarter","heldout"):
    control=t.controls(tag)
    for g in t.GENOS[1:]:
        recovery=t.recovery(control,6,["WT",g],False)
        context=pd.Series((recovery+recovery[t.RC])/2,index=family).dropna().groupby(level=0).first()
        group=pd.qcut(context,4,labels=False)
        records.append(pd.DataFrame(dict(tag=tag,geno=g,six=context.index,recovery=context.values,quartile=group.values+1)))
pd.concat(records).to_csv(dest/"quartiles.tsv",sep="\t",index=False)
