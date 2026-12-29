"""Audit the initial missing json import and per-pair assignment.
Run with astra Python -B from research/R. New intermediates are
only for verification of the R outputs, never used as inputs there.
"""
import os,sys,hashlib,tempfile,inspect
from pathlib import Path
import numpy as np
import pandas as pd
base=Path.cwd().parent
src=base/"investigations/dyads"
destination=Path("verification/external/iterations/52_pairs").absolute()
destination.mkdir(parents=True,exist_ok=True)
private=Path(tempfile.mkdtemp(dir=destination,prefix="first_"))
os.environ.update(RESEARCH=str(base),WORK="/data2/codex/work",REPOS="/data2/codex/repos")
sys.path[:0]=[str(src),str(base/"code/core")]
import conditional as c
original=c.TMP
# Preserve references in read-only FOLDER and TAB. Redirect both
# DATA and DEST before the two producer modules execute top-level code.
c.TMP=private
text=(src/"site_counts.py").read_text()
assert hashlib.sha256(text.encode()).hexdigest() in (base/"logs/dyad_counts_part1.log").read_text()
log=(base/"logs/dyad_sites_exact.log").read_text()
assert "NameError: name 'json' is not defined" in log and "line 92" in log
early=text.replace("import pysam,json","import pysam")
path=private/"site_counts.py"
path.write_text(early)
print("Missing-import reconstruction has original byte digest",hashlib.sha256(early.encode()).hexdigest() in log)
ns={"__name__":"site_counts_first","__file__":str(path)}
exec(compile(early,str(path),"exec"),ns)
assert ns["DATA"].is_relative_to(private)
ns["AUTO"]=["chr1"]
ns["write"]=lambda *a,**k:None
try:
    ns["main"]()
except NameError as ex:
    t=ex.__traceback__
    while t.tb_next:
        t=t.tb_next
    assert ex.name=="json" and t.tb_lineno==92
    print("Original stopping operation",t.tb_lineno,ex)
else:
    raise AssertionError("missing import did not stop")
with np.load(ns["DATA"]/"chr1.npz") as first, np.load(original/"site_counts/chr1.npz") as after:
    assert set(first)==set(after)
    for name in first:
        np.testing.assert_array_equal(first[name],after[name])
print("All first-chromosome arrays identical before the historical metadata failure")
import neighbors as ref
assert ref.DEST.is_relative_to(private)
# Use the unchanged selector up through definitions(), before any
# weighted reductions. One binary column records each of the 15 rules.
body=inspect.getsource(ref.totals).split("    # One vote per eligible element")[0]
body=body.replace("if not len(r):return [],[]","if not len(r):return None")
exec(body+"    return center,dist[a],dist[b],cases\n",ref.__dict__)
regions=c.read(c.TAB/"conditional_inputs.tsv")
manifest=c.read(c.TAB/"sites_with_counts.tsv").set_index("chrom")
rows=[]
for chrom in c.AUTO:
    source=original/f"site_counts/{chrom}.npz"
    assert c.hash_file(source)==manifest.loc[chrom,"sha256"]
    with np.load(source) as archive:
        d=dict(archive)
    observations=ref.raw_counts(d)
    minimum=observations[1][:,8:].min(axis=1)
    sections={}
    for item in regions[regions.chrom.eq(chrom)].itertuples():
        path=c.FOLDER/f"{item.panel}_{chrom}_{item.window}.npz"
        assert c.hash_file(path)==item.sha256
        with np.load(path) as archive:
            index=np.searchsorted(d["pos"],archive["dyad"])
            sections[item.panel,item.window]=(archive["region"],index)
    blocks={}
    for pair,i,j in ref.PAIRS:
        x,valid=ref.values(d,observations,i,j)
        for (panel,window),region in sections.items():
            tag=" ".join([panel,window,pair])
            q=ref.totals(d,x,valid,region,minimum,pair,panel,window,chrom,True)
            if q is None:
                continue
            centers,high,low,labels=q
            codes=sum(value.astype("int32")*(1<<k) for k,value in enumerate(labels.values()))
            blocks[tag]=np.column_stack([centers,high,low,codes]).astype("int32")
            rows.append(dict(chrom=chrom,tag=tag,eligible=len(codes),rules=",".join(labels)))
    np.savez_compressed(destination/(chrom+".npz"),**blocks)
    print(chrom,len(blocks),sum(map(len,blocks.values())),flush=True)
pd.DataFrame(rows).to_csv(destination/"inputs.tsv",sep="\t",index=False)
