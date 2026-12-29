"""Independent measurements at 13 retained paired mappings and validation
on the separate 12-sample roster from mask_subset.py. Never construct the
missing 16-library inputs or label this as the full historical comparison.
Run under astra from research/R, BAP1_POSITION_MASK a fresh private path.
"""
import ast
from pathlib import Path
import os,hashlib
from itertools import product
import numpy as np
import pandas as pd
from scipy.stats import hypergeom,t
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

P=Path("../investigations/polycomb")
TAB=P/"results"
PANEL=TAB/"mask_h3k27_libraries.tsv"
STORE=Path(os.environ.get("BAP1_WORK","/data2/codex/work"))/"retained/polycomb/mask_pairs"
OUT=Path(os.environ["BAP1_POSITION_MASK"])
OUT.mkdir(exist_ok=False)
MODES=["hard","full"]
AUTO=[f"chr{i}" for i in range(1,20)]
def read(path):
    return pd.read_csv(path,sep="\t",low_memory=False)
def write(table,path):
    destination=OUT/Path(path).name
    assert not destination.exists()
    table.to_csv(destination,sep="\t",index=False,na_rep="NA")

def load(module,names,changes=()):
    path=P/"code"/(module+".py")
    print(module,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    script=path.read_text()
    for a,b in changes:
        assert script.count(a)==1,a
        script=script.replace(a,b)
    selected=[f for f in ast.parse(script).body if isinstance(f,ast.FunctionDef) and f.name in names]
    assert len(selected)==len(names)
    exec(compile(ast.Module(body=selected,type_ignores=[]),str(path),"exec"),globals())

load("mask_quantify",["position"])
load("me1_within",["delta","design","uncertainty","interaction"])
load("side_evidence",["fixed_weights","chromosome_draws","welch4"])
load("side_contribution",["fraction_ols"])
load("mask_effects",["centers","comparisons"])

# Count both references for all thirteen available libraries,
# including the control that is not eligible for matched inference.
roster=read(TAB/"mask_subset_sources.tsv")
cohort=roster[roster.complete_pairs].sort_values(["stage","condition","rep"]).reset_index(drop=True)
assert len(roster)==13 and len(cohort)==12
assert cohort.stage.tolist()==["P12"]*4+["adult"]*8
block=read(TAB/"me1_blocks_positions.tsv.gz")[["block","chrom","bp"]].copy()
pieces=read(TAB/"me1_blocks_parts.tsv.gz")
index=pd.Index(block.block).get_indexer(pieces.block)
assert index.min()>=0
units=read(TAB/"mask_units.tsv.gz")
windows=read(TAB/"mask_windows.tsv.gz")
windows=windows[windows.panel.isin(["left","right"])].copy()
columns=["key","chrom","panel","region"]
order=pd.MultiIndex.from_frame(units[columns]).get_indexer(pd.MultiIndex.from_frame(windows[columns]))
assert order.min()>=0 and len(np.unique(order))==len(windows)
all_regions=pd.concat([pieces[["chrom","start","end"]],windows[["chrom","start","end"]]],ignore_index=True)
profiles=np.zeros((len(units),2,12),dtype="i4")
for sample in roster.itertuples(index=False):
    path=STORE/f"{sample.run}.parquet"
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sample.sha
    frame=pd.read_parquet(path,use_threads=False)
    for j,ref in enumerate(MODES):
        d=position(frame,ref)
        selected=d[d.outcome.eq(5)]
        assert len(selected)==getattr(sample,ref)
        counts=np.zeros(len(all_regions),dtype="i4")
        for chrom,ix in all_regions.groupby("chrom").indices.items():
            values=np.sort(selected.mid.to_numpy()[selected.ch.eq(int(chrom[3:])).to_numpy()])
            start=np.searchsorted(values,all_regions.start.to_numpy()[ix])
            end=np.searchsorted(values,all_regions.end.to_numpy()[ix])
            counts[ix]=end-start
        field=sample.run+"_"+ref
        block[field]=np.bincount(index,weights=counts[:len(pieces)]).astype("i4")
        windows[field]=counts[len(pieces):]
        if sample.complete_pairs:
            sid=np.flatnonzero(cohort.run.eq(sample.run))[0]
            profiles[order,j,sid]=counts[len(pieces):]
    print(sample.run,len(frame),flush=True)
write(block,"block_count.tsv.gz")
write(windows,"flank_count.tsv.gz")

def available():
    return cohort,profiles
def available_blocks():
    return block.rename(columns={"block":"key"}).assign(panel="block")
# Recheck ratios where the source study actually retained them.
# Only the earlier P12 collection enters the current reduced study.
changes=[
    ("matrix('all')","available()"),
    ("read(TAB/'mask_all_samples.tsv.gz')","read(TAB/'mask_adult_samples.tsv.gz')"),
    ("ref=lib[lib.method==key].set_index('run').loc[samples.run]",
     "adult=samples.stage.eq('adult').to_numpy()\n            ref=lib[lib.method==key].set_index('run').loc[samples.run[adult]]"),
    ("np.log2(hi.sum(axis=0)/lo.sum(axis=0)),ref.ratio","np.log2(hi.sum(axis=0)/lo.sum(axis=0))[adult],ref.ratio"),
    ("read(TAB/'within_mask_all_counts.tsv.gz')","available_blocks()"),
    ("read(TAB/'within_mask_all_effects.tsv')","read(TAB/'within_mask_adult_effects.tsv')"),
    ("lab='early' if age=='P12' else 'adult'","if age=='P12':continue\n            lab='adult'"),
    ("assert assay.condition.tolist()==['ctrl']*4+['mut']*4",
     "n=2 if stage=='P12' else 4\n                    assert assay.condition.tolist()==['ctrl']*n+['mut']*n")]
load("mask_shares",["no_counts","expected","sides","blocks","run"],changes)
print("Comparison restricted to four first-collection P12 and eight adult samples.",flush=True)
run()
