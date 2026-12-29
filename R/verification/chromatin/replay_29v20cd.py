"""Isolate the historical 16-input flank calculation and exercise it on available reads.
The original all-library matrix and share comparison do not exist. Use
raw paired mappings and trim to the 12 documented samples only after the
count check. Keep the model and difference expressions in their source.
"""
import ast
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t
from itertools import product

P = Path("../investigations/polycomb")
TAB = P/"results"
PANEL = TAB/"mask_h3k27_libraries.tsv"
STORE = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))/"retained/polycomb/mask_pairs"
INDICES = TAB/"mask_h3k27_indices.tsv"
destination = Path("verification/chromatin/flank_depth")
destination.mkdir(exist_ok=True)
WIDTH, SEED, TRIALS = 10**9, 62903, 20
REGIONS, METRICS = ["inner","near","outer"], ["ratio","share","ordering"]
hashes = []


def read(path):
    return pd.read_csv(path,sep="\t",low_memory=False)


def write(table,path):
    table.to_csv(destination/path.name,sep="\t",index=False,na_rep="NA")


def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record(run,mode,trial,selected,counts):
    sha = lambda a: hashlib.sha256(np.asarray(a,dtype="<i4").tobytes()).hexdigest()
    hashes.append(dict(run=run,method=mode,trial=trial,
                       selected_sha=sha(selected),counts_sha=sha(counts)))


def load(name,functions,folder="code",edits=()):
    path = P/folder/(name+".py")
    print(path,hash_file(path),flush=True)
    text = path.read_text()
    for old,new in edits:
        assert text.count(old)==1
        text=text.replace(old,new)
    definitions = [n for n in ast.parse(text).body if isinstance(n,ast.FunctionDef) and n.name in functions]
    assert len(definitions)==len(functions)
    exec(compile(ast.Module(body=definitions,type_ignores=[]),str(path),"exec"),globals())


load("mask_quantify",["source","position"])
load("side_evidence",["chromosome_draws","welch4"])
load("me1_within",["delta","design","uncertainty","interaction"])
load("within_mask",["summarize"])
load("k36_metrics",["observation"])
load("k36_side_visibility",["trials","summaries","draw"],folder="earlier/closeout",
     edits=[("signal=cum[last]-cum[first]",
             "signal=cum[last]-cum[first]\n                record(m.run_accession,label,trial,keep,signal)")])
first_trials, first_summaries = trials, summaries

windows = read(TAB/"mask_windows.tsv.gz")
sides = windows[windows.panel.isin(["left","right"])].reset_index(drop=True)
panel = read(PANEL)
roster = panel.iloc[:13].sort_values(["stage","condition","rep"]).reset_index(drop=True)
roster["key"] = roster.run_accession
depths = read(TAB/"mask_subset_sources.tsv").set_index("run").loc[roster.key].reset_index()
offset = sides.chrom.str.removeprefix("chr").astype("i8").to_numpy()*WIDTH
a,b = sides.start.to_numpy()+offset, sides.end.to_numpy()+offset
expected = {"hard":[], "full":[]}
for m in roster.itertuples(index=False):
    filename,proof = source(m)
    table = pd.read_parquet(filename,use_threads=False)
    for label in expected:
        x = position(table,label)
        x = x[x.outcome==5]
        u = np.sort(x.ch.to_numpy(dtype="i8")*WIDTH + x.mid.to_numpy())
        expected[label].append(np.searchsorted(u,b)-np.searchsorted(u,a))
expected = {name:np.stack(cols,axis=1) for name,cols in expected.items()}
thinned = draw(sides,roster,depths,expected)
write(pd.DataFrame(hashes),Path("flank_hashes.tsv"))
kept = np.flatnonzero(roster.key.isin(panel.run_accession.iloc[:12]))
assert len(kept)==12 and len(hashes)==520
assert depths[["hard","full"]].min().min()==depths.iloc[kept][["hard","full"]].min().min()
meta = roster.iloc[kept].reset_index(drop=True)
direct = {k:v[:,kept] for k,v in expected.items()}
thin = {k:v[:,kept] for k,v in thinned.items()}
weights = read(TAB/"k36_metrics_flanks_weights.tsv.gz")
coords = read(TAB/"side_measures.tsv.gz")
w = weights.query("population=='all' and driver=='usual' and baseline=='usual' and region=='inner'")
w = w.set_index("landmark").loc[coords.landmark, ["left","right"]].to_numpy()
indices = [sides[(sides.panel==p)&(sides.region=="inner")].reset_index().set_index("key").loc[
    coords.landmark,"index"].to_numpy() for p in ["left","right"]]
try:
    first_trials(w,*[thin["hard"][i] for i in indices])
except AssertionError:
    print("Earlier definition rejects the documented 12-library cohort")
else:
    raise AssertionError("The old shape condition must reject 12 columns")

# Use the updated group-size helper. Skip only the comparison to the
# non-existent all-profile mask_shares_effects table. R checks 29ps18
# separately in the actual 12-library panel.
load("k36_side_visibility",["trials","summaries","difference","main"],edits=[
    ("t,meta,depth,observed=physical()","t,meta,depth,observed=flank_windows,roster.iloc[kept].reset_index(drop=True),None,direct_counts"),
    ("thinned=draw(t,meta,depth,observed)","thinned=thin"),
    ("reference=read(TAB/'mask_shares_effects.tsv')","reference=None"),
    ("if metric=='share' and driver=='usual' and level=='observed':","if reference is not None:")])
flank_windows = sides
direct_counts = direct
main()
print("No 16-library fit was made.")
