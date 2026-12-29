"""Audit-only capture of the original selections, separate from the R experiment.
Only the named function definitions are loaded. No mapper, setup, download,
preparation or module-level filesystem call is executed.
"""
from pathlib import Path
import ast
import hashlib
import json
import os
import numpy as np
import pandas as pd

P = Path("../investigations/polycomb")
TAB = P / "results"
STORE = Path(os.environ.get("BAP1_WORK", "/data2/codex/work")) / "retained/polycomb/mask_pairs"
PANEL = TAB / "mask_h3k27_libraries.tsv"
INDICES = TAB / "mask_h3k27_indices.tsv"
AUTO = [f"chr{i}" for i in range(1,20)]
fai = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))/"reference_data/mm10.fa.fai"
LENGTHS = {r[0]:int(r[1]) for r in [line.split() for line in fai.read_text().splitlines()] if r[0] in AUTO}
root = Path(os.environ["BAP1_MASK_REPLAY"])
root.mkdir(parents=True,exist_ok=False)
WIDTH = 10**9
TRIALS = 20
SEED = 62903
hashes = []


def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return pd.read_csv(path,sep="\t",low_memory=False)


def write(table,path):
    table.to_csv(root/path.name,sep="\t",index=False,na_rep="NA")


def record(run,mode,trial,selected,counts):
    sha = lambda a: hashlib.sha256(np.asarray(a,dtype="<i4").tobytes()).hexdigest()
    hashes.append(dict(key=run,reference=mode,trial=trial,
                       selected_sha=sha(selected),counts_sha=sha(counts)))


def load(name,functions,target=None,add=None):
    path = P/"code"/(name+".py")
    print(path,hash_file(path),flush=True)
    text = path.read_text()
    if target:
        assert text.count(target)==1
        text = text.replace(target,target+"\n"+add)
    definitions = [n for n in ast.parse(text).body if isinstance(n,ast.FunctionDef) and n.name in functions]
    assert len(definitions)==len(functions)
    exec(compile(ast.Module(body=definitions,type_ignores=[]),str(path),"exec"),globals())


load("mask_quantify",["source","position"])
load("mask_subset",["windows","quantify"],"signal=counts[b]-counts[a]",
     "                record(r.run_accession,label,trial,used,signal)")
meta = read(PANEL).iloc[:12].sort_values(["stage","condition","rep"]).reset_index(drop=True)
meta["key"] = meta.run_accession
names = read(TAB/"mask_subset_sources.tsv").set_index("run").loc[meta.key].reset_index()
areas = windows()
observed,thin = quantify(names,meta,areas)
pd.DataFrame(hashes).to_csv(root/"subset_hashes.tsv",sep="\t",index=False)
hashes.clear()
SEED = 632770
load("k36_visibility",["recount"],"obs=aggregate(cumulative[h]-cumulative[l])",
     "            record(r.run_accession,'full',trial,sampled,obs)")
# Use only the archived boundaries and row identities for the second
# replay. The fresh R version rebuilds the selection independently.
locations = read(TAB/"k36_visibility_levels.tsv.gz")
sites = locations[locations.population=="exact"].copy()
interior = locations[locations.population=="gene_interior"].copy()
blocks = pd.Index(interior.key.astype(int))
parts = read(TAB/"me1_blocks_parts.tsv.gz")
parts = parts[parts.block.isin(blocks)].copy()
parts["row"] = blocks.get_indexer(parts.block)+len(sites)
sites["row"] = np.arange(len(sites))
segments = pd.concat([x[["chrom","start","end","row"]] for x in (sites,parts)],ignore_index=True)
np.testing.assert_array_equal(np.bincount(segments.row,weights=segments.end-segments.start),locations.bp)
roster = names[names.stage=="adult"].reset_index(drop=True)
prior = read(TAB/"within_mask_adult_counts.tsv.gz").query("panel=='block'").set_index("key")
prior.index = prior.index.astype(int)
known = {}
for mode in ["hard","full"]:
    matrix = prior.loc[blocks,roster.run+"_"+mode].to_numpy()
    known[mode] = np.vstack([observed[mode][:len(sites),-8:],matrix])
draws = recount(locations,segments,roster,known)
pd.DataFrame(hashes).to_csv(root/"level_hashes.tsv",sep="\t",index=False)
print("Checked",len(hashes),"second-study trials")
# Restore the independent original K36 and K27 channels from the
# retained rebalance archive and raw 29c block count tables.
import inspect
from scipy.stats import rankdata, spearmanr, t as student
load("coding_joint",["interval"])
load("k36_visibility",["transform","effects","covariates","residuals","analyze"])
source_panel = TAB/"rebalance"
arrays = np.load(source_panel/"arrays.npz")
summits = pd.read_parquet(source_panel/"d.parquet")
np.testing.assert_array_equal(sites.key,summits.landmark)
b = read(TAB/"me1_blocks_positions.tsv.gz").set_index("block").loc[blocks].reset_index()
assert b.id.nunique()==1451
locations.loc[locations.population=="gene_interior","id"] = b.id.to_numpy()
locations.loc[locations.population=="gene_interior","location"] = b.midpoint.to_numpy()
locations.loc[locations.population=="exact","location"] = np.log1p(summits.tss_dist.to_numpy())
import pysam
with pysam.FastaFile(str(fai.with_suffix(""))) as reference:
    dna = [reference.fetch(r.chrom,r.start,r.end).upper() for r in sites.itertuples()]
assert all(len(x)==4001 for x in dna)
locations.loc[locations.population=="exact","GC"] = [(x.count("G")+x.count("C"))/4001 for x in dna]
locations.loc[locations.population=="exact","CG"] = [x.count("CG")/4001 for x in dna]
locations.loc[locations.population=="exact","hidden"] = summits.hidden.to_numpy()
locations.loc[locations.population=="gene_interior",["GC","CG","hidden"]] = b[["GC","CG","hidden"]].to_numpy()
metadata = read(TAB/"coding_adult_libraries.tsv")
np.testing.assert_array_equal(metadata.key,roster.run)
k36_columns = [c for c in b if c.startswith("adult_k36me2_")]
raw = read(TAB/"me1_blocks_adult_counts.tsv.gz").query("mode=='map30'").set_index("block").loc[blocks]
adults = raw[metadata.key].to_numpy(dtype="f8")*1.e9/metadata.map30.to_numpy()[None,:]/b.bp.to_numpy()[:,None]
k36 = np.vstack([arrays["k"],np.log2(1+b[k36_columns].to_numpy()).reshape(len(b),2,6)])
k27 = np.vstack([arrays["adult_log"].reshape(len(sites),8),np.log2(adults+.025)])
panel = {"original":k27}
for k,v in known.items():
    panel[k] = transform(v,roster[k],locations)
for i,w in enumerate(draws):
    panel[f"draw_{i}"] = transform(w,roster.hard,locations)
ranks = []
omitted = []
old_residual = residuals


def residuals(design,selector,values):
    frame = inspect.currentframe().f_back.f_locals
    x = old_residual(design,selector,values)
    if not design.shape[1]:
        m = rankdata(values[selector],axis=0)
        digest = hashlib.sha256((2*m.T).astype("<i4").tobytes()).hexdigest()
        ranks.append(dict(population=frame["label"],omitted=frame["omit"],
                          records=len(m),fields=m.shape[1],digest=digest))
    if frame["omit"] != "none":
        for index,name in enumerate(frame["names"][:3]):
            for j,group in enumerate(frame["ages"]):
                omitted.append(dict(population=frame["label"],assay=name,group=group,
                      adjustment=frame["option"],omitted=frame["omit"],
                      rho=float(x[:,j]@x[:,3+3*index+j])))
    return x


analyze(locations,k36,panel)
write(pd.DataFrame(ranks),Path("rank_checks.tsv"))
write(pd.DataFrame(omitted),Path("rank_omissions.tsv.gz"))
