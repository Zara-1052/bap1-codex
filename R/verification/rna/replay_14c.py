"""Record inputs inside an isolated copy of the reference's direction_metrics.
Run from research/R with the astra Python. For verification only.
Preserve the original pandas qcut, statsmodels design and fitted covariance.
A trace inserted after conf_int exports local variables to a fresh destination.
"""
from pathlib import Path
import os, csv, hashlib, shutil, importlib.util, sys
import numpy as np
import pandas as pd

root = Path.cwd()
reference = root.parent / "investigations" / "perturbation_rna"
source = reference / "selected.py"
scratch = Path(os.environ["TMPDIR"]) / "observe_14c"
out = root / "verification/rna/reference_14c"
assert (root / "14_perturbations/section_14a_panels.R").is_file()
scratch.mkdir(exist_ok=False)
out.mkdir(exist_ok=False)
raw = source.read_text()
print("Source", source, hashlib.sha256(source.read_bytes()).hexdigest(), flush=True)
# Original output directory is redirected by moving the file into scratch.
# Explicitly assign the *read* roots needed by bap1_inputs. Do not invoke main.
text = raw.replace('LAB = HERE.parent / "rna/tables"',
                   'LAB = Path(' + repr(str(reference.parent / "rna/tables")) + ')')
anchor = '    low, high = fitted.conf_int().loc["selected"].tolist()'
assert text.count(anchor) == 1
text = text.replace(anchor, anchor + '\n    record_input(locals())')
copy = scratch / "selected.py"
copy.write_text(text)
spec = importlib.util.spec_from_file_location("reference_selected", copy)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
assert module.RESULT == scratch / "results"
effects = module.bap1_inputs()
headers = []
print("Package versions", pd.__version__, np.__version__, module.sm.__version__, flush=True)
def record(scope):
    tag = "_".join([version, scope["panel"], scope["stage"], str(scope["threshold"]),
                    scope["direction"], str(int(scope["long_genes"]))])
    table = scope["data"]
    design = scope["design"]
    z = table[["gid","block","baseline","length","bap1","q"]].reset_index(drop=True)
    z["signed_effect"] = scope["val"]
    z["length_bin"] = scope["lc"].codes + 1
    z["expression_bin"] = scope["bc"].codes + 1
    z["design"] = ["x"+"".join(str(i) for i in row) for row in design.to_numpy().astype(int)]
    z.to_csv(out/(tag + ".tsv.gz"), sep="\t",index=False,compression={"method":"gzip","compresslevel":2})
    beta = scope["fitted"]
    headers.append(dict(tag=tag, n=len(table), cols=len(design.columns), rank=beta.model.rank,
                        clusters=table.block.nunique(), coefficient=beta.params["selected"],
                        standard_error=beta.bse["selected"], low=scope["low"], high=scope["high"],
                        python_columns=" | ".join(design.columns)))
module.record_input = record
for version in ["historical","verified","strict","parent_id"]:
    suffix = "" if version=="historical" else "_"+version
    selected = pd.read_table(reference / "results" / ("published_gene_sets"+suffix+".tsv"))
    for panel,genes in selected.groupby("panel"):
        for stage, stage_rows in effects.groupby("stage"):
            all_genes = stage_rows.merge(genes,on="gid",how="left",validate="one_to_one")
            eligible = all_genes.chrom.isin(module.AUTOSOMES) & all_genes.bap1.notna()
            for threshold in (10,50):
                frame = all_genes.loc[eligible & all_genes.baseline.ge(threshold)]
                for direction in ("loss","gain"):
                    for long_genes in (False,True):
                        module.direction_metrics(frame,stage,panel,direction,threshold,long_genes)
    print(version, "cumulative fits", len(headers), flush=True)
recorded = pd.DataFrame(headers)
assert recorded.tag.is_unique
recorded.to_csv(out / "coefficients.tsv", sep="\t", index=False)
