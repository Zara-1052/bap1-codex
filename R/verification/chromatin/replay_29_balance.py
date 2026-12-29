"""Verification-only replay of the original SciPy termination codes.

The R scientific implementation is in 29_polycomb/cross_design.R and
section_29l1... through section_29l2.... Here original Python is loaded
from isolated copies for numerical diagnostics only. Select pure module
functions by name. No original imports that run stages or write data.
Run from research/R with astra Python after 29l2. Set BAP1_29_POPULATION
to one study label to reproduce just that set of checks.
"""
from pathlib import Path
import ast
import hashlib
import os
import tempfile
from itertools import permutations, product

import numpy as np
import pandas as pd
import scipy

base = Path.cwd()
ref = base.parent / "investigations/polycomb"
code = ref / "code"
source = ref / "results"
folder = source / "rebalance"
out = base / "verification/chromatin"
local = Path(tempfile.mkdtemp(prefix="balance29_", dir=os.environ["TMPDIR"]))
print("NumPy", np.__version__, "pandas", pd.__version__, "SciPy", scipy.__version__)


def pure(name, functions=(), constants=()):
    raw = (code / name).read_bytes()
    (local / name).write_bytes(raw)
    print(name, hashlib.sha256(raw).hexdigest(), flush=True)
    tree = ast.parse(raw)
    if name != "cross_design.py":
        tree.body = [f for f in tree.body if
                     (isinstance(f, ast.FunctionDef) and f.name in functions) or
                     (isinstance(f, ast.Assign) and isinstance(f.targets[0], ast.Name)
                      and f.targets[0].id in constants)]
    exec(compile(tree, str(local / name), "exec"), globals())


pure("cross_design.py")
pure("methyl_groups.py", ["tag"], ["COMMON", "ARM"])
pure("k36_six.py", ["pairs"])
pure("methyl_disjoint.py", ["select_me1", "specification", "nominate"], ["SIMPLE"])


def read(path):
    return pd.read_csv(path, sep="\t")


def verify(label):
    d = pd.read_parquet(folder / "d.parquet")
    with np.load(folder / "arrays.npz") as z:
        m, k = z["m"], z["k"]
        if label in ("control_A", "control_B"):
            ix = [0, 1] if label == "control_A" else [2, 3]
            for age in ("early", "adult"):
                x = z[age + "_cpm"]
                d[age + "_initial"] = np.log2(x[:, 0, ix] + .25).mean(1)
    if label == "genes":
        timing = read(source / "timing_genes.tsv.gz").set_index("landmark")
        weights = read(source / "timing_gene_weights.tsv.gz")
        ids = weights[weights.contrast.eq("expressed")].landmark
        genes = timing.loc[ids]
        i = pd.Index(d.landmark).get_indexer(ids)
        assert np.all(i >= 0)
        d = d.iloc[i].reset_index(drop=True)
        m, k = m[i], k[i]
        raw = ref.parent / "rna/tables"
        libraries = read(raw / "public_rnaseq_biology.tsv").set_index("public_name")
        assets = [f"RNAseqLate{g}{r}" for g in ("Ctrl", "Mut") for r in range(1, 8)]
        samples = libraries.loc[assets].accession
        values = read(raw / "salmon_joint_unadjusted_normalized_counts.tsv").set_index("gene_id")
        actual = np.log2(values.loc[genes.id10, samples].to_numpy(dtype=float) + .5)
        d["gene_control"] = actual[:, [0, 1, 3]].mean(1)
        d["gene_pos"] = genes.pos.to_numpy()
        d["ln_gene_length"] = np.log(genes.length.to_numpy())
    fields = specification(d, label)
    checks = []
    for x, groups, keys in nominate(d, m, k, None, label):
        fit = balance(x, groups, fields, ["selected_m", "selected_m_sq"],
                      ["selected_k", "selected_k_sq"], 20 if label == "genes" else 40)
        checks.append(dict(**keys, **fit.status))
    fit = pd.DataFrame(checks)
    old = read(source / f"methyl_disjoint_{label}_balance.tsv")
    assert len(fit) == len(old) == 288
    result = fit[["split", "fold"]].copy()
    cat = ["n_terms", "rank", "iterations", "converged", "status", "message",
           "bfgs_success", "bfgs_status", "bfgs_message", "n_refine"]
    for key in cat:
        result[key] = fit[key]
        result[key + "_changed"] = (old[key] != fit[key])
    for key in ("dual_value", "minimum_ess", "maximum_weight", "final_gradient",
                "max_smd", "max_weight_change"):
        result[key] = fit[key]
        result[key + "_error"] = (fit[key] - old[key]).abs()
    result.to_csv(out / f"29_{label}_scipy.tsv", sep="\t", index=False)
    flags = result.filter(regex="_changed$").sum()
    print(label, flags, result.filter(regex="_error$").max(), flush=True)
    assert not flags.any()


if __name__ == "__main__":
    for label in os.environ.get("BAP1_29_POPULATION", "main,genes,control_A,control_B").split(","):
        verify(label)

