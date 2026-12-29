"""Isolated original assignment and leave-one-chromosome trace, not an R analysis input.

Use astra Python with a new BAP1_GENELINK_REPLAY directory under private scratch.
"""
from pathlib import Path
import inspect
import os
import warnings

import numpy as np
import pandas as pd
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_GENELINK_REPLAY"])
out.mkdir(parents=True, exist_ok=False)
retained_panels("genes_link scales")
import genes_link as genes
import scales
from branches import weigh as fit

membership, design_terms = [], []


def capture(y, x):
    local = inspect.currentframe().f_back.f_locals
    info = local["info"]
    q = local["q"]
    if info["mode"] == "raw":
        membership.append(pd.DataFrame(dict(scope=scope, definition=info["definition"],
            score=info["score"], landmark=q.landmark, ensembl=q.ensembl, upper=y, value=q[info["score"]])))
    record = dict(scope=scope, **info, n=len(q), fields=",".join(x.columns))
    design_terms.append(record)
    try:
        return fit(y, x)
    except (genes.PerfectSeparationWarning, genes.BalanceFailure) as error:
        record["reason"] = str(error)
        raise


genes.weigh = capture
chosen, nominees = [], []
scales_input = []
for scope in ["training", "holdout", "all"]:
    _, d = genes.datasets(scope)
    for definition in ["all", "active", "inside", "one", "isolated", "early"]:
        x = genes.one_gene(d, definition)
        chosen.append(x[["landmark", "ensembl", "name"]].assign(scope=scope, definition=definition))
        genes.summarize(x, definition)
    # The paired analysis retains only the winner per gene. Preserve
    # every candidate at the same pre-selection point for comparison.
    inside = d[d.strict_inside].sort_values(["ensembl", "center"]).reset_index(drop=True)
    for gene, group in inside.groupby("ensembl"):
        labels = group.landmark.to_numpy()
        centers = group.center.to_numpy()
        for i, j in zip(*np.triu_indices(len(group), k=1)):
            distance = centers[j] - centers[i]
            if distance >= 4001:
                nominees.append([scope, gene, labels[i], labels[j], distance])
    for scope_name in ["neighborhood", "disjoint", "inside", "distant"]:
        z = scales.assembly(scope, scope_name)
        group = z.chrom.to_numpy()
        for mark in ["k36me2", "k36me3"]:
            arrays = scales.libraries(z, mark)
            targets = [k for k in scales.REPORT + ["rna_check", "focal_z", "focal_ac", "focal_k363"]
                       if not k.startswith((mark, "b_" + mark))]
            if mark == "k36me3":
                targets.remove("focal_k363")
            y = z[targets].to_numpy()
            for mode in ["raw", "local", "extended"]:
                design = scales.model_covariates(z, mode, scope_name)
                subsets = ["all", *sorted(set(group))]
                estimates = []
                for omit in subsets:
                    keep = group != omit
                    if omit == "all":
                        value, qc = scales.estimator(arrays, y, design)
                    else:
                        value, qc = scales.estimator(arrays[keep], y[keep], design[keep])
                    estimates.append(value)
                key = len(scales_input)
                scales_input.append(dict(index=key, scope=scope, definition=scope_name, mark=mark, mode=mode,
                    targets=",".join(targets), omissions=",".join(subsets), n=len(z)))
                np.savez_compressed(out / f"{key}.npz", library=arrays, design=design, outcomes=y,
                                    estimates=np.stack(estimates))
        print(scope, scope_name, len(z), flush=True)
pd.concat(chosen).to_csv(out / "chosen.tsv.gz", index=False, sep="\t")
pd.DataFrame(nominees, columns=["scope", "ensembl", "left", "right", "distance"]).to_csv(
     out / "pairs.tsv.gz", index=False, sep="\t")
pd.concat(membership).to_csv(out / "selection.tsv.gz", index=False, sep="\t")
pd.DataFrame(design_terms).to_csv(out / "gene_terms.tsv", index=False, sep="\t")
pd.DataFrame(scales_input).to_csv(out / "scales.tsv", index=False, sep="\t")
print("Source inputs verified for", len(design_terms), "gene models and", len(scales_input), "local regressions")
