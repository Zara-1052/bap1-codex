"""Capture all RNA cells, adjusted-model covariates and genomic draws. Verification only."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_SIDE_ADJUST"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response "
    "side_dna side_evidence window_rna window_rna_test side_adjusted")
f = scratch / "fragment_quant.py"
source = f.read_text()
assert source.count("DEST.mkdir(exist_ok=True)") == 1
f.write_text(source.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
import side_adjusted as s
import side_evidence as a
main, values, paired, rna = s.rna_counts()
for name, y in dict(local=values, **rna).items():
    print(name, y.shape)
    y.ravel(order="F").astype("<f8").tofile(out/(name+".bin"))
main[["landmark", "chrom", "start", "end"]].to_csv(out/"centers.tsv", sep="\t", index=False)
d, _, _ = s.prepare(s.matched("primary"))
assert list(d.landmark) == list(paired.landmark)
valid = s.join_data(d)
indicator = [*s.BASE, "z_c2", "z_d2", "rna_c2", "rna_d2", "atac_d",
             "P7", "P21", "P21_k36", "P21_ac", "P7_ac", "me3_c", "me3_d", "e_me3_d"]
for k in (1, 2):
    indicator.extend([f"{mark}_b{k}{mode}" for mark in ("mc","hmc") for mode in ("","_sq")])
fields = [f"{r}_side_{k}" for r in s.REGIONS for k in indicator]
d[["landmark", *fields]].to_csv(out/"adjustment.tsv.gz", sep="\t", index=False, na_rep="NA")
for n in range(5,20):
    labels = sorted(d.chrom.unique())[:n]
    w = a.chromosome_draws(np.array(labels))(np.eye(n))
    w.T.astype("<i4").tofile(out/f"side_draws_{n}.bin")
    print(n, w.shape)

