"""Replay stored panel assignments and regenerate the omitted thinning draws.
Run in astra Python from research/R. The original normalize_selected function
draws one hypergeometric vector per unique physical library. No study program
entry point is executed.
"""
import sys
from pathlib import Path
from hashlib import sha256
import pandas as pd
import numpy as np

sys.dont_write_bytecode = True
study = Path("../investigations/perturbation_rna").resolve()
sys.path.insert(0,str(study))
import power_sensitivity as power
archive = study/"results"
assignments = pd.read_table(archive/"full_exon_equal_depth_sample_assignments.tsv")
counts = pd.read_table(archive/"star_counts_primary.tsv.gz",index_col="gene_id")
meta = pd.read_table(archive/"public_contrast_membership.tsv")
records = []
for row in assignments.itertuples():
    physical = set()
    for panel in power.PANELS:
        group = meta.loc[meta.contrast==panel]
        for condition in ["control","perturbed"]:
            runs = group.loc[group.condition==condition,"run_accession"].tolist()
            saved = getattr(row,panel+"_"+condition).split(";")
            assert saved == power.RNG.choice(runs,6,replace=False).tolist()
            physical.update(saved)
    chosen = sorted(physical)
    sampled = power.normalize_selected(counts,chosen,row.assigned_fragments_per_library)
    assert (sampled.sum(axis=0)==row.assigned_fragments_per_library).all()
    records.append(dict(iteration=row.iteration,libraries=len(chosen),
                        counts_sha256=sha256(sampled.astype("<i4").tobytes(order="F")).hexdigest()))
    if len(records)%20==0:
        print(len(records),"iterations",flush=True)
pd.DataFrame(records).to_csv("verification/rna/16r_reference.tsv",sep="\t",index=False)
