"""Check unsaved design and assignment details of the archived joint models.
From research/R run with the original astra Python. All archived inputs are
read only. Only the pure category_design function is imported.
"""
from pathlib import Path
from itertools import combinations
from hashlib import sha256
import sys
import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.dont_write_bytecode = True
study = Path("../investigations/perturbation_rna").resolve()
sys.path.insert(0,str(study))
from normal_links import category_design, FEATURES
destination = Path("verification/rna/reference_16op")
destination.mkdir(exist_ok=False)
normal = [f"{x}_logFC" for x in FEATURES]
specificity = ["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
for stage,measure in [("fans_confirmed","exon"),("fans_confirmed","body"),
                      ("fans_confirmed","introns"),("TRAP_KD","exon")]:
    folder = study/"results/stages"/stage
    x = pd.read_table(folder/f"full_{measure}_joint_gene_effects.tsv.gz")
    members = pd.read_table(folder/"public_contrast_membership.tsv")
    panels = [key for key in ("etv1","top1_2b","brd4") if key in x]
    rng = np.random.default_rng(56481)
    label = stage + "_" + measure
    records = []
    for age,genes in x.groupby("stage"):
        for span,frame in [("all",genes),("long",genes.loc[genes.length>=100000])]:
            frame = frame.reset_index(drop=True)
            base = category_design(frame)
            for panel in panels:
                base[panel+"_baseline"] = np.log2(frame[panel+"_baseline"]+1)
            base = sm.add_constant(base)
            adjusted = pd.concat([base,frame[normal+specificity]],axis=1)
            adjusted.insert(0,"gid",frame.gid)
            adjusted.to_csv(destination/f"{label}_{age}_{span}.tsv.gz",sep="\t",index=False)
            groups = list(frame.block.unique())
            for model in ["base","normal_specificity"]:
                for a,b in combinations(panels,2):
                    draws = np.stack([rng.integers(0,len(groups),len(groups)) for _ in range(1000)])
                    records.append(dict(stage=age,length_group="all" if span=="all" else ">=100kb",
                        model=model,pair=a+"_minus_"+b,n_blocks=len(groups),
                        blocks_sha256=sha256("\n".join(groups).encode()).hexdigest(),
                        draws_sha256=sha256(draws.astype("<i2").tobytes()).hexdigest()))
    pd.DataFrame(records).to_csv(destination/f"{label}_draws.tsv",sep="\t",index=False)
    assignments = []
    for name in panels:
        panel = members.loc[members.contrast.eq(name)]
        control = panel.loc[panel.condition.eq("control"),"run_accession"].tolist()
        kd = panel.loc[panel.condition.eq("perturbed"),"run_accession"].tolist()
        for strategy in ("natural_half","equal3_per_condition"):
            def split(items):
                shuffled = rng.permutation(items)
                n = len(shuffled)//2 if strategy=="natural_half" else 3
                stop = len(shuffled) if strategy=="natural_half" else 6
                return [";".join(half) for half in (shuffled[:n],shuffled[n:stop])]
            for iteration in range(100):
                c1,c2 = split(control)
                a1,a2 = split(kd)
                assignments.append(dict(panel=name,strategy=strategy,iteration=iteration,
                                        ctrl_1=c1,ctrl_2=c2,kd_1=a1,kd_2=a2))
    pd.DataFrame(assignments).to_csv(destination/f"{label}_assignments.tsv",sep="\t",index=False)
    print(label,len(records),"resamples",len(assignments),"library splits",flush=True)
