"""Reconstruct historical gene assignments and original PCG64 draws for 16m/n.
From research/R run with the original astra Python, PYTHONDONTWRITEBYTECODE=1
and a private TMPDIR. This verifies regenerated procedures. The original
investigation stored intervals rather than the individual draws.
"""
from pathlib import Path
from hashlib import sha256
import importlib.util
import os
import sys
import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
study = Path("../investigations/perturbation_rna").resolve()
raw = study / "results"
test = Path("/data2/codex/work/scratch/perturbation_rna/implementation_stage_check/results")
temporary = Path(os.environ["TMPDIR"]) / "observe_16mn_v2"
temporary.mkdir(exist_ok=False)
destination = Path("verification/rna/reference_16mn")
destination.mkdir(exist_ok=False)
sys.path.insert(0, str(study))

# Keep only functions needed to select the genes and regenerate the draws.
# Suppress original table writes before executing the isolated copies.
def observed(name, text):
    assert ".to_csv(" not in text and ".write_text(" not in text
    path = temporary / (name + ".py")
    path.write_text(text)
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    module.OUT = raw
    return module

links = (study / "normal_links.py").read_text().split("def normal_correlations")[0]
links = links.replace(
    '    r, slopes = moments(stats[selected].sum(axis=1))',
    '    observe(frame, selected)\n    return 0., 0., 0., 0.'
)
normal = observed("normal_links", links)
normal.RNA = study.parent / "rna/tables"
effect_code = (study/"full_effects.py").read_text().split("def publisher_checks")[0]
effects = observed("full_effects", effect_code.replace(",category_design",""))
enrichment = (study/"full_enrichment.py").read_text().split("    pd.DataFrame(rows).to_csv")[0]
enrichment = enrichment.replace(
    "    sampled=sums[RNG.integers(0,len(sums),size=(1000,len(sums)))].sum(axis=1)",
    "    observe(data,RNG.integers(0,len(sums),size=(1000,len(sums))))\n    return 0., 0."
)
enrich = observed("full_enrichment",enrichment)
bap1, _ = normal.input_effects()

def digest(text):
    return sha256(text.encode()).hexdigest()

def record(frame, draws):
    groups = list(frame.groupby("block").groups)
    assert draws.shape == (1000, len(groups))
    pairs = "\n".join(gid+"\t"+block for gid,block in zip(frame.gid,frame.block))
    rows.append(dict(n_genes=len(frame),n_blocks=len(groups),replicates=1000,
                     genes_sha256=digest(pairs),blocks_sha256=digest("\n".join(groups)),
                     draws_sha256=sha256(draws.astype("<i2").tobytes()).hexdigest()))

normal.observe = record
enrich.observe = record
for stage in ("implementation_check","fans_provisional","fans_confirmed","TRAP_KD"):
    # Directory enumeration changed on archival transfer. Use the source
    # execution order, corresponding to the original per-stage membership.
    src = test if stage == "implementation_check" else raw
    for measure in (["exon"] if stage == "TRAP_KD" else ["exon","body","introns"]):
        directory = "public_de" if measure == "exon" else "public_de_" + measure
        all_tables = effects.effect_tables(src / directory)
        order = ["etv1_provisional"]
        if stage in ("fans_confirmed","TRAP_KD"):
            names = pd.read_table(raw/"stages/fans_confirmed/public_contrast_membership.tsv")
            order.extend(names.contrast.unique())
        if stage == "TRAP_KD":
            order.append("brd4")
        tables = {p:all_tables[p] for p in order}

        rows = []
        if stage != "implementation_check" or measure == "exon":
            normal.RNG = np.random.default_rng(86719)
        effects.correlation_metrics(bap1,tables)
        pd.DataFrame(rows).to_csv(destination/f"{stage}_{measure}_draws.tsv",sep="\t",index=False)
        print(stage,measure,"correlation",len(rows),flush=True)
        rows = []
        if stage != "implementation_check" or measure == "exon":
            enrich.RNG = np.random.default_rng(50263)
        enrich.effect_tables = lambda path: tables
        sys.argv = ["full_enrichment.py","--measure",measure]
        enrich.main()
        pd.DataFrame(rows).to_csv(destination/f"{stage}_{measure}_directional_enrichment_draws.tsv",sep="\t",index=False)
        print(stage,measure,"enrichment",len(rows),flush=True)
