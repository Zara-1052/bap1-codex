"""Inspect each cross-fitted gene-arm match and unrounded profile. Verification only."""
import os
from pathlib import Path
import inspect
import numpy as np
import pandas as pd
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_GENE_TIMING"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_evidence "
    "specificity specificity_panel laas_windows gene_timing gene_locations")
for script, text in (("fragment_quant","DEST"),("specificity_panel","FOLDER")):
    f = scratch / (script+".py")
    source = f.read_text()
    assert source.count(text+".mkdir(exist_ok=True)") == 1
    f.write_text(source.replace(text+".mkdir(exist_ok=True)", "assert "+text+".is_dir()"))
import gene_timing as gt
import gene_locations as gl
from branches import weigh as fit
records = []


def capture(target, design):
    a = inspect.currentframe().f_back.f_locals
    x = a["d"]
    label = a["mode"]
    j = a["j"]
    hi, lo, diagnostics = fit(target,design)
    records.append(dict(group=label, split=j, n=len(x), columns=",".join(design.columns)))
    table = pd.DataFrame(dict(landmark=x.landmark, high=target, upper=hi, lower=lo))
    table.to_csv(out/f"{label}_{j}.tsv",index=False,sep="\t")
    return hi, lo, diagnostics


gt.weigh = capture
trap = gt.trap_scores().reset_index()
trap.to_csv(out/"trap.tsv.gz",sep="\t",index=False)
d,raw,metadata = gt.assign_genes()
gt.designs(metadata).T.astype("<f8").tofile(out/"design.bin")
raw.T.astype("<f8").tofile(out/"raw.bin")
d[["landmark","ensembl","id10","id25","baseMean","me3_d","e_me3_d","k36me2_d","ac_d","ub_d"]].astype(
    {col:float for col in ("me3_d","e_me3_d","k36me2_d","ac_d","ub_d")}).to_csv(out/"genes.tsv",index=False,sep="\t")
gt.run()
d,_,_,profiles,masks = gl.prepare()
for name,panel in profiles.items():
    panel.to_numpy(dtype=float).T.astype("<f8").tofile(out/f"{name}.bin")
    (out/f"{name}.txt").write_text("\n".join(panel.columns)+"\n")
    np.asarray(masks[name],dtype="<i4").tofile(out/f"{name}_keep.bin")
gl.run()
pd.DataFrame(records).to_csv(out/"terms.tsv",index=False,sep="\t")
print(len(records),"fits and",sum(r["n"] for r in records),"assigned sites")

