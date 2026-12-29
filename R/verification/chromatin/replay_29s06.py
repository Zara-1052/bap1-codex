"""Capture the original chromosome multiplicities and all paired signals. Verification only."""
import os
from pathlib import Path
import numpy as np
from replay_29_panels import retained_panels

out = Path(os.environ["BAP1_SIDE_INFERENCE"])
out.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_inference")
f = scratch / "fragment_quant.py"
source = f.read_text()
assert source.count("DEST.mkdir(exist_ok=True)") == 1
f.write_text(source.replace("DEST.mkdir(exist_ok=True)", "assert DEST.is_dir()"))
import side_inference as s
d = s.read(s.TAB / "side_measures.tsv.gz")[["landmark", "chrom", "center", "held"]]
d.to_csv(out / "sites.tsv", sep="\t", index=False)
for method in ("plot", "raw"):
    for mode, ids, panels, pseudo in s.signals(method, d):
        print(mode, ids, pseudo)
        (out/(mode+".txt")).write_text("\n".join(ids)+"\n")
        for (band, side), values in panels.items():
            values.T.astype("<f8").tofile(out / f"{mode}_{band}_{side}.bin")
for selected in (np.ones(len(d), dtype=bool), d.held.to_numpy()):
    labels = np.unique(d.chrom[selected])
    y = np.column_stack([d.chrom == label for label in labels])
    counts = s.resample(selected, d.chrom.to_numpy())(y)
    print(labels, counts.shape)
    counts.T.astype("<i4").tofile(out / f"draws_{len(labels)}.bin")
    (out/f"labels_{len(labels)}.txt").write_text("\n".join(labels)+"\n")

