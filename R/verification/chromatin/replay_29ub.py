"""Verification only. Execute previously unarchived H2AK119ub count branches.

Set BAP1_UB_REPLAY to an unused private directory. The first call uses
BAP1_UB_STAGE=fragments. Then set the stage to genes, coding, sides or
blocks using the same fresh directory. Blocks require completed coding.
Run summaries after replay_29ub_models.R has written the extra fits.
No archived completion file can stand in for a missing raw count.
"""
import os
from pathlib import Path
from replay_29_panels import retained_panels, W

out = Path(os.environ["BAP1_UB_REPLAY"])
step = os.environ.get("BAP1_UB_STAGE","fragments")
if step=="fragments":
    out.mkdir(parents=True,exist_ok=False)
os.environ.setdefault("MARINER",str(W/"environments/mariner_env"))
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
    "events fragment_quant raw_stats age_scores age_interaction k36_six side_response side_evidence "
    "side_inference side_counts coding_counts coding_contrasts me1_sides gene_fragments me1_blocks "
    "gene_sets_masks")
f = scratch/"fragment_quant.py"
src = f.read_text()
assert src.count("DEST=RET/'raw_counts'")==1
f.write_text(src.replace("DEST=RET/'raw_counts'", "DEST=Path(os.environ['BAP1_UB_REPLAY'])/'raw_counts'"))
# The block count uses supplied interval coordinates. Mask construction
# and the gene-sets investigation are irrelevant to this counting test.
f = scratch/"me1_blocks.py"
f.write_text(f.read_text().replace("from mask_intervals import Hidden,get_mask",""))
f = scratch/"gene_sets_masks.py"
f.write_text("\n".join(line for line in f.read_text().splitlines() if line.startswith("LOCI=")))
import common
reader = common.read


def read_generated(path, **kwargs):
    filename = Path(path).name
    if "_ub_" in filename and filename.startswith(("side_", "coding_", "gene_fragment_", "me1_blocks_")):
        path = out/filename
    return reader(path,**kwargs)


def store(table,path,**kwargs):
    filename = out/Path(path).name
    assert filename.parent==out and not filename.exists()
    table.to_csv(filename,sep="\t",index=False,na_rep="NA",**kwargs)
    print("Saved isolated",filename.name,table.shape,flush=True)


common.read = read_generated
common.write = store
import fragment_quant as fq
assert fq.DEST == out/"raw_counts"
if step == "fragments":
    fq.run("ub", False)
    import raw_stats
    raw_stats.run("ub")
elif step == "genes":
    import gene_fragments
    gene_fragments.run("ub")
elif step == "coding":
    import coding_counts
    import coding_contrasts
    coding_counts.execute("ub")
    coding_contrasts.contrast("ub")
elif step == "sides":
    import me1_sides
    me1_sides.count("ub")
    me1_sides.readouts("ub")
elif step == "summaries":
    import coding_contrasts
    coding_contrasts.overview("ub")
elif step == "blocks":
    import me1_blocks
    me1_blocks.count("ub")
else:
    raise ValueError(step)
print(step,"verified from",out)

