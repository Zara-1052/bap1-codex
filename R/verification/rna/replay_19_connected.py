"""Run the original downstream checks on the R-rebuilt contact numerators and denominators.

Run from research/R in astra with serial BLAS after export_19_connected.R.
Writes land only in verification/rna/reference_19_connected. The original
study and earlier read-only files remain unaltered. No network calls.
"""
from pathlib import Path
import sys, os
import pandas as pd
root = Path("..").resolve()
out = Path("verification/rna/reference_19_connected")
out.mkdir(exist_ok=False)
counts = Path(os.environ["TMPDIR"])/"contact_replay"
os.environ.update(RESEARCH=str(root),WORK=str(root.parent/"work"),REPOS=str(root.parent/"repos"))
sys.dont_write_bytecode = True
sys.path[0:0] = [str(root/"investigations/long_genes"),str(root/"code/core")]
import evidence,signatures,balance_split,crossover,adjacent
# Only the count source changes for the assay calculation. Original
# non-contact inputs are read from their recorded study destinations.
roster = pd.read_table("verification/rna/19_connected_inputs.tsv")
for row in roster.itertuples():
    assert evidence.hash_file(Path(row.file)) == row.source_sha
    assert evidence.hash_file(counts/(row.tag+".parquet")) == row.transfer_sha
evidence.KEEP = counts
for tag in ("lab100","lab25"):
    genes, assays = evidence.assemble(tag)
    evidence.write(genes,out/(tag+"_genes.tsv.gz"),float_format="%.10g")
    for function in (balance_split.rotate,balance_split.conditional):
        for label,frame in function(genes,assays).items():
            suffix=".tsv.gz" if len(frame)>100 else ".tsv"
            evidence.write(frame,out/(tag+"_"+label+suffix),float_format="%.10g")
    if tag=="lab100":
        w = dict(signatures.contrasts(genes))
        frame = pd.concat([genes[["gid","name","chrom","panel","main"]],pd.DataFrame(w)],axis=1)
        evidence.write(frame,out/"lab100_weights.tsv.gz",float_format="%.12g")
# The source's crossover entry point writes only to its own TAB variable.
# The neighboring-region check requires a separately authenticated copy
# of each contact file, whose hashes are recorded during the R export.
crossover.TAB = out
crossover.main()
adjacent.TAB = out
for name,digest in adjacent.FILES.items():
    assert evidence.hash_file(adjacent.KEEP/(name+".parquet")) == digest
adjacent.KEEP = counts
adjacent.FILES = {name:roster[roster.tag==name].transfer_sha.item() for name in adjacent.FILES}
adjacent.run()
print("Connected assay, assignment, resolution, and flanking comparisons complete")
