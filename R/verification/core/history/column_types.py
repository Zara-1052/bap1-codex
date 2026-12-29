"""From research/R, run with astra Python -B. Historical pandas type checks.
Only verification. All assignments and coordinate calculations are in the
R chapters. Do not import an archived script.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import csv
here=Path("verification/core/history")
logs=Path("../logs")
out=[]
def note(log,field,n,before,after):
    assert (logs/(log+".log")).is_file()
    out.append([log,field,n,before,after])
    print(*out[-1])

# The historical key test required identical data types as well as values.
tab=pd.read_table("../verification/regions/CpGs.tsv.gz")
panel=pd.read_parquet("../investigations/direction/results/em_panel.parquet")
selected=panel.iloc[tab.panel_index].reset_index(drop=True)
rebuilt=pd.read_table("79_same_sites/regions/CpGs.tsv.gz")
assert tab.pos0.dtype.kind in "iu" and selected.pos0.dtype.kind in "iu"
assert tab.chrom.equals(selected.chrom) and not tab.pos0.equals(selected.pos0)
np.testing.assert_array_equal(tab.pos0,selected.pos0)
for key in ("chrom","pos0","end0","panel_index","window","site"):
    np.testing.assert_array_equal(tab[key],rebuilt[key])
assert "cp.pos0.equals(source.pos0)" in (logs/"verify_regions.log").read_text()
note("verify_regions","pos0",len(tab),f"Series.equals false for {tab.pos0.dtype} vs {selected.pos0.dtype}",
     "All six location and membership fields identical")

# The input exists. The historical expression retrieved a method instead.
x=pd.read_table("46_ring_dna/tables/library_sources.tsv").query("set == 'base'").copy()
assert "x.gt.isin" in (logs/"acquisition_fragments_part1.log").read_text()
assert len(x)==61 and x["sample"].is_unique and x["gt"].isin(["ctrl","mut"]).all()
try:
    x.gt.isin(["ctrl","mut"])
except AttributeError as problem:
    assert "isin" in str(problem)
else:
    raise ValueError("Expected the attribute lookup to return a method")
note("acquisition_fragments_part1","gt",len(x),"Attribute lookup fails","All genotype labels valid by column name")

# A DNA repeat distance and a difference in DNA modification have different
# units. Preserve the error message printed before the fix, and confirm the
# stored R decisions at the numeric operation in the successful program.
a=pd.read_parquet("../investigations/acquisition/results/ring_early_only.parquet")
z=pd.read_table("45_acquisition/historical/summit_units.tsv.gz")
for key in ["row","chrom","center","early","late","group","down5","joint"]:
    np.testing.assert_array_equal(a[key],z[key])
# At this point the first program had not yet created down5.
columns=a.drop(columns=["down5"]).rename(columns={"DNA_repeat":"DNA"})
try:
    columns["down5"]=columns.DNA.lt(-5)
except ValueError as problem:
    assert str(problem) in (logs/"acq_summits.log").read_text(),problem
else:
    raise ValueError("Duplicated columns were not rejected")
note("acq_summits","DNA",len(a),"Two columns for one output",
     "All assignment, threshold and joint indicators identical after renaming")
with (here/"column_types.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow("log field rows failure check".split())
    w.writerows(out)
