# From research/R after 60q4   /data2/codex/work/environments/astra/bin/python -B verification/rna/check_60q4.py
# Check the R diagnosis against retained arrays, weights and endpoints.
# The old sum runs are tested separately. No archived program is imported.
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import load_npz
import pyarrow.parquet as pq

reference = Path("/data2/codex/work/retained")
atlas = reference / "atlas/dyads"
old = Path("../investigations/composition/results")
new = Path("60_composition/historical")
tables = Path("60_composition/tables")

def read(path):
    return pd.read_csv(path, sep="\t", float_precision="round_trip")

# All discrete comparisons and binary32 measurements must be exact.
# Matrix dot products and saved binary64 means permit 1e-9 percentage
# point differences, as in the 60q check. No change in missingness is allowed.
checks = []

def compare(field, x, y, tolerance=0):
    x, y = np.asarray(x), np.asarray(y)
    assert x.shape == y.shape, (field, x.shape, y.shape)
    if x.dtype.kind in "USOb":
        gap = x != y
        na = 0
    else:
        na = int(np.count_nonzero(np.isnan(x) != np.isnan(y)))
        gap = np.nan_to_num(np.abs(x.astype(float)-y), nan=0)
    failed = np.flatnonzero(gap > tolerance)
    checks.append(dict(field=field, values=x.size, missing_changes=na,
                       largest=float(gap.max()), tolerance=tolerance,
                       outside=len(failed)))
    if len(failed) or na:
        print(checks[-1], failed[:5], flush=True)
        raise AssertionError(field)

with np.load(atlas / "coordinates.npz") as archive:
    coordinates = archive["all_cg"]
    keep = archive["keep"]
rows = read(new / "absent_pools.tsv")
pools = read(tables / "lab_samples.tsv")
coords = coordinates[keep]
ratios = np.empty((len(coords),8), dtype=np.float32)
step = 1 << 28
for i in range(1,20):
    chrom = f"chr{i}"
    first, end = np.searchsorted(coordinates, [i*step,(i+1)*step])
    low, high = np.searchsorted(coords, [i*step,(i+1)*step])
    with np.load(reference / f"quant/adult/{chrom}.npz") as archive:
        counts = archive["raw"][keep[first:end]]
        assert archive["fields"].astype(str).tolist()[2:4] == ["num_modC","num_C"]
        assert archive["sample_id"].astype(str).tolist() == pools.sample_id.tolist()
    depth = counts[:,:,2]+counts[:,:,3]
    with np.errstate(invalid="ignore"):
        ratios[low:high] = 100*counts[:,:,2]/depth
    absent = np.flatnonzero(~(depth>0).all(axis=1))
    detail = rows.loc[rows.chrom == chrom]
    assert len(detail) == 8*len(absent)
    for k, label in enumerate(pools.label):
        frame = detail.loc[detail.pool == label]
        assert np.all(frame.sample_id==pools.sample_id.iloc[k])
        assert np.array_equal(frame.slot.values, low+absent+1)
        assert np.array_equal(frame.start.values, coords[low+absent]-i*step)
        assert np.array_equal(frame.modified.values, counts[absent,k,2])
        assert np.array_equal(frame.depth.values, depth[absent,k])
        assert np.array_equal(frame.missing.values, depth[absent,k]==0)
        assert np.array_equal(frame.earlier_pp.values, ratios[low+absent,k],equal_nan=True)
print("Affected samples, positions, numerators and denominators",len(rows))
full = np.load(atlas / "adult_lab_mod.npy",mmap_mode="r")
present = np.isfinite(ratios).all(axis=1)
assert not present.all()
compare("complete dyads",present,np.load(atlas/"late_export_available.npy"))

# Retained sparse weights and completed adult release check the panel path.
targets = read(new / "earlier_targets.tsv")
panels = read(old / "target_sets.tsv")
revised = read(old / "lab_targets_mod.tsv")
weights = load_npz(atlas / "weights.npz")
regions = pq.read_table(atlas / "context.parquet",columns=["first","n"],use_threads=False)
a = regions["first"].to_numpy().astype("int64")
b = a + regions["n"].to_numpy()
removed = np.flatnonzero(~present)
bad_tile = np.searchsorted(removed,b) > np.searchsorted(removed,a)
tiles = read(new / "earlier_tiles.tsv")
for k, label in enumerate(pools.label):
    values = ratios[:,k]
    compare("whole-grid complete ratios "+label, values[present],full[present,k])
    group = targets.loc[targets.pool==label]
    compare("target order "+label,group.panel,panels.panel)
    compare("target earlier "+label,group.earlier_pp,weights@values,1e-9)
    compare("missing target mass "+label,group.missing_weight,weights@np.isnan(values),1e-14)
    compare("target revised "+label,group.revised_pp,revised[label],1e-9)
    absent = np.flatnonzero(~np.isfinite(values))
    first = absent[0]+1 if len(absent) else np.nan
    missing = (b >= first)
    common = ~bad_tile & ~missing
    # Regenerate both cumulative series. Even jointly covered tiles can
    # have subtraction roundoff if another pool's gap was earlier.
    pre = np.cumsum(np.r_[0.,values],dtype="f8")
    post = np.cumsum(np.r_[0.,np.nan_to_num(full[:,k],nan=0.)],dtype="f8")
    prior_mean = (pre[b]-pre[a])/(b-a)
    new_mean = (post[b]-post[a])/(b-a)
    assert np.array_equal(~np.isfinite(prior_mean),missing)
    largest = np.max(np.abs(prior_mean[common]-new_mean[common]))
    diagnostics = tiles.loc[tiles.pool==label].iloc[0]
    fields = ["first_missing_slot","tiles","earlier_missing","revised_missing",
              "rescued","excluded_with_other_pools","joint_measured","max_joint_abs_pp"]
    compare("prefix and missing tiles "+label,diagnostics[fields].to_numpy(float),
            [first,len(a),missing.sum(),bad_tile.sum(),(missing & ~bad_tile).sum(),
             (bad_tile & ~missing).sum(),common.sum(),largest])
print("Total pool-level undefined targets",int(targets.earlier_pp.isna().sum()))
print("Missing individual ratios",np.isnan(ratios).sum())
summary = pd.DataFrame(checks)
print(summary.groupby("tolerance")[["values","missing_changes","outside"]].sum())
summary.to_csv("verification/rna/60q4.tsv",sep="\t",index=False)
