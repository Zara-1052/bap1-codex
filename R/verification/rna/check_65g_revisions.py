# From research/R using the installed Astra Python
# /data2/codex/work/environments/astra/bin/python -B verification/rna/check_65g_revisions.py
# Compare earlier and final review claims with the reconstructed
# denominators. Read the original CSVs and logs, without importing
# any archived functions. Discrete membership must agree exactly.
from pathlib import Path
from hashlib import sha256
from subprocess import check_output
import re
import numpy as np
import pandas as pd
out = Path("verification/rna")
original = Path("../reviews/opus_audit/gst_runs/verify")
atac = Path("../reviews/opus_audit/atac_counts/verify")
tables = Path("65_gst_runs/tables")
lab = Path("/data2/rs_256/workdir/DPA/MeCP2")
def read(name,base=tables):
    return pd.read_table(base/name,float_precision="round_trip")
records = read("history_records.tsv",out)

def previous(path):
    src = str(path).removeprefix("../")
    row = records.loc[records.source==src].iloc[0]
    text = check_output(["git","--no-pager","--no-optional-locks","-C","..","cat-file","blob",row.object])
    assert sha256(text).hexdigest()==row.sha256 and sha256(path.read_bytes()).hexdigest()==row.current_sha256
    return text.decode()
before = previous(original/"README.md")
now = (original/"README.md").read_text()
assert "inside the band" in before and "below the lowest" in now
assert "0.49% (mut) over all 15 columns" in now
assert "0.177–0.194 / 0.242–0.464" in now
assert "25% off" in now and "index_17" in now

# 1. Rebuild normalized multipliers from each full column. The raw
# integrality tolerance is the 1e-6 criterion in the archived analysis.
# Per-column ratios use the 1e-12 agreement standard of 65ga07.
products = read("depth_positions.tsv")
scopes = read("depth_scopes.tsv")
alt = read("april_alternative.tsv")
bam = pd.read_table(original/"logs/v_libsize.log",comment="#",names=["id","mapped","unmapped"])
stats = dict(zip(bam.id,bam.mapped))
encoded = (original/"logs/v_libsize_product.log").read_text().splitlines()
assignments = []
for line in encoded:
    match = re.match(r"^\s+(\S+)\s+(\S+)\s+k=(\d+) factor (\S+) product (\d+) \(([-+0-9.]+)%\)",line)
    if match:
        column,id,k,factor,product,pct=match.groups()
        assignments.append((column,id,int(k),float(factor),int(product),float(pct)))
assert len(assignments)==len(products)==44
results = []
def compare(name,actual,ref,tol=0):
    x,y=np.asarray(actual),np.asarray(ref)
    assert x.shape==y.shape and x.size>0
    if x.dtype.kind in "USOb":
        errors=(x!=y).astype(float)
    else:
        errors=np.abs(x-y)
    bad=(errors>tol*(1+np.abs(y))) if tol else (errors>0)
    row=dict(check=name,n=x.size,maximum=float(errors.max()),outside=int(bad.sum()),tolerance=tol)
    if bad.any() or not np.isfinite(errors).all():
        raise AssertionError(row)
    results.append(row)
files = {"aug":"260806_MeCP2_adult_filtered_final","agectrl":"MeCP2_ctrl_adultvsyoung",
         "agemut":"MeCP2_mut_adultvsyoung"}
product_values = []
for label,stem in files.items():
    block=products.loc[products.table==label]
    values=pd.read_csv(lab/stem/(stem+"_normalized_counts.csv"),index_col=0)
    compare(label+" names",list(values.columns[5:]),block.column)
    multipliers,depths=[],[]
    for column in values.columns[5:]:
        logcol,source,k,factor,total,pct=next(z for z in assignments if z[0]==column)
        x=values[column].values
        unit=x[x>0].min()
        actual=next(i for i in (1,2,3) if abs(x/(unit/i)-np.rint(x/(unit/i))).max()<1e-6)
        multiplier=unit/actual
        assert k==actual and round(multiplier,6)==factor and round(multiplier*stats[source])==total
        multipliers.append(multiplier)
        depths.append(stats[source])
    p=np.multiply(multipliers,depths)
    keep=~block.column.isin(["S48mut1","P90_mut1"]).values
    compare(label+" multipliers",multipliers,block.diffbind_factor,1e-12)
    compare(label+" depths",depths,block.bam_mapped)
    compare(label+" products",p,block.mapped,1e-12)
    compare(label+" mapped deviation",100*(p/p[keep].mean()-1),block.percent_from_reference,1e-12)
    compare(label+" within range",(p>=p[keep].min())&(p<=p[keep].max()),block.within_range)
    for row in scopes.loc[scopes.table==label].itertuples():
        chosen=p if row.definition=="all" else p[keep]
        compare(label+" "+row.definition+" CV",[len(chosen),100*chosen.std()/chosen.mean(),
                 100*chosen.std(ddof=1)/chosen.mean()],[row.columns,row.population_cv_pct,row.sample_cv_pct],1e-12)
    if label=="agectrl":
        factor=multipliers[list(block.column).index("adult_ctrl6")]
        predicted=[100*(factor*next(n for lib,n in stats.items() if lib.startswith(f"260404_index_{i}_"))/p.mean()-1)
                  for i in alt["index"]]
        compare("alternative depths",predicted,alt.difference_pct,1e-12)
        assert round(predicted[list(alt["index"]).index(17)])==25
assert all(~products.loc[products.s48,"within_range"])
assert scopes.loc[(scopes.table=="agemut"),"population_cv_pct"].round(2).to_list()==[.49,.56]

# 2. Recheck all 60 peers per definition and their extrema. The
# independent verifier's saved table identifies the endpoints
# before the correction of the printed range.
limits = read("peer_ranges.tsv")
peers = read("peer_slopes.tsv")
maxima = read("peer_maxima.tsv")
source = read("v_g4_partial_nulls.tsv",original/"results")
assert len(peers)==1080 and len(maxima)==18
for r in maxima.itertuples():
    key=(r.genotype,r.strength,r.coordinates)
    sample=peers.loc[(peers.genotype==r.genotype)&(peers.strength==r.strength)&(peers.coordinates==r.coordinates)]
    assert len(sample)==60 and not sample.duplicated(["run","one","pair"]).any()
    comparison=sample.slope_single*np.where(sample.run==260226,-1,1)
    compare(str(key)+" signed nulls",comparison,sample.slope,1e-12)
    compare(str(key)+" extrema",[comparison.min(),comparison.max()],[r.negative,r.positive],1e-12)
    if r.coordinates=="historical":
        row=source.loc[(source.genotype==r.genotype)&(source.strength==r.strength)].iloc[0]
        compare(str(key)+" release",[row.n,row.partial_slope,row.null_partial_slope_min,row.null_partial_slope_max],
                [r.n,r.partial_slope,r.negative,r.positive],1e-12)
for r in limits.itertuples():
    d=maxima.loc[(maxima.genotype==r.genotype)&(maxima.coordinates==r.coordinates)]
    if r.subset!="all_three":
        d=d.loc[d.strength!="otheryoung"]
    compare("range "+r.genotype+" "+r.coordinates+" "+r.subset,
       [d.partial_slope.min(),d.partial_slope.max(),d.positive.min(),d.positive.max(),len(d)],
       [r.min_observed,r.max_observed,r.min_positive_maximum,r.max_positive_maximum,r.proxies],1e-12)
    assert (d.partial_slope>d.positive).all()==r.all_exceed
reported=limits.loc[(limits.genotype=="ctrl")&(limits.coordinates=="historical")]
compare("control null maximum lower endpoint",reported.min_positive_maximum.round(3),[.142,.177])
assert limits.all_exceed.all()

# 3. Compare original and revised statements about the ATAC consensus,
# the doubling proxy, and the mitochondrial sample-date ranges.
early=previous(atac/"README.md")
final=(atac/"README.md").read_text()
assert "The rule remains unrecovered" in early and "78,674 of 78,674" in final
consensus=read("agreement.tsv",Path("64_atac/consensus"))
possible=consensus.loc[consensus.identical==consensus.tested]
assert len(possible)==1 and possible.file.item()=="consensus_all_combined" and possible.subtracted.item()==0
drops=read("chromosome_summary.tsv",Path("64_atac/consensus"))
assert possible.rows.item()==78674 and possible.tested.item()==75867
assert drops.dropped.sum()==2807 and drops.loc[drops.chr=="chrY","dropped"].item()==251
reported=Path("64_atac/read_models/reported")
double=read("doubling.tsv",reported)
same=double.loc[double.area=="autosomal"].set_index("unit")
compare("double and read assignments",same.loc[["frags","twice","reads"],"sig"],[12443,13685,13478])
compare("percent increments",(100*(same.loc[["twice","reads"],"sig"]/same.loc["frags","sig"]-1)).round(1),[10.,8.3])
mito=read("v10_frip_offsets.tsv",reported)
march=mito.library.str[-1].astype(int)<=3
assert len(mito)==12 and mito.chrM_share_mapped[march].max()<=.031 and mito.chrM_share_mapped[~march].min()>=.071
summary=pd.DataFrame(results)
print("Populations, depth factors, partial nulls and ATAC checks",len(summary),summary.n.sum(),"entries")
print(summary.sort_values("maximum",ascending=False).head().to_string(index=False))
summary.to_csv(out/"65g_revisions.tsv",sep="\t",index=False)
