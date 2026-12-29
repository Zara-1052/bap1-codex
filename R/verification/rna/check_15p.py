# From research/R after 15p–15p3 with Astra Python
# /data2/codex/work/environments/astra/bin/python -B verification/rna/check_15p.py
# Independently re-read the original count tables under both missing-label
# conventions. Never execute either archived program. Membership, ranks,
# sample labels, sign and q decisions and displayed digits must be exact.
from pathlib import Path
from hashlib import sha256
from io import StringIO
import numpy as np
import pandas as pd
from scipy.stats import t, false_discovery_control

out=Path("verification/rna")
current=Path("15_cell_identity/tables")
earlier=Path("15_cell_identity/historical")
old=Path("../investigations/cell_identity")
bulk=Path("../investigations/rna/tables")
def read(name,path=earlier):
    return pd.read_table(path/name,float_precision="round_trip")
records=read("15_earlier_sources.tsv",out)
for r in records.itertuples():
    assert sha256(Path(r.record).read_bytes()).hexdigest()==r.sha256
    assert sha256(Path(r.program).read_bytes()).hexdigest()==r.current
    assert Path(r.log).read_text().splitlines()[1].startswith(r.sha256)
checks=[]
def compare(scope,field,x,y,atol=0,rtol=0):
    a,b=np.asarray(x),np.asarray(y)
    assert a.shape==b.shape,(scope,field,a.shape,b.shape)
    missing=pd.isna(a)!=pd.isna(b)
    both=~(pd.isna(a)|pd.isna(b))
    if a.dtype.kind in "OUSb" or b.dtype.kind in "OUSb":
        gap=(a[both]!=b[both]).astype(float)
        failed=gap>0
    else:
        gap=np.abs(a[both]-b[both])
        failed=gap>atol+rtol*np.abs(b[both])
    record=dict(scope=scope,field=field,entries=a.size,missing=int(missing.sum()),largest=float(gap.max(initial=0)),
                outside=int(failed.sum()),atol=atol,rtol=rtol)
    if missing.any() or failed.any():
        print(record)
        for i in np.flatnonzero(failed)[:4]:
            print(a[both][i],b[both][i])
        raise AssertionError((scope,field))
    checks.append(record)

# 1. Authenticate all stage and group totals independently from the
# Sepp matrix made during the investigation. Use the two documented
# parsers. These are actual group names, including the text "nan".
samples_file=old/"results/sepp_groups.tsv"
umi=read("sepp_umi.tsv.gz",old/"results").set_index("gid")
context=read("gene_context.tsv.gz",old/"results").set_index("gene")
genes=context.reset_index().set_index("gene_id_unversioned")
assert genes.index.is_unique and umi.index.is_unique
meta=read("public_rnaseq_biology.tsv",bulk).set_index("accession")
fits=read("marker_results.tsv")
ranked=read("marker_ranks.tsv.gz")
selected=read("panel_members.tsv.gz")
scores=read("animal_scores.tsv.gz")
raw_name=read("membership.tsv.gz",old/"results")
raw_name["symbol"]=raw_name.gene.fillna(raw_name["index"]).fillna(raw_name.gid)
original=read("effects.tsv",old/"results")
groups=read("unassigned_groups.tsv")
sepp_focus=read("sepp_focus.tsv",old/"results")
focus=set(sepp_focus.symbol)
reference=read("focus_denominators.tsv")
tests=["delta","se","df","lo","hi","p","min_omit","max_omit"]
all_effects=[]
for label in ("earlier","corrected"):
    sections=pd.read_table(samples_file,keep_default_na=label=="earlier")
    compare(label,"ordered groups",sections["sample"],groups["sample"])
    compare(label,"included classes",sections.group.notna(),groups[label])
    compare(label,"sample totals",umi[sections["sample"]].sum(axis=0),groups.n_counts)
    output=(read("earlier_sepp_focus.tsv") if label=="earlier" else sepp_focus)
    for stage,age in sections.groupby("stage"):
        q=umi.loc[umi.symbol.isin(focus),age["sample"]].T.groupby(age.set_index("sample").group).sum().T
        q["total"]=q.sum(axis=1)
        q["UBC"]=q.filter(regex="^UBC_").sum(axis=1)
        q["symbol"]=umi.loc[q.index,"symbol"]
        assert q.symbol.is_unique
        available=output.loc[output.stage==stage].set_index("symbol").sort_index()
        expected=q.set_index("symbol").reindex(columns=available.columns.drop("stage"),fill_value=0).sort_index()
        compare(label+" "+stage,"focus IDs",available.index,expected.index)
        compare(label+" "+stage,"all focus counts",available[expected.columns],expected)
        detail=reference.loc[reference.stage==stage].set_index("symbol").sort_index()
        compare(label+" "+stage,"focus denominators",detail[label],expected.total)

    # 2. Hold fixed the non-Sepp panel memberships verified in 15e.
    # Independently reconstruct all 160 selected rows and every
    # unselected candidate under the original stable top-20 order.
    assigned={}
    for name,cluster in raw_name.loc[~raw_name.panel.str.startswith("Sepp_")].groupby("panel"):
        assigned[name]=cluster.sort_values("rank").symbol.tolist()
    for window,ages in [("postnatal",["P0","P4","P7","P14"]),("later",["P4","P7","P14"])]:
        panel=sections.loc[sections.stage.isin(ages)]
        sums=umi[panel["sample"]].T.groupby(panel.set_index("sample").group).sum().T
        for kind in ["UBC_Hcrtr2","UBC_Trpc3","UBC_diff","UBC"]:
            name=f"Sepp_{window}_{kind}"
            u=(sums.filter(regex="^UBC_").sum(1) if kind=="UBC" else sums[kind])
            frac=u/sums.sum(1)
            match=genes.reindex(u.index)
            allowed=match.eligible.eq(True)&(~match.gene.isin(["Eomes","Hcrtr2"]))&u.ge(4)
            full=frac[allowed].sort_values(ascending=False,kind="stable")
            expected=full.index[:20]
            r=ranked.loc[ranked.panel==name].set_index("gid")
            core=label+" "+name
            compare(core,"full IDs",r.index,sums.index)
            compare(core,"numerator",r.numerator,u)
            compare(core,"denominator",r["denominator_"+label],sums.sum(1))
            compare(core,"eligibility",r.eligible,allowed)
            compare(core,"eligible ranks",r["rank_"+label].reindex(full.index),np.arange(1,len(full)+1))
            compare(core,"shares",r["share_"+label],frac,1e-14)
            group=selected.loc[(selected.version==label)&(selected.panel==name)].sort_values("rank")
            assigned[name]=genes.loc[expected,"gene"].tolist()
            compare(core,"selected markers",group.gene,assigned[name])
            compare(core,"order and share",group.frac,full.iloc[:20],1e-14)
    if label=="corrected":
        for name,symbols in assigned.items():
            chosen=raw_name.loc[raw_name.panel==name].sort_values("rank")
            compare("final membership",name,symbols,chosen.symbol)

    # 3. Refit every library score and all four BH families. The
    # raw model comparison permits 1e-12 absolute and 1e-10 relative
    # differences for log transforms and linear algebra. Comparison
    # to the archived table uses its established 10-digit precision.
    from_signal={}
    for age in ("p12","adult"):
        expression=read(f"salmon_{age}_adjusted_normalized_counts.tsv",bulk).set_index("gene_id")
        x=np.log2(1+expression)
        m=meta.loc[x.columns]
        assert m.stage.eq(age).all()
        values={}
        for name,symbols in assigned.items():
            values[name]=x.loc[context.loc[symbols,"gene_id"]].mean(0)
        for name in ("Eomes","Hcrtr2","Dnmt1"):
            values[name]=x.loc[context.loc[name,"gene_id"]]
        pairs={"Eomes_vs_UBC":("Eomes","UBC_20"),"UBC_vs_GC":("UBC_20","Granule_20"),
               "Eomes_vs_GC":("Eomes","Granule_20")}
        for cl in ("Granule","Purkinje","MLI1","Bergmann"):
            pairs[cl+"_regional"]=(cl+"_IX_X",cl+"_other")
        for sub in ("postnatal","later"):
            pairs["Sepp_"+sub+"_subtype"]=(f"Sepp_{sub}_UBC_Hcrtr2",f"Sepp_{sub}_UBC_Trpc3")
        for name,(positive,negative) in pairs.items():
            values[name]=values[positive]-values[negative]
        y=pd.DataFrame(values)
        imported = scores.loc[(scores.stage==age)&(scores.version==label)].pivot(index="index",columns="panel",values="score")
        assert set(imported.index)==set(y.index) and set(imported.columns)==set(y.columns)
        compare(label+" "+age,"scores",imported.loc[y.index,y.columns],y,1e-12,1e-10)
        for adjusted in (True,False):
            group=label+" "+age+" "+str(adjusted)
            cols=[np.ones(len(x.columns))]
            if adjusted:
                if age=="p12":
                    factors=[m.sex,m.age_days]
                else:
                    factors=[m[["sex","age_days","birth_date","collection_date"]].astype(str).agg("/".join,axis=1)]
                for term in factors:
                    cols.extend(pd.get_dummies(term,drop_first=True).values.T)
            cols.append(m.condition.eq("mut"))
            design=np.column_stack(cols).astype(float)
            df=design.shape[0]-design.shape[1]
            assert np.linalg.matrix_rank(design)==design.shape[1]
            inv=np.linalg.inv(design.T@design)
            beta=inv@design.T@y.values
            resid=y.values-design@beta
            se=np.sqrt(inv[-1,-1]*(resid**2).sum(0)/df)
            half=t.ppf(.975,df)*se
            p=2*t.sf(abs(beta[-1]/se),df)
            omit=np.array([np.linalg.lstsq(np.delete(design,i,0),np.delete(y.values,i,0),rcond=None)[0][-1] for i in range(len(y))])
            expected=pd.DataFrame(dict(delta=beta[-1],se=se,df=df,lo=beta[-1]-half,hi=beta[-1]+half,p=p,
                          min_omit=omit.min(0),max_omit=omit.max(0),q=false_discovery_control(p)),index=y.columns)
            r=fits.loc[(fits.stage==age)&(fits.version==label)&(fits.adjust==adjusted)].set_index("panel").loc[y.columns]
            assert len(r)==105 and (r.tests==len(r)).all()
            for field in tests+["q"]:
                compare(group,field,r[field],expected[field],1e-12,1e-10)
            compare(group,"sign",np.sign(r.delta),np.sign(expected.delta))
            compare(group,"q threshold",r.called,expected.q<.05)
            if label=="corrected":
                published=original.loc[(original.stage==age)&(original.adjust==adjusted)].set_index("panel").loc[r.index]
                for field in published.columns.drop(["stage","adjust"]):
                    compare(group+" release",field,r[field],published[field],1e-12,5.01e-10)
            all_effects.append(expected.reset_index(names="panel").assign(stage=age,adjust=adjusted,version=label))
    # 4. Full display from both actual logs, including Sepp markers
    # and unaffected panels sharing the same adjusted-P family.
    logfile="panels_0.log" if label=="earlier" else "panels.log"
    text=(old/"logs"/logfile).read_text().splitlines()
    i=next(i for i,line in enumerate(text) if line.startswith("stage "))
    visible=pd.read_csv(StringIO("\n".join(text[i:-2])),sep=r"\s+")
    rows=fits.loc[(fits.version==label)&fits.adjust &
            fits.panel.str.contains(r"_20$|^UBC|^Eomes|^fraction|regional|Sepp|Hcrtr2")]
    idx=["stage","panel"]
    observed=visible.set_index(idx).sort_index()
    projected=rows.set_index(idx).sort_index()
    assert list(observed.index)==list(projected.index) and len(observed)==90
    for col in observed.columns:
        compare(label+" original display",col,projected[col].round(4),observed[col])

# 5. Check all crossing IDs and the exact plotted summaries in 15l.
f=pd.concat(all_effects)
key=["stage","panel","adjust"]
a=f[f.version=="earlier"].set_index(key)
b=f[f.version=="corrected"].set_index(key).loc[a.index]
change=(a.q<.05)!=(b.q<.05)
native=read("significance_changes.tsv").set_index(key)
assert set(native.index)==set(a.index[change]) and len(native)==2
plot=read("plot_eomes_vs_markers.tsv",current)
for row in plot.loc[plot.panel!="six"].itertuples():
    i=(row.stage.lower(),row.panel,True)
    for label,d in [("earlier",a),("corrected",b)]:
        compare("plotted "+label,row.panel+" "+row.stage,[row.delta,row.lo,row.hi],d.loc[i,["delta","lo","hi"]].values.astype(float),1e-12,1e-10)
print("Exact displayed cells",2*90*len(observed.columns),"and",len(f),"independently refitted models")
print(native[["q_earlier","q_corrected"]].to_string())
summary=pd.DataFrame(checks)
print("Checks",len(checks),"entries",summary.entries.sum(),"missing changes",summary.missing.sum(),"outside",summary.outside.sum())
summary.to_csv(out/"15p.tsv",sep="\t",index=False)
