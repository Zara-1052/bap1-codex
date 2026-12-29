"""Independent integer/decimal checks of the R count and tail identities.
Astra Python -B verification/rna/check_29r_ties.py from research/R.
Use original annotation, counts, nomination memberships and captured
weights from the historical models. R supplies the rows under test.
"""
from pathlib import Path
from math import prod, comb, isfinite
from functools import cache
from decimal import Decimal as D, getcontext
import pandas as pd
import numpy as np

getcontext().prec=80
root=Path("verification/rna")
replay=root/"iterations/29_within"
archive=Path("../investigations/polycomb/results")
current=Path("29_within_rna/tables")
def table(f):
    return pd.read_csv(f,sep="\t",float_precision="round_trip")
def original(name,ext=".tsv"):
    return table(archive/("within_rna_"+name+ext))
def block_ids(x):
    return dict(zip(x.block,range(len(x)),strict=True))
q=original("blocks",".tsv.gz")
ids=block_ids(q)
attr=original("annotation",".tsv.gz")
audit=original("validation")
fields=["sense","opposite","no_clip_or_insertion","overlap"]
counts={k:original(k,".tsv.gz")[audit["sample"]].to_numpy(dtype=np.int64) for k in fields}
depths={k:audit[k].to_numpy() for k in ("mapped","old_assigned")}
combined=counts["sense"]+counts["opposite"]
pooled=counts["opposite"].sum(axis=0)/combined.sum(axis=0)
pairs={}
a=table(archive/"within_orientation_initial_pairs.tsv.gz")
b=table(archive/"me1_within_initial_weights.tsv.gz")
pairs["k36"]=a[(a.match=="sequence")&(a.area=="internal")].copy()
pairs["me1"]=b[(b["mode"]=="map30")&(b.area=="internal")&(b.match=="position")].copy()
for p in pairs.values():
    p["h"]=p.high.map(ids)
    p["l"]=p.low.map(ids)
bp=q.intron_bp.to_numpy()

@cache
def neutral(source,measure,h,l):
    a,b=counts[source][[h,l]]
    if measure in ("meanlog","logHalf","logOne"):
        factor=1 if measure=="logOne" else 2
        a=factor*a+1
        b=factor*b+1
        return prod(map(int,np.r_[a[7:],b[:7]]))==prod(map(int,np.r_[a[:7],b[7:]]))
    if measure=="ratio":
        ah=int(a[7:].sum()-a[:7].sum())
        al=int(b[7:].sum()-b[:7].sum())
        return ah*int(bp[l])==al*int(bp[h])
    if measure=="any":
        return int((a[7:]>0).sum()-(a[:7]>0).sum())==int((b[7:]>0).sum()-(b[:7]>0).sum())
    if measure.endswith("constant_fraction"):
        identical=(combined[h]==combined[l]).all()
        if measure.startswith("above_"):
            identical=identical and neutral(source,"any",h,l)
        return identical
    base,number=measure.split("_at_least_")
    k=int(number)
    depth=depths[base]
    return ((a==b)|((a<k)&(b<k))|((a>=k)&(b>=k)&(depth==depth.min()))).all()

verified=table(current/"count_tie_summaries.tsv")
records=table(current/"count_tie_records.tsv.gz")
catalog=[]
for branch in ("models","sensitivity"):
    base=replay/branch
    inputs=table(base/"contributions.tsv.gz")
    keys=table(base/"keys.tsv")
    groups={i:g for i,g in inputs.groupby("index",sort=False)}
    memberships={}
    label="primary" if branch=="models" else "sensitivity"
    for j,row in keys.iterrows():
        if row.source not in counts:continue
        minimum=row.get("minimum_bp",10000)
        rule=row.get("exclude","all")
        panel=(row.driver,minimum,rule)
        p=pairs[row.driver]
        if panel not in memberships:
            keep=bp>=minimum
            if rule!="all":
                keep=keep&~attr[rule].to_numpy()
            active=p[keep[p.h]&keep[p.l]]
            arms={}
            for key,h,l in zip(active.id,active.h,active.l,strict=True):
                arms.setdefault(key,set()).add((h,l))
            memberships[panel]=arms
        arms=memberships[panel]
        genes=groups[j+1]
        assert set(arms)==set(genes.id)
        ties=np.asarray([all(neutral(row.source,row.measure,h,l) for h,l in arms[gene]) for gene in genes.id])
        values=genes.local_difference.to_numpy()
        corrected=np.where(ties,0.,values)
        details=records[(records.panel==label)&(records["index"]==j+1)]
        revised=details[details.local_difference!=details.corrected]
        assert set(revised.id)==set(genes.id[values!=corrected])
        assert all(revised.corrected==0)
        obs=verified[(verified.panel==label)&(verified.source==row.source)&(verified.driver==row.driver)&
             (verified.minimum_bp==minimum)&(verified.exclude==rule)&(verified.measure==row.measure)].iloc[0]
        assert obs.provable_ties==sum(ties)
        assert obs.corrected_negative==(corrected<0).sum() and obs.corrected_positive==(corrected>0).sum()
        assert abs(obs.corrected_negative_mass-genes.mass[corrected<0].sum())<1e-12
        assert abs(obs.corrected_median-np.median(corrected))<1e-12
        catalog.append(dict(panel=label,index=j+1,source=row.source,measure=row.measure,checked=len(genes),
                            proven=ties.sum(),changed=(values!=corrected).sum()))
    print(branch,"verified integer identities",flush=True)
summary=pd.DataFrame(catalog)
summary.to_csv(root/"29r11_integer.tsv",sep="\t",index=False)
print(summary.groupby("panel")[["checked","proven","changed"]].sum())

# Binomial CDF for the exact integer ratio of the smallest library to
# that library's depth. Evaluate k terms at 80 decimal digits with an
# unrestricted exponent range. Only positive powers enter the sum.
targets={key:int(values.min()) for key,values in depths.items()}
@cache
def failure(n,N,M,k):
    if n<k or N==M:return D(0)
    p=D(M)/D(N)
    q=D(N-M)/D(N)
    return sum(D(comb(n,j))*(p**j)*(q**(n-j)) for j in range(k))

weight=table(replay/"sensitivity/input_weights.tsv.gz")
baseline=table(replay/"sensitivity/contributions.tsv.gz")
changed=table(current/"expected_direction_changes.tsv.gz")
totals=table(current/"expected_directions.tsv")
groups={i:g for i,g in baseline.groupby("index",sort=False)}
details={i:g.set_index("id") for i,g in changed.groupby("index",sort=False)}
sets={}
checks=[]
for j,row in table(replay/"sensitivity/keys.tsv").iterrows():
    if "_at_least_" not in row.measure:continue
    side,level=row.measure.split("_at_least_")
    threshold=int(level)
    key=(row.driver,row["exclude"])
    if key not in sets:
        w=weight[(weight.driver==key[0])&(weight.exclude==key[1])].copy()
        w["i"]=w.block.map(ids)
        sets[key]={gene:list(zip(sub.i,sub.high,sub.low,strict=True)) for gene,sub in w.groupby("id",sort=False)}
    arms=sets[key]
    raw=counts[row.source]
    depth=depths[side]
    outcome=groups[j+1]
    evidence=details.get(j+1)
    original=outcome.local_difference.to_numpy()
    direction=np.sign(original)
    n_constant=0
    largest=0
    for r,(gene,mass,initial) in enumerate(zip(outcome.id,outcome.mass,original,strict=True)):
        selected=arms[gene]
        if any(int((raw[t,7:]>=threshold).sum())!=int((raw[t,:7]>=threshold).sum()) for t,h,l in selected):
            continue
        n_constant+=1
        value=D(0)
        for t,h,l in selected:
            terms=[failure(int(n),int(N),targets[side],threshold) for n,N in zip(raw[t],depth,strict=True)]
            value+=(D.from_float(float(h))-D.from_float(float(l)))*(sum(terms[:7])-sum(terms[7:]))
        value=value*100/(7*D.from_float(float(mass)))
        sign=int(value>0)-int(value<0)
        direction[r]=sign
        if evidence is not None and gene in evidence.index:
            entry=evidence.loc[gene]
            assert sign==entry.direction,(gene,sign,entry.direction)
            if sign!=0:
                log10=float(abs(value).log10())
                largest=max(largest,abs(log10-entry.log10_absolute_pp))
        elif sign!=np.sign(initial):
            raise ValueError((key,row.source,row.measure,gene,sign,initial))
    line=totals[(totals.driver==row.driver)&(totals.exclude==row["exclude"])&
                (totals.measure==row.measure)&(totals.source==row.source)].iloc[0]
    assert line.n==len(direction) and line.constant_counts==n_constant
    assert line.stable_negative==(direction<0).sum() and line.stable_positive==(direction>0).sum()
    assert abs(line.stable_negative_mass-outcome.mass[direction<0].sum())<1e-12
    assert line.changed==(direction!=np.sign(original)).sum()
    assert largest<1e-8
    checks.append(dict(index=j+1,genes=len(direction),checked=n_constant,changes=line.changed,
                       largest_log10=largest,disputed=line.disputed))
    if len(checks)%24==0:print("Verified",len(checks),"probability models",flush=True)
verified=pd.DataFrame(checks)
verified.to_csv(root/"29r12_decimal.tsv",sep="\t",index=False)
print("stable signs",verified[["checked","changes","disputed"]].sum())
print("maximum log10 error",verified.largest_log10.max())
