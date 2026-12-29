"""From research/R run Astra python -B verification/rna/replay_65_adult.py MARK
for H2AK119ub, H3K27ac, H3K27me3 and checks. Instrumented original functions only."""
from pathlib import Path
import os,csv,sys
import pyarrow as pa
import pandas as pd
import numpy as np
mark=sys.argv[1]
study=Path("../reviews/opus_audit/seacr_adult")
out=Path("verification/rna/iterations/65_adult")/mark
out.mkdir(exist_ok=False,parents=True)
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
def module(path):
    code=path.read_text().replace("os.path.dirname(os.path.abspath(__file__))","destination")
    code=code.replace("pa.set_cpu_count(3)","pa.set_cpu_count(1)").replace("pa.set_io_thread_count(3)","pa.set_io_thread_count(1)")
    code=code.replace("threads=2","threads=1")
    assert "__file__" not in code
    ns=dict(__name__="isolated",destination=str(out))
    exec(compile(code,str(path),"exec"),ns)
    return ns
audit=module(study/"seacr_adult_class.py")
review=module(study/"verify/pileup_verify.py")
def store(d,key): d.to_csv(out/(key+".tsv.gz"),sep="\t",index=False)
if mark=="checks":
    rows=[]
    with open(audit["SHEETS"]+"/P12_K119ubsamples_instance.csv",encoding="utf-8-sig") as fh:
        sheet={r["SampleID"]:r for r in csv.DictReader(fh)}
    for sid in ("ctrl1","mut3"):
        peaks,_,_=audit["load_peaks"](sheet[sid]["Peaks"].strip(),"calib"+sid)
        rows.append(peaks.assign(sid=sid,line=peaks.index))
    cal=pd.concat(rows,ignore_index=True)
    store(cal,"calibration_sample")
    calls=[]
    baseline=audit["max_cov"]
    def instrument(left,right,s,e):
        v=baseline(left,right,s,e)
        calls.append((s,e,len(left),v))
        return v
    audit["max_cov"]=instrument
    store(audit["calibration"](),"calibration")
    store(pd.DataFrame(calls,columns=["rs","re","pairs","maximum"]),"calibration_max")
    ident=pd.read_table(study/"results/identity.tsv")
    early=ident[(ident.where=="reg") & ident.variant.isin(audit["LAB_VARIANTS"])]
    print("Failed filter, records",len(early))
    print("Corrected filter, records",len(ident[(ident["where"]=="reg")&ident.variant.isin(audit["LAB_VARIANTS"])]))
    (out/"results").mkdir()
    code=(study/"verify/readcount_identity.py").read_text()
    code=code.replace("os.path.dirname(os.path.abspath(__file__))","destination")
    assert " & libs.public_name.str.contains(geno_word)" in code
    code=code.replace(" & libs.public_name.str.contains(geno_word)","")
    exec(compile(code,"first_readcount_attempt","exec"),dict(__name__="__main__",destination=str(out)))
else:
    counts=pd.read_table(study/"verify/results/readcount_identity.tsv")
    sampled=[]
    for s in audit["read_sheet"](mark):
        sid=s["SampleID"]
        sub,n_all,n_auto=audit["load_peaks"](s["Peaks"],mark+sid)
        sampled.append(sub.assign(mark=mark,sid=sid,line=sub.index,n_all=n_all,n_auto=n_auto))
        regions,n=review["read_peaks"](s["Peaks"])
        assert len(regions)==n_auto and n==n_all
        run=counts.loc[(counts["mark"]==mark)&(counts.sid==sid),"count_assigned_run"].item()
        print(sid,run,n_auto,flush=True)
        lib=review["Lib"](review["FRAG"][mark]+"/"+run+".parquet")
        rows=[]
        extra=(mark,sid) in {("H2AK119ub","P51ctrl1"),("H3K27ac","P60ctrl1"),("H3K27me3","P60mut2")}
        for c in range(1,20):
            part=regions[regions.c==c].copy()
            if not len(part): continue
            first,end=lib.bounds[c]
            start=lib.left[first:end]
            span=lib.span[first:end]
            mapq=lib.mapq[first:end]
            for q in ([0,1,2,10,30] if extra else [0,30]):
                keep=mapq>=q
                left=start[keep]
                right=left+span[keep]
                part[f"q{q}"]=review["point_max"](np.sort(left),np.sort(right),part.rs.to_numpy(),part.re.to_numpy())
            rows.append(part)
        store(pd.concat(rows,ignore_index=True),run)
        del lib
    store(pd.concat(sampled,ignore_index=True),"sampled")
print("All files written in",out)
