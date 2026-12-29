"""From research/R with Astra Python -B. Replay genome_scan.py on
its retained four-digit depth sums with four explicit checkpoints.
No stored calls or observed P values are passed to the classifier.
"""
from pathlib import Path
import sys
study=Path("../reviews/opus_audit/snp_blocks/verify")
target=Path("verification/rna/iterations/67_genome")
target.mkdir(exist_ok=False)
source=(study/"code/genome_scan.py").read_text()
prefix=source[:source.index("U = pd.read_parquet")]
load='''G=pd.read_table(W/"genome_window_calls.tsv.gz",usecols=["lib","chrom","mb","a","nn","nq"])
'''
body=source[source.index('G["r"] ='):]
body=body.replace('float_format="%.4g"','float_format="%.17g"')
body=body.replace('log("linked libraries','pd.DataFrame(rows).to_csv(out/"linked.tsv",sep="\\t",index=False)\nlog("linked libraries')
body=body.replace('an_gt = A.drop_duplicates','''A.to_csv(out/"measurements.tsv.gz",sep="\\t",index=False,float_format="%.17g")
tab.to_csv(out/"matrix.tsv.gz",sep="\\t")
an_gt = A.drop_duplicates''')
body=body.replace("cache = {}","cache = {}\nlabels_checked=[]\ncodes=[]")
body=body.replace("    res = []","    labels_checked.append(labels.copy())\n    res = []\n    coded=[]")
body=body.replace("        if m.sum() < 8",'''        counts=[int(v[m].sum()),int(m.sum()),int(v[c].sum()),int(c.sum())]
        coded.append(counts[0]+64*(counts[1]+64*(counts[2]+64*counts[3])) if min(counts[1],counts[3])>=8 else -1)
        if m.sum() < 8''')
body=body.replace("    return np.array(res)","    codes.append(coded)\n    return np.array(res)")
body+='''\nnp.savez_compressed(out/"draws.npz",calls=(np.asarray(labels_checked)=="mut"),tables=np.asarray(codes,dtype=np.int32),minp=mins)
'''
for version in ("historical","ratio"):
    out=target/version
    out.mkdir()
    sys.argv=["genome_scan.py",str(study/"results"),str(out)]
    text=prefix+load+body
    if version=="ratio":
        text=text.replace("(G.a / G.nn) / (0.5 * G.nq / G.nn)","2 * G.a / G.nq")
    print("Starting",version,flush=True)
    exec(compile(text,"genome_scan.py","exec"),dict(__name__="__main__"))
    print("Finished",version,flush=True)
