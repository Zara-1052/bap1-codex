"""Read the local browser BigWigs independently at every base via pyBigWig.
Compare only the requested interval and print signal and support per bin.
Run using the astra Python interpreter from research/R.
"""
import hashlib, os, csv
from pathlib import Path
import pyBigWig
import numpy as np

root = Path(os.getenv("BAP1_REPOS","/data2/codex/repos"))
manifest = list(csv.DictReader(open("97_conference/tables/browser_files.tsv"), delimiter="\t"))
assert len(manifest)==20
out=Path("verification/external/iterations/97") / os.getenv("BAP1_BROWSER_CHECK","browser1")
out.mkdir(exist_ok=False,parents=True)
with (out/"bins.tsv").open("x") as f:
    rows=csv.writer(f,delimiter="\t",lineterminator="\n")
    rows.writerow(["track","bin","covered","denominator","level"])
    for i,x in enumerate(manifest,1):
        path=root/"sdsc"/x["source"].split("/sdsc/",1)[1]
        assert str(path)==x["path"]
        with path.open("rb") as h:
            assert hashlib.file_digest(h,"sha256").hexdigest()==x["sha256"]
        with pyBigWig.open(str(path)) as bw:
            # The underlying library expects 0-based half-open ranges.
            y=bw.values("chr10",108279999,109059999,numpy=True).astype(np.float64).reshape(1000,780)
        n=np.isfinite(y).sum(1)
        den=n if x["mark"] in ("5mC","5hmC") else np.full(len(n),780)
        value=np.nansum(y,axis=1)/np.maximum(1,den)
        for j in range(len(n)):
            rows.writerow([i,j+1,n[j],den[j],repr(float(value[j]))])
        print(i,path.name,int(n.sum()),float(value.min()),float(value.max()),flush=True)
