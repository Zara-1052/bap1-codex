"""Audit text exports for integer64 storage mistakenly printed as doubles.
Run from research/R. Extreme probability values are expected in some columns.
"""
from pathlib import Path
from collections import Counter
import csv, re, gzip
from concurrent.futures import ThreadPoolExecutor

root=Path(".")
target=root/"verification/core/exponent_audit.tsv"
name=re.compile(r"\.(?:tsv|csv|txt|bed|tab)(?:\.bg?z|\.gz)?$")
files=sorted(p for p in root.rglob("*") if name.search(p.name) and p.is_file() and p!=target)
exponent=re.compile(rb"e-3(?:0[89]|1[0-9]|2[0-4])\b")

def scan(path):
    hits=Counter()
    first={}
    opener=gzip.open if path.suffix in (".gz",".bgz") else open
    sep=b"," if ".csv" in path.name else b"\t"
    try:
        with opener(path,"rb") as f:
            head=f.readline().rstrip().split(sep)
            line=1
            while True:
                data=f.read(1024*512)
                if not data:
                    break
                data+=f.readline()
                if b"e-3" in data or b"E-3" in data:
                    for match in exponent.finditer(data.lower()):
                        i=data.rfind(b"\n",0,match.start())+1
                        j=data.find(b"\n",match.end())
                        fields=data[i:j if j>=0 else None].split(sep)
                        index=data[i:match.start()].count(sep)
                        key=head[index].strip(b'"').decode(errors="replace") if index<len(head) else str(index+1)
                        value=fields[index].strip(b'"').decode(errors="replace")
                        hits[key]+=1
                        if key not in first:
                            first[key]=(line+1+data[:i].count(b"\n"),value[:70])
                line+=data.count(b"\n")
    except (OSError, EOFError) as exc:
        return [(str(path),"read failure",0,0,str(exc))]
    return [(str(path),k,n,*first[k]) for k,n in hits.items()]

with ThreadPoolExecutor(max_workers=3) as pool:
    rows=[r for data in pool.map(scan,files) for r in data]
with target.open("w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["file","column","cells","first_row","example"])
    w.writerows(rows)
print("Scanned",len(files),"files,",sum(p.stat().st_size for p in files),"bytes,",
      len(rows),"columns with exponent from -308 to -324 or read failures")
print(Counter(r[1] for r in rows))
assert all(row[1]!="read failure" for row in rows)
