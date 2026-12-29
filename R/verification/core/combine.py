"""From research/R, run python3 -B verification/core/combine.py.
Combine the six plain study tables, attaching the hashes from the reference
inventory. The original files and the study tables are never modified.
A role is required for every inventoried program. Version-specific exceptions
are reported separately in history/resolve.py.
"""
from pathlib import Path
from collections import defaultdict, Counter
import csv
from io import StringIO
base=Path("verification")
def read(path):
    with (base/path).open(encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter="\t"))

files={r["source"]:r["sha256"] for r in read("reference_files.tsv")}
programs=read("source_inventory.tsv")
groups=defaultdict(list)
fields="source version responsibility question section output evidence status limits".split()
for name in ("core","contacts","rna","chromatin","dna","external"):
    records=read(name+"/coverage.tsv")
    for i,row in enumerate(records,2):
        if set(row)!=set(fields)-{"version"} or not all(row.values()):
            raise ValueError((name,i,"missing or unexpected field"))
        source=row["source"].removeprefix("../")
        if not source in files or len(files[source])!=64:
            raise ValueError((name,i,source,"unrecognized source or missing version"))
        row.update(source=source,version=files[source])
        groups[source].append(row)
    print(name,len(records))
rows=[]
for p in programs:
    source=p["source"]
    if p["sha256"]!=files[source] or source not in groups:
        raise ValueError((source,"check inventory or coverage"))
    rows.extend(groups.pop(source))
for more in groups.values():
    rows.extend(more)
assert all(row["status"]!="pending" for row in rows)
text=StringIO()
writer=csv.DictWriter(text,fieldnames=fields,delimiter="\t",lineterminator="\n")
writer.writeheader()
writer.writerows(rows)
result=text.getvalue()
prior=base/"coverage.tsv"
if not prior.exists() or prior.read_text()!=result:
    prior.write_text(result)
    print("Combined records written to",prior)
else:
    print("Combined records match",prior)
print(len(programs),"inventoried programs",len(groups),"additional sources",len(rows),"roles")
print(Counter(r["status"] for r in rows))
