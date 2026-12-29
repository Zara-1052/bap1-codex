"""From research/R with astra Python -B. Read all ordinary source files
and compare to the initial inventory. Do not follow catalog links or
read the Git directory. Check only link presence for the two symlinks.
"""
from pathlib import Path
import os,csv,hashlib,collections
base=Path.cwd().parent
assert base.name=="research"
with Path("verification/reference_files.tsv").open() as f:
    rows=list(csv.DictReader(f,delimiter="\t"))
entries=set()
for folder,sub,files in os.walk(base,followlinks=False):
    current=Path(folder)
    sub[:]=sorted(d for d in sub if d!=".git" and (current/d)!=(base/"R"))
    for item in files:entries.add((current/item).relative_to(base).as_posix())
    for item in sub:
        if (current/item).is_symlink():entries.add((current/item).relative_to(base).as_posix())
named={r["source"] for r in rows}
assert len(named)==len(rows)
print("Recorded",len(named),"observed",len(entries),flush=True)
issues=[]
by_type=collections.Counter()
total=0
for path in sorted(entries-named):issues.append((path,"additional path"))
for row in rows:
    name=row["source"]
    p=base/name
    if name not in entries:
        issues.append((name,"not present"))
    elif row["kind"]=="symlink":
        if not p.is_symlink():issues.append((name,"lost symlink"))
        else:by_type["link at recorded path"]+=1
    else:
        if not p.is_file() or p.is_symlink() or p.stat().st_size!=int(row["bytes"]):
            issues.append((name,"type or size"))
            continue
        with p.open("rb") as f:key=hashlib.file_digest(f,"sha256").hexdigest()
        if key!=row["sha256"]:issues.append((name,"different SHA-256"))
        else:
            total+=p.stat().st_size
            by_type[row["kind"]]+=1
print("Matched",dict(by_type),total,"ordinary file bytes")
with Path("verification/core/original_changes.tsv").open("w") as f:
    writer=csv.writer(f,delimiter="\t",lineterminator="\n")
    writer.writerow(("source","issue"))
    writer.writerows(issues)
print("Differences",len(issues),issues[:8])
assert not issues
