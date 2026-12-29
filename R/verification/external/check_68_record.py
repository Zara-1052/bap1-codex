"""Run python3 -B verification/external/check_68_record.py from research/R.
Audit the historical inventory without executing the original launch scripts.
Use the numerical tests for scientific agreement, not digest equality between
different formats. All statements about presence refer to the current tree.
"""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import re
import os
import tarfile

tree = Path.cwd().parent
original = tree / "investigations/nanopore"
work = Path(os.getenv("BAP1_WORK","/data2/codex/work"))
dest = Path("verification/external")
def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def read(name):
    with (original/"provenance"/(name+".tsv")).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def save(name,rows):
    with (dest/("68_"+name+".tsv")).open("w") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

# The tarball contains both direct entry points and dependencies. The
# log records matter for distinguishing restored versions from one another.
ledger=[]
for release,root in (("code",tree),("work",work),("outputs",original)):
    for row in read(release):
        path=root/row["path"]
        exists=path.is_file()
        sha=digest(path) if exists else ""
        size=path.stat().st_size if exists else None
        ledger.append(dict(collection=release,path=row["path"],sha256=sha,bytes=size,
                 source=row.get("generated_by",""),found=exists,
                 matches=exists and int(row["bytes"])==size and row["sha256"]==sha))

with tarfile.open(original/"provenance/code.tar.gz") as archive:
    files={m.name:m for m in archive if m.isfile()}
    assert set(files)=={r["path"] for r in read("code")}
    for key,member in files.items():
        assert archive.extractfile(member).read()==(tree/key).read_bytes(),key

# Record each original attempt, including known stops. Parse logs
# directly and compare status, command and maximum resident set size.
attempts=[]
for row in read("runs"):
    log=original/"logs"/row["log"]
    body=log.read_text()
    cmd=re.search(r"^Command: (.+)$",body,re.M).group(1).strip()
    status=int(re.search(r"Exit status: ([0-9]+)",body).group(1))
    rss=int(re.search(r"Maximum resident set size \(kbytes\): ([0-9]+)",body).group(1))
    src=original/row["source"]
    matches=(digest(log)==row["sha256"] and body.splitlines()[0]==row["started"] and
        status==int(row["status"]) and rss==int(row["max_kib"]) and cmd==row["command"])
    attempts.append(dict(log=row["log"],started=row["started"],source=row["source"],
                     version=digest(src),status=status,max_kib=rss,matches=matches))
save("sources",ledger)
save("attempts",attempts)
print(Counter((row["collection"],row["matches"]) for row in ledger))
print(Counter((row["status"],row["matches"]) for row in attempts))
for row in ledger+attempts:
    if not row["matches"]: print("Mismatch",row)

# Connect each original table or array to the corresponding artifact.
# Historical bytes, storage format and compressed file sizes are distinct
# from scientific values. The old NPZ matrices are stored as RDS objects.
chapters=sorted(Path(".").glob("68_*"))
files=[f for d in chapters for sub in ("tables","figures") for f in (d/sub).glob("*") if f.is_file()]
files.extend(Path("54_enzyme_controls/tables").glob("*.tsv*"))
linked=[]
for sub in ("results","figures"):
    for src in sorted((original/sub).iterdir()):
        if not src.is_file(): continue
        name=src.name
        expected=(src.stem+".rds" if src.suffix==".npz" else name)
        method="matching name"
        if name in ("age_sites.tsv","extended_file.tsv"):
            expected="age_sites.rds" if name=="age_sites.tsv" else "outer.rds"
            method="verify digest and compare arrays"
        candidates=[path for path in files if path.name==expected and
              (sub!="figures" or path.parent.name==sub)]
        if src.suffix==".npz": method="numerical array comparison"
        if name.endswith("_moments.tsv"):
            candidates=[Path("68_amount/moments")/name.split("_")[0]]
            method="chromosome index and products"
        if name.endswith("_figure.tsv"): method="all figure source measurements"
        if name.endswith((".png",".pdf")): method="R rendering with scale and group inspection"
        assert len(candidates)==1 and candidates[0].exists(),(name,candidates)
        linked.append(dict(source=str(src.relative_to(tree)),version=digest(src),output=str(candidates[0]),
                           relationship=method))
save("release_map",linked)
print("Historical tables, arrays and rendered figures",len(linked))
# The original markdown and logs may also include subsequent edits.
# Record discrepancies before failing. This test compares dated inventory,
# never changes a source file or repairs a digest.
assert all(row["matches"] for row in attempts)
assert all(row["matches"] for row in ledger)
