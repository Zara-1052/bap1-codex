# From research/R after 94q23 and historical/94q23b
# python -B -u verification/contacts/check_history.py
# Read every earlier Git object as text. Never execute the archived code.
import ast
from collections import Counter
import csv
from difflib import SequenceMatcher
from hashlib import sha256
from pathlib import Path
import os
import re
import subprocess
import sys

root=Path("..")
here=Path("verification/contacts")
draft=Path("94_claims/historical")
print(sys.version)
def table(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
def output(name,rows):
    with (here/name).open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
def read_object(name):
    args=["git","--no-pager","--no-optional-locks","-C","..","cat-file","blob",name]
    return subprocess.check_output(args,env={**os.environ,"GIT_NO_LAZY_FETCH":"1"})

# 1. Check both directions of the program map. Capture every line edit
# including imports, destinations, command arguments and comments.
scope=("investigations/gene_contacts/","investigations/contacts/","investigations/nuclear/",
       "paper/record.py","reviews/opus_audit/align_filters/","reviews/opus_audit/final_factcheck/",
       "reviews/opus_audit/hic_outside_note/")
programs={x["object"]:x for x in table(Path("verification/core/history/program_history.tsv"))
          if x["example_path"].startswith(scope) and not x["same_bytes_now"]}
reviews=table(here/"history_review.tsv")
assert len(programs)==len(reviews)==len(set(x["object"] for x in reviews))
assert set(programs)==set(x["object"] for x in reviews)
changes=[]
versions=[]
for row in reviews:
    obj=row["object"]
    entry=programs[obj]
    name=row["source"]
    assert re.fullmatch("[a-f0-9]{40}",obj) and name==entry["example_path"]
    previous=read_object(obj)
    present=(root/name).read_bytes()
    assert sha256(previous).hexdigest()==entry["sha256"] and len(previous)==int(entry["bytes"])
    assert previous!=present and row["difference"] and row["status"]
    assert Path(row["section"]).is_file()
    before=previous.decode().splitlines(keepends=True)
    after=present.decode().splitlines(keepends=True)
    deleted=inserted=0
    reconstructed=[]
    for operation,i,j,k,l in SequenceMatcher(None,before,after,autojunk=False).get_opcodes():
        if operation=="equal":
            reconstructed+=before[i:j]
            continue
        deleted+=j-i
        inserted+=l-k
        reconstructed+=after[k:l]
        for label,start,lines in (("earlier",i,before[i:j]),("current",k,after[k:l])):
            for line,text in enumerate(lines,start+1):
                changes.append(dict(object=obj,source=name,edition=label,line=line,text=text.rstrip("\n")))
    assert "".join(reconstructed).encode()==present
    versions.append(dict(object=obj,source=name,archived=entry["sha256"],
                         current=sha256(present).hexdigest(),removed=deleted,inserted=inserted,
                         log_mentions=entry["logs"]))
    print(name,deleted,inserted)
output("history_versions.tsv",versions)
output("history_differences.tsv",changes)

# 2. Decode the earlier list independently, comparing all seven fields
# with the R extraction. Only text, names and string joins are admitted.
source=read_object("e2545b11eae5e39e0793f1b9e5f00335b5c53788")
tree=ast.parse(source)
labels={s.targets[0].id:s.value.value for s in tree.body
        if isinstance(s,ast.Assign) and isinstance(s.value,ast.Constant)}
def decode(v):
    if isinstance(v,ast.Name):
        return labels[v.id]
    if isinstance(v,ast.Constant) and isinstance(v.value,str):
        return v.value
    assert isinstance(v,ast.BinOp) and isinstance(v.op,ast.Add)
    return decode(v.left)+decode(v.right)
records=next(s.value.elts for s in tree.body if isinstance(s,ast.Assign) and s.targets[0].id=="ISSUES")
assert all(isinstance(v,ast.Call) and v.func.id=="dict" and not v.args for v in records)
earlier=[{k.arg:decode(k.value) for k in v.keywords} for v in records]
assert earlier==table(draft/"issues.tsv") and len(earlier)==67
first={x["id"]:x for x in earlier}
released=table(root/"reviews/opus_audit/final_factcheck/issues.tsv")
both={x["id"]:x for x in released}
added=[x for x in released if x["id"] not in first]
assert len(released)==70 and set(first)<=set(both)
assert added==table(draft/"additions.tsv") and {r["id"] for r in added}=={"R32","R33","S36"}
changed=[dict(id=i,field=k,earlier=a[k],released=both[i][k]) for i,a in first.items()
         for k in a if a[k]!=both[i][k]]
ordered=lambda data:sorted(data,key=lambda x:(x["id"],x["field"]))
assert ordered(changed)==ordered(table(draft/"changed_fields.tsv"))
altered={x["id"] for x in changed}
assert altered=={"R05","R25","S04","S26","S33"} and len(changed)==9
assert table(draft/"retained.tsv")==[dict(id=i,stage="reworded" if i in altered else "unchanged") for i in first]

# 3. Count the literal quotes in the two original versions independently.
revisions=[r.split() for r in (root/".git/filter-repo/commit-map").read_text().splitlines()]
documents={}
observed=table(draft/"quote_counts.tsv")
seen=set()
outcomes=[]
claim_map={r["id"]:r for r in table(here/"94q47_claims.tsv")}
for item in observed:
    version=item["version"]
    filename=item["file"]
    what=item["list"]
    code=item["id"]
    key=(version,what,code)
    assert key not in seen
    seen.add(key)
    assert version in ("f29e5be","f162843") and what in ("earlier","released")
    claim=(first if what=="earlier" else both)[code]
    assert item["quote"]==claim["quote"] and filename==claim["file"]
    if (version,filename) not in documents:
        only,=[x[1] for x in revisions if x[0].startswith(version)]
        documents[version,filename]=read_object(only+":"+filename).decode()
    n=documents[version,filename].count(claim["quote"])
    assert n==int(item["matches"])
    assert n==int(key!=("f29e5be","released","R25"))
    link=claim_map[code]
    assert Path(link["measurement"]).is_file() and Path(link["comparison"]).is_file()
    outcomes.append(dict(version=version,edition=what,id=code,occurrences=n,
                         amended=code in altered,added=code not in first,
                         evidence=link["comparison"]))
assert len(seen)==274
output("94q23b.tsv",outcomes)
for row in reviews:
    assert Path(row["evidence"]).is_file(), row
print("All",len(reviews),"earlier versions and",len(changes),"changed lines accounted for.")
print("Both review lists, all seven fields, nine revisions and three additions agree.")
print("Quote counts",Counter((r["version"],r["edition"],r["occurrences"]) for r in outcomes))
