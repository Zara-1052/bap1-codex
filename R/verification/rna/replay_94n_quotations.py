"""Astra python -B verification/rna/replay_94n_quotations.py from research/R.
Read only source-specific review lines and logs. Check every reported location
and verify the two cases where the exact attributed wording was unavailable.
"""
from pathlib import Path
from collections import defaultdict, Counter
import csv, hashlib, re, unicodedata
records=Path("94_scale_review/sources")
study=Path("../reviews/opus_audit/norm_literature")
def read(name):
    with (records/(name+".tsv")).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
corpus=defaultdict(list)
def add(id,file,line,whole=False):
    lines=(study/file).read_text().split("\n")[:-1]
    if whole:
        if id=="EpiCypher_Ecoli_TDS":
            lines=lines[:next(i for i,t in enumerate(lines) if t.startswith("# CST "))]
        text=" ".join(lines)
    else:text=lines[int(line)-1]
    corpus[id].append((file,int(line),text))
for table,folder in [("passages","logs/"),("expression_contexts","verify/logs/")]:
    for row in read(table):
        add(row["id"],folder+row["file"],row["line"])
for row in read("abstracts"):
    if row["ref"]!="NA":add(row["ref"],"logs/"+row["file"],int(row["line"])+3)
for id in ["DiffBind_vignette","SNAP_CUTANA_guide","EpiCypher_Ecoli_TDS"]:
    file=next(r["file"] for r in read("receipt_links") if r["id"]==id)
    add(id,file,1,True)
def norm(s):
    s=unicodedata.normalize("NFKC",s).replace("\\DBA","DBA")
    s=re.sub("[’‘]","'",re.sub("[‐‑–—]","-",s)).replace("[s]","",1)
    s=re.sub(r"\[ *([0-9]+) *\]",r"[\1]",s)
    return re.sub(r"\s+"," ",s).lower()
def locate(text,q):
    if q in text:return "exact"
    if norm(q) in norm(text):return "typography"
    remaining=norm(text)
    for term in [norm(z.strip()) for z in q.split("…") if z.strip()]:
        if term not in remaining:return None
        remaining=remaining.split(term,1)[1]
    return "ellipsis"
expected=Counter((r["quote"],r["id"],r["file"],int(r["line"]),r["method"]) for r in read("quotation_locations"))
result=Counter()
categories=[]
for r in read("quotation_checks"):
    line=(study/r["source"]).read_text().splitlines()[int(r["line"])-1]
    q=re.findall(r'"([^"]+)"',line)[int(r["ordinal"])-1]
    assert hashlib.sha256(q.encode()).hexdigest()==r["sha256"]
    gallery=[]
    for file,i,text in corpus[r["id"]]:
        hit=locate(text,q)
        if hit:
            result[(r["quote"],r["id"],file,i,hit)]+=1
            gallery.append(hit)
    category=next((s for s in ["exact","typography","ellipsis"] if s in gallery),"unlocated")
    assert r["best"]==category and int(r["displays"])==len(gallery)
    categories.append((r["source"],category))
assert result==expected
a=(study/"verify/logs/grep_preprints.log").read_text().splitlines()
assert "very promiscuous binding" in a[98] and "very promiscuous binding" in a[106]
assert "without detected peaks" not in a[98] and "without detected peaks" in a[106]
assert "(without detected peaks)" not in a[106]
v=corpus["EpiCypher_Ecoli_TDS"][0][2]
assert "Fragmented DNA" in v and "digested and purified" not in v
target=Path("verification/rna/94n18.tsv")
with target.open("w") as stream:
    print("source","match","count",sep="\t",file=stream)
    for (doc,category),n in sorted(Counter(categories).items()):
        print(doc,category,n,sep="\t",file=stream)
print(len(categories),"phrases",sum(result.values()),"locations",Counter(status for _,status in categories))
