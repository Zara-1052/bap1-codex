"""Run with astra Python -B verification/core/reading_paths.py from research/R.
Check the paths a reader can follow. No program from the archive is executed.
First run file_calls.R and refresh coverage.tsv after changing any R section.
"""
from pathlib import Path
from collections import defaultdict, Counter
from functools import lru_cache
from urllib.parse import unquote
import os, re, csv, hashlib
from pypdf import PdfReader

base = Path.cwd()
report = Path("verification")
def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
def save(name,fields,rows):
    with (report/name).open("w") as stream:
        writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)
def local(path):
    return Path(os.path.normpath(path))
def in_tree(path):
    return not path.is_absolute() and not path.as_posix().startswith("../../")

# The assignment is copied verbatim. Past handoffs preserve paths that
# were relative to the project root before each was moved into history.
# Earlier verification drafts in iterations carry their original paths,
# relative to the study, and are preserved as evidence of prior checks.
docs=sorted(p for p in Path(".").rglob("*.md")
    if p.parts[:2] not in [("documentation","history"),("documentation","assignment")]
    and "iterations" not in p.parts)
@lru_cache(maxsize=None)
def content(path):
    return path.read_text(encoding="utf-8")
@lru_cache(maxsize=None)
def headings(path):
    return {re.sub(r"[^\w -]","",line.lower()).strip().replace(" ","-")
           for line in content(path).splitlines() if line.startswith("#")}
@lru_cache(maxsize=None)
def verify(path,fragment):
    if not in_tree(path): return "outside"
    if not path.exists(): return "missing"
    if not fragment: return "path"
    if re.fullmatch(r"L\d+",fragment):
        if 1<=int(fragment[1:])<=len(content(path).splitlines()): return "line"
    if path.suffix==".md" and fragment in headings(path): return "heading"
    if path.suffix==".html" and re.search(r"""\bid=["']"""+re.escape(fragment)+r"""["']""",content(path)):
        return "HTML"
    if path.suffix==".pdf" and re.fullmatch(r"page=\d+",fragment):
        if 1<=int(fragment[5:])<=len(PdfReader(path).pages): return "PDF"
    return "fragment"

references=defaultdict(list)
neighbors=defaultdict(set)
results=Counter()
problems=[]
def link(origin,line,target,prefix):
    if "://" in target or target.startswith("mailto:"):return
    raw,_,fragment=unquote(target).partition("#")
    path=local(prefix/raw) if raw else origin
    kind=verify(path,fragment)
    results[kind]+=1
    if kind in ("missing","outside","fragment"):
        problems.append([origin,line,target,kind])
    references[path].append((origin,line))
    if path.suffix==".md":neighbors[origin].add(path)

for guide in docs:
    for n,line in enumerate(content(guide).splitlines(),1):
        for target in re.findall(r"\]\(([^()]+)\)",line):
            link(guide,n,target,guide.parent)
print("Current Markdown documents",len(docs),"local targets",sum(results.values()),dict(results))
known={Path("README.md")}
stack=list(known)
while stack:
    for k in neighbors[stack.pop()]:
        if k not in known:
            known.add(k)
            stack.append(k)
print("Project documents reachable through local Markdown",len(known.intersection(docs)))
elsewhere=[str(p) for p in docs if p not in known]
if elsewhere:print("Other documents",len(elsewhere),elsewhere)

# Check every ledger target and any heading fragments from the map.
# A guide must point to the section independently of the ledger.
ledger=read(report/"coverage.tsv")
sections=defaultdict(list)
for i,row in enumerate(ledger,2):
    sections[Path(row["section"])].append((i,row["source"]))
    for field in ["source","section","output","evidence"]:
        link(report/"coverage.tsv",i,row[field],Path(".." if field=="source" else "."))
print("Ledger links",4*len(ledger))
all_imports=read(report/"core/imports.tsv")
imports=Counter(Path(r["script"]) for r in all_imports)
imported=Counter(Path(r["path"]) for r in all_imports)
for r in all_imports:
    origin,path=Path(r["script"]),Path(r["path"])
    if not path.is_file() or not origin.is_file() or not in_tree(path):
        problems.append([origin,r["line"],path,"import"])

# A helper may be a check only. Count literal imports from verification
# scripts too, without requiring a new chapter for a format reader.
check_imports=Counter()
for p in report.rglob("*.R"):
    if "iterations" in p.parts:continue
    for alias in re.findall(r"""\bsource\(\s*["']([^"']+)["']""",p.read_text(errors="replace")):
        check_imports[Path(alias)]+=1

matched=read(report/"consumers.tsv")
consumers=defaultdict(set)
for row in matched:
    writer,reader,path=[Path(row[k]) for k in ("writer","reader","path")]
    if not all(f.is_file() and in_tree(f) for f in (writer,reader,path)):
        problems.append([writer,row["write_line"],path,"consumers"])
    consumers[writer].add(reader)

scripts=sorted([*Path(".").glob("[0-9][0-9]_*/**/*.R"),*Path("shared").glob("*.R")])
index=[]
helpers=[]
for p in scripts:
    code=p.read_bytes()
    sha=hashlib.sha256(code).hexdigest()
    entries=sections[p]
    numbered=p.name.startswith("section_")
    if not numbered:
        helpers.append([p,sha,len(entries),imported[p],check_imports[p],imports[p]])
        if not entries and not imported[p] and not check_imports[p]:
            problems.append([p,"","","no referring script"])
        continue
    guides=[(g,n) for g,n in references[p] if g.suffix==".md" and g in docs]
    # Prefer the guide nearest the calculation, then the section number.
    guides.sort(key=lambda pair:(pair[0] not in known,pair[0].parts[0]!=p.parts[0],
        pair[0].name!="README.md",str(pair[0]),pair[1]))
    header=code.decode().splitlines()[:25]
    command=next((i for i,s in enumerate(header,1) if "Rscript "+str(p) in s),0)
    if not entries:problems.append([p,"","","no registered role"])
    if not command:problems.append([p,"","","command absent from header"])
    if not guides:problems.append([p,"","","not in guide"])
    guide,line=guides[0] if guides else ("","")
    index.append([p,sha,guide,line,guide in known,command,len(set(s[1] for s in entries)),len(entries),
                  ",".join(str(s[0]) for s in entries),imports[p],len(consumers[p])])
save("sections.tsv","section sha256 guide guide_line reachable command_line sources roles ledger_rows direct_imports readers_by_path",index)
save("core/helpers.tsv","file sha256 roles imports_from_studies imports_from_checks direct_imports",helpers)
save("core/reading_errors.tsv","origin line item issue",problems)
print("Numbered sections",len(index),"with reachable guide",sum(row[4] for row in index))
print("Helpers",len(helpers),"study imports",len(all_imports),"direct data file links",len(matched))
print("Unresolved",len(problems),problems[:18])
if problems: raise ValueError("Inspect verification/core/reading_errors.tsv")
