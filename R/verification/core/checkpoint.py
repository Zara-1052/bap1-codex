# From research/R with python3 -B. This check measures file-level
# traceability only. Coverage of all scientific roles requires a
# separate reading of the source, including other roles in mapped files.
from pathlib import Path
import csv, re, hashlib, collections, urllib.parse, sys
base=Path.cwd()
stamp=sys.argv[1]
assert re.fullmatch("[0-9]{8}[a-z]?",stamp)
folder=base/"verification"
def read(f):
    with (folder/f).open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))
def output(name,cols,rows):
    name=folder/"core"/(name+"_"+stamp+".tsv")
    with name.open("x") as stream:
        w=csv.writer(stream,delimiter="\t",lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)
source=read("source_inventory.tsv")
reference={r["source"]:r["sha256"] for r in read("reference_files.tsv")}
roles=read("coverage.tsv")
# A program may have multiple roles, even within a single study. Check
# every field and the number of copies, including the last rows submitted
# independently by each study. Source digests are checked below.
columns=[k for k in roles[0] if k!="version"]
def record(r):
    return tuple(r[k].removeprefix("../") if k=="source" else r[k] for k in columns)
local=collections.Counter()
for path in sorted(folder.glob("*/coverage.tsv")):
    records=read(path)
    print(path.parent.name, len(records), "study records")
    local.update(record(r) for r in records)
central=collections.Counter(record(r) for r in roles if r["status"]!="pending")
for name, delta in (("missing",local-central),("extra",central-local)):
    print("Central table",name,sum(delta.values()),"first",next(iter(delta),None))
    if delta:
        raise ValueError("Check study rows against verification/coverage.tsv")
lookup=collections.defaultdict(list)
bad=[]
for i,row in enumerate(roles,2):
    path=row["source"]
    lookup[path].append(row)
    if not row["version"] or row["version"]!=reference.get(path):
        bad.append((i,path,"version",row["version"]))
    if row["status"]=="pending":continue
    for field in ["section","output","evidence"]:
        item=row[field]
        # Only literal local paths can be resolved automatically.
        # Multiple-path and descriptive cells remain for manual review.
        if "/" not in item or re.search(r"[ *?,{};|]",item): continue
        x=item.split("#")[0]
        if not Path(x).exists():bad.append((i,path,field,item))
programs=set(r["source"] for r in source)
assert not programs.difference(lookup)
groups=collections.defaultdict(list)
for row in source:
    path=row["source"]
    p=Path("..")/path
    if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=row["sha256"]:
        bad.append((0,path,"program bytes",row["sha256"]))
    parts=path.split("/")
    prefix="/".join(parts[:2]) if parts[0] in ["reviews","investigations","synthesis"] else parts[0]
    records=lookup[path]
    groups[prefix].append((int(row["lines"]),all(r["status"]=="pending" for r in records),
                            any(r["status"]=="partial" for r in records)))
summary=[]
for name,rows in sorted(groups.items()):
    n=sum(t[1] for t in rows)
    summary.append([name,len(rows),len(rows)-n,n,sum(t[0] for t in rows),
                    sum(t[0] for t in rows if t[1]),sum(t[2] for t in rows)])
output("pause",["source_group","programs","with_roles","pending","lines_all","lines_pending","with_partial_role"],summary)
output("path_review",["ledger_row","source","field","entry"],bad)
print("Source programs",len(programs),"represented",sum(r[2] for r in summary),"pending",sum(r[3] for r in summary))
print("Roles",len(roles),"partial",sum(r["status"]=="partial" for r in roles),"additional named sources",len(lookup)-len(programs))
print("Unresolved literal references",len(bad),"first five",bad[:5])
broken=[]
tested=0
dirs=sorted(d for d in Path(".").iterdir() if d.is_dir() and re.match("^[0-9]",d.name))
guides=[Path("README.md"),Path("HANDOFF.md"),Path("verification/README.md"),Path("documentation/execution.md")]
guides.extend(p for p in Path("verification").glob("*/README.md"))
for d in dirs:guides.extend(d.rglob("*.md"))
for guide in guides:
    for link in re.findall(r'\]\(([^()]+)\)',guide.read_text()):
        target=urllib.parse.unquote(link.split("#")[0])
        if "://" in target or not target or target.startswith("mailto:"):continue
        tested+=1
        if not (guide.parent/target).exists():broken.append((guide,link))
output("links_review",["guide","link"],broken)
print("Guide files",len(guides),"checked locations",tested,"unresolved",len(broken),broken[:4])
print("Numbered chapters",len(dirs),"unlinked from root",[str(d) for d in dirs if d.name+"/" not in Path("README.md").read_text()])
print("Symlinks",len([p for p in base.rglob("*") if p.is_symlink()]))
if bad or broken:
    raise ValueError("Review unresolved paths and source versions")
