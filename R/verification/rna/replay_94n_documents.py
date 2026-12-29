"""Astra python -B verification/rna/replay_94n_documents.py from research/R.
Read only the historical logs and locally available article XML. Re-evaluate
the historical text readers and citation formatter without a network client.
BAP1_SCALE_XML and BAP1_SCALE_XML_RESULT may name a supplementary local replay.
"""
from pathlib import Path
from collections import Counter
import ast, contextlib, csv, hashlib, html, io, json, os, re, sys
root=Path.cwd()
unit=root.parent/"reviews/opus_audit/norm_literature"
primary=unit/"logs"
later=unit/"verify/logs"
src=root/"94_scale_review/sources"
out=root/"verification/rna"
ext=Path(os.environ.get("BAP1_SCALE_XML_RESULT",src))
extra=os.environ.get("BAP1_SCALE_XML","")
tag=os.environ.get("SCALE_TEXT_CHECK","extra" if extra else "main")
report=out/f"94n13_17_{tag}.tsv"
assert not report.exists(), "Use a fresh SCALE_TEXT_CHECK name"
work=Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
archives=[work/"downloads/literature",work/"retained/polycomb/downloads/literature"]
if extra: archives.append(Path(extra))
def rows(file,folder=src,**kwargs):
    with (folder/file).open(newline="") as f:
        return list(csv.DictReader(f,delimiter="\t",**kwargs))
def lines(file,folder=primary):
    return (folder/file).read_text().split("\n")[:-1]
def digest(s): return hashlib.sha256(s.encode()).hexdigest()
def clean(x): return "" if x in ["NA",None,"None"] else x
results=[]
def compare(label,got,reference):
    got=list(got)
    reference=list(reference)
    mismatches=[i for i,(a,b) in enumerate(zip(got,reference)) if a!=b]
    n=len(mismatches)+abs(len(got)-len(reference))
    example=mismatches[0] if mismatches else None
    results.append(dict(section=label,entries=len(reference),observed=len(got),
                        differences=n,first=example+1 if example is not None else None))
    if n:
        print(label,len(got),len(reference),n)
        if example is not None:print("First difference",example+1,str(got[example])[:150],str(reference[example])[:150])
registry=rows("references.tsv",unit,quoting=csv.QUOTE_NONE)
index={row["id"]:row for row in registry}
ids={clean(row[k]).lower():row["id"] for row in registry for k in ["pmid","pmcid","doi"] if clean(row[k])}
def identify(keys):
    candidates={ids[k.lower()] for k in keys if k.lower() in ids}
    assert len(candidates)<=1
    return next(iter(candidates),"NA")
# Check every occurrence and duplicate reference. No result means an
# empty page, not the absence of a paper outside the retrieved page.
q=[];hits=[]
for f in sorted(primary.glob("epmc_search*.log")):
    for i,s in enumerate(lines(f.name),start=1):
        if s.startswith("## Q: "):
            query,n=(s[6:].split(" | hits: ")+["NA"])[:2]
            q.append([f.name,i,query,n,0])
        elif "\t" in s:
            record=s.split("\t")
            assert len(record) in (6,8)
            q[-1][-1]+=1
            hits.append((f.name,i,q[-1][1],q[-1][-1],*record[:4],identify(record[:3]),digest(s)))
compare("all query pages",[(x["file"],int(x["line"]),x["query"],x["hits"],int(x["shown"])) for x in rows("queries.tsv")],
        [tuple(z) for z in q])
compare("ordered candidates",[(x["file"],int(x["line"]),int(x["query_line"]),int(x["order"]),x["pmid"],x["pmcid"],
              x["doi"],x["year"],x["ref"],x["line_sha256"]) for x in rows("screened.tsv")],hits)
abstracts=[]
for f in primary.glob("epmc_abstract*.log"):
    record=lines(f.name)
    for i,s in enumerate(record):
        if " OA=" in s:
            meta=s.split(" ")
            abstracts.append((f.name,i+1,*meta[:4],meta[-1][3:],identify(meta[:3]),digest(record[i+2]),
                              digest(record[i+3].removeprefix("ABSTRACT: "))))
compare("abstract fragments",sorted((x["file"],int(x["line"]),x["pmid"],x["pmcid"],x["doi"],x["year"],x["open"],
       x["ref"],x["title_sha256"],x["abstract_sha256"]) for x in rows("abstracts.tsv")),sorted(abstracts))
web=lines("websearch.md")
compare("web search receipts",[(r["query"],r["summary_sha256"]) for r in rows("web_queries.tsv")],
         [(s.split(chr(96))[1],digest(web[i+1])) for i,s in enumerate(web) if re.match(r"\d+\. ",s)])
identity=rows("reference_identity.tsv")
fields=["id","pmid","pmcid","doi","year","type","access_tier"]
compare("ledger rows",[[clean(r[k]) for k in fields] for r in identity],[[clean(r[k]) for k in fields] for r in registry])
tiers=lines("references_count.log",later)
assert int(tiers[0])==len(registry)
for i,(column,key,name) in enumerate([("access_tier","tier","reading_tiers"),("year","year","year_counts")],1):
    original=ast.literal_eval(tiers[i])
    assert Counter(row[column] for row in registry)==original
    compare(name,sorted((r[key],int(r["Freq"])) for r in rows(name+".tsv")),sorted(original.items()))
expected=[]
for r in registry:
    for file in r["evidence_log"].split("; "):
        b=(unit/file).read_bytes()
        expected.append((r["id"],file,len(b),hashlib.sha256(b).hexdigest()))
compare("linked file receipts",[(r["id"],r["file"],int(r["bytes"]),r["sha256"]) for r in rows("receipt_links.tsv")],expected)
# Decode the original literal assignments without executing the updater.
script=unit/"code/fix_references.py"
updates=next(ast.literal_eval(n.value) for n in ast.parse(script.read_text()).body if
             isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="upd" for t in n.targets))
edited=rows("edited_fields.tsv")
compare("explicit metadata revisions",sorted((r["id"],r["field"],r["proposed"],r["present"]) for r in edited),
       sorted((sid,k,v,index[sid][k]) for sid,changes in updates.items() for k,v in changes.items()))
changes=[f"{r['id']} {r['field']} -> {r['proposed'][:100]}" for r in edited]
compare("revision receipts",sorted(changes),sorted(s for s in lines("fix_references.log") if " -> " in s))
citations=rows("formatted_citations.tsv")
compare("PMID summary",[(r["pmid"],r["prefix"],r["decoded"],r["matches"]) for r in citations],
        [(s.split(" -> ")[0],s.split(" -> ")[1],html.unescape(s.split(" -> ")[1]),"TRUE")
         for s in lines("fill_citations.log") if " -> " in s])
# Use the historical formatter statements only. No request code runs.
formatter=(unit/"code/fill_citations.py").read_text()
body=formatter[formatter.index("    ji = "):formatter.index("    if rec.get(")]
import textwrap
assert "open(" not in body and "urllib" not in body
replayed=[];new=[]
for x in citations:
    if x["json"]=="NA":continue
    rec=json.loads(Path(x["json"]).read_text())
    r={}
    exec(textwrap.dedent(body),{"rec":rec,"r":r})
    replayed.append((rec["pmid"],html.unescape(r["citation"]),r["year"]))
    new.append((x["pmid"],x["formatted"],index[x["id"]]["year"]))
compare("full preserved core records",new,replayed)
dates={}
for s in lines("fetch_pmc.log",later):
    if "\t" not in s: continue
    name,channel,*info=s.split("\t")
    dates.setdefault(name,{})[channel]=info
record=[]
for sid,v in dates.items():
    cross,pm=v["crossref"],v["epmc"]
    assert cross[0].lower()==pm[1].lower()
    record.append((sid,cross[0],pm[0],clean(pm[-1]),cross[-1],pm[2],str(int(cross[-1])!=int(pm[2])).upper()))
compare("print and publication dates",
        sorted((r["id"],r["doi"],r["pmid"],clean(r["pmcid"]),r["print_first"],r["epmc"],r["year_differs"])
        for r in rows("publisher_dates.tsv")),sorted(record))
expected=[]
for i,s in enumerate(lines("fetch_fulltext_ncbi.log"),start=1):
    if not s.startswith("PMC"):continue
    pcm,ok,n,unit_name,body=s.split(" ",4)
    expected.append((i,pcm,n,str(body=="BODY").upper(),ids[pcm.lower()]))
compare("NCBI body receipts",[(int(r["line"]),r["pmcid"],r["characters"],r["body"],r["id"])
                              for r in rows("article_receipts.tsv")],expected)
expected=[]
for f in sorted(primary.glob("claims_*.log"))+[primary/"web_sources_grep.log"]:
    for i,s in enumerate(lines(f.name),start=1):
        if s.startswith("### "):head=i
        elif s.strip() and not s.startswith("#"):
            expected.append((f.name,i,head,digest(s.removeprefix("  > "))))
compare("primary and web snippets",sorted((r["file"],int(r["line"]),int(r["heading"]),r["sha256"])
     for r in rows("passages.tsv")),sorted(expected))
expected=[];contexts=[]
for f in later.glob("grep_*.log"):
    l=lines(f.name,later)
    for i,s in enumerate(l):
        if s.startswith("## "): doc=s.split()[1]
        elif s.startswith("### /"):
            pattern,n=re.search(r"^### /(.*)/ : (\d+) match",s).groups()
            expected.append((f.name,i+1,doc,pattern,int(n),min(6,int(n))))
            for k in range(1,min(6,int(n))+1):
                contexts.append((f.name,i+1,k,digest(l[i+k])))
compare("independent search counts",sorted((r["file"],int(r["line"]),r["document"],r["pattern"],int(r["hits"]),
       int(r["displayed"])) for r in rows("expression_counts.tsv")),sorted(expected))
compare("independent contexts",sorted((r["file"],int(r["query"]),int(r["rank"]),r["display_sha256"])
                                     for r in rows("expression_contexts.tsv")),sorted(contexts))
levels=Counter(r["level"] for r in rows("independent_access.tsv"))
assert levels=={"primary only":30,"text":20,"metadata":4}
preprints=lines("preprint_metadata.log",later)
versions={s.split()[0]:s.split()[1:] for s in preprints if re.match(r"^\w+_v\d+ \d+ \d+$",s)}
compare("five preprint versions",sorted((r["document"],r["response"],r["bytes"]) for r in rows("versions.tsv")),
        sorted((k,*v) for k,v in versions.items()))
refs=[s for s in lines("grep_preprints.log",later) if s.startswith("REF ")]
compare("preprint references",[(r["number"],r["doi"]) for r in rows("preprint_references.tsv")],
        [(s.split()[1][1:],s.split()[-2]) for s in refs])
# Repeat the original independent XML decoder on compatible local sources.
namespace={"__name__":"verification"}
helper=unit/"verify/code/grep_text.py"
exec(compile(helper.read_text(),str(helper),"exec"),namespace)
plain=namespace["plain"]
texts={}
evidence=[];source=[]
for r in rows("xml_check.tsv",ext):
    pm=r["pmcid"]
    found=[q/(pm+".xml") for q in archives if (q/(pm+".xml")).is_file()]
    if not found:
        assert r["available"]=="FALSE"
        continue
    f=found[0]
    xml=f.read_text(errors="replace")
    t=html.unescape(re.sub(r"\s+"," ",re.sub(r"<[^>]+>"," ",xml)))
    alt=plain(str(f))
    assert len(t)==int(r["characters"])
    texts[r["id"]]=(t,alt,f)
    evidence.append((r["id"],r["sha256"],r["text_sha256"],r["secondary_sha256"],int(r["observed_chars"])))
    source.append((r["id"],hashlib.sha256(f.read_bytes()).hexdigest(),digest(t),digest(alt),len(t)))
compare("XML decoded content",evidence,source)
printed=[];expected=[]
for p in rows("logged_sentences.tsv",ext):
    text=texts[p["id"]][0]
    sentences=[s.strip()[:600] for s in re.split(r"(?<=[.!?])\s+(?=[A-Z(])",text)]
    saved=lines(p["file"])[int(p["line"])-1].removeprefix("  > ")
    printed.append((p["id"],p["in_text"],int(p["matches"]),p["first_match"]))
    expected.append((p["id"],str(saved in text).upper(),sentences.count(saved),
                     str(sentences.index(saved)+1) if saved in sentences else "NA"))
compare("individual sentence occurrences",printed,expected)
positions=[];new=[];counts=[];displays=[]
for r in rows("repeated_queries.tsv",ext):
    sid=r["id"]; q=int(r["line"]); name=r["file"]; regex=r["pattern"]
    t,alt,file=texts[sid]
    hit=list(re.finditer(regex,alt,re.I))
    counts.append((sid,name,q,int(r["observed"]),int(r["hits"])))
    displays.append((sid,name,q,len(hit),len(hit)))
    positions.extend((sid,name,q,j+1,m.start()+1,m.end()-m.start()) for j,m in enumerate(hit))
    if hit:
        sys.argv=[str(helper),str(file),r["margin"],regex]
        capture=io.StringIO()
        with contextlib.redirect_stdout(capture): namespace["main"]()
        output=capture.getvalue().splitlines()[2:]
        assert output==lines(name,later)[q:q+len(output)]
    # Same secondary pattern, first reader's six-sentence display.
    helper_primary=unit/"code/grep_claims.py"
    p=helper_primary.read_text().replace("open(sys.argv[1]).read()","document")
    assert "open(" not in p
    sys.argv=[str(helper_primary),"in-memory",regex]
    capture=io.StringIO()
    with contextlib.redirect_stdout(capture): exec(compile(p,str(helper_primary),"exec"),{"document":t})
    new.extend((sid,name,q,digest(s.removeprefix("  > "))) for s in capture.getvalue().splitlines() if s.startswith("  > "))
compare("full query counts",counts,displays)
compare("all located character ranges",[(r["id"],r["file"],int(r["query"]),int(r["rank"]),int(r["start"]),
              int(r["characters"])) for r in rows("context_positions.tsv",ext)],positions)
compare("alternate six-sentence selections",[(r["id"],r["file"],int(r["query"]),r["display_sha256"])
                                              for r in rows("expression_sentences.tsv",ext)],new)
with report.open("w") as f:
    w=csv.DictWriter(f,list(results[0]),delimiter="\t",lineterminator="\n")
    w.writeheader()
    w.writerows(results)
print(len(texts),"XML records,",len(counts),"expressions,",len(positions),"hit ranges")
print(len(results),"checks,",sum(r["entries"] for r in results),"entries")
assert not any(r["differences"] for r in results)
