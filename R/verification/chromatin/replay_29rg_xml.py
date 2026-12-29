# Only the local XML expression from epitope_text.py is tested. The
# original call stopped before any passages. No text is written here.
import csv, hashlib, os
from pathlib import Path
from xml.etree import ElementTree as ET

study = Path(os.environ.get("BAP1_WORK","/data2/codex/work")) / "retained/polycomb/downloads/literature"
expected = Path("../investigations/polycomb/results/epitope_records.tsv")
destination = Path("verification/chromatin/fields")
with expected.open() as f:
    records = list(csv.DictReader(f,delimiter="\t"))
blocks, articles = [], []
for entry in records:
    if entry["reading_copy"] != "PMC public full text":
        continue
    pmc = entry["pmcid"]
    f = study / f"{pmc}.xml"
    r = ET.parse(f)
    main = r.find(".//article-meta")
    title = "".join(main.find(".//article-title").itertext())
    doi = next(x.text for x in main.findall("article-id") if x.attrib.get("pub-id-type")=="doi")
    members = {}
    for kind, selector, length in [("paragraph", ".//body//p",370), ("table", ".//table",430)]:
        members[kind] = []
        for i, x in enumerate(r.findall(selector)):
            s = "".join(x.itertext())
            if kind=="paragraph":
                hit = "K36" in s and any(w in s for w in ["antibod","specific","K27","recognition"])
            else:
                hit = "K36" in s or "39255" in s
            members[kind].append(hit)
            blocks.append([pmc,kind,i,str(hit).upper(),len(s),len(s[:length]) if hit else 0])
    p, t = members.values()
    articles.append([pmc, hashlib.sha256(f.read_bytes()).hexdigest(),title,doi,len(p),sum(p),len(t),sum(t)])
for name, fields, rows in [
    ("xml_blocks","pmcid kind index match characters shown",blocks),
    ("xml_articles","pmcid sha256 article_title article_doi paragraphs matches tables table_matches",articles)]:
    with (destination / f"29rg_{name}.tsv").open("w") as f:
        writer = csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)
    print(name,len(rows))
