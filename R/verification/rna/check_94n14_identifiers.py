# From research/R with BAP1_SCALE_XML, SCALE_METADATA_OUT and the same
# local directories as check_94n14_metadata.R. Use the Astra interpreter.
# /data2/codex/work/environments/astra/bin/python -B verification/rna/check_94n14_identifiers.py
# Do not retrieve new material. Require exact membership and identifiers.
from pathlib import Path
from hashlib import sha256
from collections import Counter
from xml.etree import ElementTree
import csv
import os

root=Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
out=Path(os.environ.get("SCALE_METADATA_OUT","verification/rna"))
def read(name):
    with Path(name).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
locations={"standard":root/"downloads/literature","polycomb":root/"retained/polycomb/downloads/literature",
           "synthesis":root/"scratch/synthesis_mechanism/downloads/literature"}
if os.environ.get("BAP1_SCALE_XML"):
    locations["other"]=Path(os.environ["BAP1_SCALE_XML"])
article=read(out/"94n14_front_matter.tsv")
indirect=read(out/"94n14_reference_lists.tsv")
inventory=read(out/"94n14_xml_inventory.tsv")
ledger=read("../reviews/opus_audit/norm_literature/references.tsv")
official={v["id"]:v for v in ledger}
ids={k.lower():d["id"] for d in ledger for k in (d["pmid"],d["pmcid"],d["doi"]) if k and k!="NA"}
files={};seen=Counter();matches=[];active=set()
for name,path in locations.items():
    for xml in sorted(path.glob("PMC*.xml")):
        files[(name,xml.stem)]=sha256(xml.read_bytes()).hexdigest()
        seen[xml.stem]+=1
        if seen[xml.stem]>1:
            continue
        doc=ElementTree.parse(xml)
        front=doc.find(".//article-meta")
        if xml.stem.lower() in ids:
            key=ids[xml.stem.lower()]
            a=next(r for r in article if r["id"]==key)
            fields={r.get("pub-id-type"):r.text for r in front.findall("article-id")}
            assert a["pmid"]==fields["pmid"] and a["doi"].lower()==fields["doi"].lower()
            assert a["prefix_agrees"]==a["title_agrees"]==a["year_agrees"]=="TRUE"
            assert a["volume"]==front.findtext("volume") and a["issue"]==front.findtext("issue","NA")
            assert a["year"] in {x.findtext("year") for x in front.findall("pub-date")}
            active.add(key)
        for item in doc.findall(".//ref"):
            observed={p.text.strip().lower() for p in item.findall(".//pub-id") if p.text}
            linked=set(ids[k] for k in observed if k in ids)
            assert len(linked)<=1
            if not linked: continue
            key=next(iter(linked))
            matches.append((xml.stem,item.get("id","NA"),key,
                       *(official[key][f].lower() in observed for f in ("pmid","pmcid","doi"))))
assert set(files)=={(r["origin"],r["pmcid"]) for r in inventory}
assert all(r["sha256"]==files[(r["origin"],r["pmcid"])] for r in inventory)
assert set(r["id"] for r in article)==active
recovered=[(x["citing"],x["reference"],x["id"],*(x[k]=="TRUE" for k in ["pmid","pmcid","doi"])) for x in indirect]
assert Counter(matches)==Counter(recovered)
external={x[2] for x in matches}
print("Copies",len(files),"distinct articles",len(seen),"direct PMID/DOI identities",len(active))
print("Bibliography entries",len(matches),"targets",len(external),"indirect only",len(external-active))
print("Available year evidence",Counter(r["matching_year"] for r in indirect))
print("Available title evidence",Counter(r["matching_title"] for r in indirect))
