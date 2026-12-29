"""From research/R with astra -B after combine.py and resolve.py.
Locate historical logs and their supporting study records. Never run any
text in a log. A study route alone does not establish an execution.
"""
from pathlib import Path
from collections import defaultdict,Counter
import csv,re,gzip,hashlib
out=Path("verification/core/history")
def read(name):
    with Path("verification",name+".tsv").open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
files=read("reference_files")
by_source=defaultdict(list)
for r in read("coverage"):by_source[r["source"]].append(r)
def sections(source):
    return " | ".join(dict.fromkeys(r["section"] for r in by_source.get(source,[])))
def evidence(source):
    return " | ".join(dict.fromkeys(r["evidence"] for r in by_source.get(source,[])))
by_hash={}
for r in read("core/history/locations"):
    by_hash[r["sha256"]]=r["responsibility_source"]
signed=defaultdict(list)
with gzip.open(out/"receipts.tsv.gz","rt") as f:
    for row in csv.DictReader(f,delimiter="\t"):
        signed[row["log"]].append(row)
local={}
for group in ["contacts","rna"]:
    for r in read(group+"/log_review"):
        local[r["source"]]=(group,r)
poly=defaultdict(list)
with Path("29_protocol/tables/executions.tsv").open() as f:
    for r in csv.DictReader(f,delimiter="\t"):
        poly["investigations/polycomb/"+r["relative_path"]].append(r)
nano={"investigations/nanopore/logs/"+r["log"]:r for r in read("external/68_attempts")}
central={
    "curvature_compared":"47_progression","evoc_read_inventory":"01_measurements",
    "mouse_bowtie_indices":"04_reference","seq_gu_control_probe":"54_tissue",
    "seq_vdb_usage":"54_tissue","switch_outputs_identical":"47_progression",
    "synthesis_reading_primary":"97_gene_discussion","synthesis_region_primary":"85_region_review"}
routes={
   "astra-bap1":"verification/core/infrastructure","codex":"verification/core/infrastructure",
   "notebook":"verification/core/catalog","r-translation":"verification/core/infrastructure",
   "methylation-film":"96_matched_centers","astra-lab-meeting":"97_meeting",
   "discordance":"80_discordance","temporal_order":"22_ubiquitin","gene_contacts":"38_gene_contacts",
   "specific":"28_specificity","sensitivity":"22_ubiquitin","spike":"28_spike","lab_trace":"24_scale",
   "other_assays":"25_assays","esc_control":"27_esc","ub_composition":"22_ubiquitin",
   "cerebellar_dnmt":"59_cerebellar_dnmt","tet_reference":"69_strand_index","polycomb":"29_protocol",
   "em_alternatives":"57_alternatives","synthesis":"verification/core/snapshots","audit_primary":"79_same_sites",
   "match_audit":"55_regulatory","gu_critique":"54_tissue","strand_audit":"56_strand_audit",
   "strand_biology":"54_biochemical_review","synthesis_maturation":"88_maturation","synthesis_activity":"87_activity_limits",
   "synthesis_region_check":"85_region_review","synthesis_recount":"84_spatial_recount","prc2_panel":"28_prc2",
   "nsd_check":"48_nsd","opus_redteam":"28_redteam","nanopore":"68_nanopore",
   "offset_marks":"24_offsets","norm_compare":"24_normalization","rederive_offsets_background":"24_normalization",
   "code_delegates_1":"24_scale","code_delegates_2":"25_assays","ring1b_propagation":"25_ring1b",
   "rederive_me3_compartment":"26_background","igg_new":"26_igg","parmar_method":"29_parmar_method",
   "me3_matching":"23_active_domains","fix_rerun":"25_assays","offset_consumers":"24_consumers",
   "chromhmm":"29_chromhmm","astra_timing":"87_activity_history","leave_ctrl3_out":"22_ubiquitin"}
def trace(log):
    head=(Path("..")/log).read_bytes()[:16000].decode(errors="replace").splitlines()
    # A signed list often contains every helper, including never-called
    # code. Restrict program identification to an explicit command line
    # and an unambiguous name among the paths signed in that log.
    related=signed[log]
    for line in head[:20]:
        if not re.match(r"^(?:run |script |command[: ]|Command: |Rscript |bash |python[0-9.]* |# cmd: )",line):continue
        m=re.findall(r"([\w.-]+\.(?:py|R|sh|cpp|mjs))(?=\s|$)",line)
        if not m:continue
        for name in m:
            links={by_hash[t["sha256"]] for t in related if Path(t["inferred_path"]).name==name}
            if len(links)==1:
                source=links.pop()
                return "named in command and digest list",source,sections(source),"verification/core/history/locations.tsv"
    return None
rows=[]
for r in files:
    log=r["source"]
    if not log.endswith((".log",".err",".out")):continue
    link=""
    if log in by_source:
        kind="direct coverage entry"
        link=log
        guide=sections(link)
        proof=evidence(link)
    elif log in local:
        group,item=local[log]
        assert item["sha256"]==r["sha256"]
        kind=group+" record review"
        link=item["reference"]
        guide=item["section"]
        proof="verification/"+group+"/log_review.tsv"
    elif log in poly:
        kind="Polycomb execution history"
        guide="29_protocol/section_29pr02_execution_records.R"
        proof="29_protocol/tables/executions.tsv"
    elif log in nano:
        kind="nanopore launch history"
        link="investigations/nanopore/"+nano[log]["source"]
        guide=sections(link) or "68_nanopore/README.md"
        proof="verification/external/68_attempts.tsv"
    else:
        match=trace(log)
        if match:
            kind,link,guide,proof=match
        else:
            p=Path(log)
            if p.parts[0]=="logs":
                loc=central.get(p.stem,"verification/core/infrastructure")
            else:
                loc=next((folder for k,folder in routes.items() if k in p.parts),"")
            kind="study context only"
            guide=loc+"/README.md" if loc else ""
            proof="verification/core/history/receipts.tsv.gz" if signed[log] else "verification/reference_files.tsv"
    body=(Path("..")/log).read_bytes()
    assert hashlib.sha256(body).hexdigest()==r["sha256"]
    # Flags are for navigation. An embedded failure may occur in a
    # deliberately failing test inside an otherwise successful run.
    err=re.findall(rb"(?m)^(?:Traceback \(most recent call last\)|Execution halted|(?:exit|status)[= ](?:[1-9]\d*)\b|[A-Za-z_.]+Error:|Error in )",body)
    prior=sum(t["status"]=="hash only" for t in signed[log])
    rows.append((log,r["sha256"],len(body),len(body.splitlines()),kind,link,guide,proof,len(signed[log]),prior,len(err)))
with (out/"log_records.tsv").open("w") as f:
    writer=csv.writer(f,delimiter="\t",lineterminator="\n")
    writer.writerow("source sha256 bytes lines link_basis related_record section_or_guide index digest_lines initially_unresolved_lines error_markers".split())
    writer.writerows(rows)
bad=[]
for row in rows:
    for name in [row[6],row[7]]:
        for p in name.split(" | "):
            if not p or not Path(p.split("#")[0]).exists():bad.append((row[0],p))
print(len(rows),"original logs",len(set(r[0] for r in rows)),"unique paths")
print(Counter(r[4] for r in rows))
print(sum(r[-1]>0 for r in rows),"with one or more error markers")
print("Unresolved",len(bad),bad[:10])
assert not bad
