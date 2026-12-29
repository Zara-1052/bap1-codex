"""From research/R with astra Python -B. Supplement the marked-line review.
Find fenced formulas, assignment statements, warning fragments, shell calls
and templated readers. No document, program, macro or command is executed.
Only locations and checksums of candidate lines are written to the index.
"""
from pathlib import Path
import collections,csv,re,hashlib,zipfile,tarfile
def read(name):return list(csv.DictReader(open('verification/'+name+'.tsv'),delimiter='\t'))
files=read('reference_files')
marks={(r['source'],int(r['line'])) for r in read('embedded_code')}
known={r[0] for r in marks}
roles={r['source'] for r in read('coverage')}
patterns=dict(
 shell=r"""(?:^|[\s|$;&\x60])(?:[mg]?awk\s+|(?:Rscript|R|python[0-9.]*|perl|ruby)\s+[^<;\n]{0,145}?(?:\s{0,1}-[ec]\b\s*["']|<<)|bedtools\s+|(?:samtools|bcftools)\s+(?:view|pileup|mpileup|depth)|sort\s+-k\d|#\!\s*/(?:usr/)?bin/(?:env )?(?:bash|sh|python))""",
 python=r"""^\s*(?:from\s+[\w.\/]+\s+import\s+|def\s+[a-zA-Z0-9_]+\(|(?:import (?:numpy|pandas|os|scipy|re |math|json|sys|csv|polars|pysam|pathlib))|(?:\w+,\s*)?\w+\s*=\s*(?:np|pd|pl|scipy|pysam|stats)\.|(?:\w+)\s*=\s*[\w.]+\.(?:groupby|merge|to_numpy)\()""",
 R=r"""^\s*(?:(?:[a-zA-Z0-9_.]+|[a-zA-Z0-9_.]+[$\[].{1,45}?)\s*<-\s*[^-]|(?:ggplot|filter|mutate|group_by|summarise|summarize|readRDS|p\.adjust|write\.table|saveRDS|fread|read\.delim|findOverlaps|set\.seed|print\(summary)\s*\()""",
 other=r"""^\s*(?:#include\s*<|function\s+\w+\(|SELECT\s+.+\s+FROM\s+|let [a-zA-Z0-9_]+\s*=|(?:public|private) (?:static|void) |.*?<<-?\s*['"]?(?:PY|R|JS|SCRIPT|EOF)['"]?\s*$)""",
)
patterns={k:re.compile(v.replace('.*?<<','.{0,120}?<<')) for k,v in patterns.items()}
fence=re.compile(r'^\s*(\x60{3,}|~{3,})\s*(.*)$')
extra=[];counts=collections.Counter()
for r in files:
 s=r['source']
 if r['kind'] not in ('record','program'):continue
 program=r['kind']=='program'
 if program and Path(s).suffix.lower() not in ('.sh','.bash','.cmd','.txt','.source'):continue
 if s.endswith(('.png.halfpair','.png.preaudit','.gz.halfpair','.gz.preaudit','.pdf.halfpair','.pdf.preaudit')):continue
 text=(Path('..')/s).read_text(errors='replace')
 inblock=None
 for i,line in enumerate(text.splitlines(),1):
  if not line or not any(c in line[:650] for c in '(\x60-=<~#!. '):continue
  f=fence.match(line[:200]) if not program and s.endswith(('.md','.txt','.source')) else None
  if f and not f[2].startswith('^'):
   if inblock and f[1][0]==inblock[1][0] and len(f[1])>=len(inblock[1]) and not f[2]:
    inblock=None
   elif not inblock:
    inblock=(i,f[1],f[2][:24])
    key='fence '+(f[2][:16] or 'untagged')
    if (s,i) not in marks:extra.append([s,i,key,'marked' if s in known else 'role' if s in roles else 'none',hashlib.sha256(line.encode()).hexdigest()])
   continue
  if (s,i) in marks:continue
  for k,v in patterns.items():
   if program and k not in ('shell','other'):continue
   if k=='shell' and not any(q in line[:850] for q in ('awk','python','Rscript','perl','ruby','sort ','samtools','bcftools','R ','bedtools')):continue
   if v.search(line[:850]):
    extra.append([s,i,('program ' if program else '')+k,'marked' if s in known else 'role' if s in roles else 'none',hashlib.sha256(line.encode()).hexdigest()])
    break
def save(name,fields,rows):
    with Path("verification/core",name+".tsv").open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)
# Normalize a catalog copy to the source location only with matching
# text, respecting the offsets of the split and concatenated documents.
parts={"notebook/"+r["copy"]:r for r in read("core/catalog/parts")}
combined=collections.defaultdict(list)
for r in read("core/catalog/content_ranges"):
    combined[r["bundle"]].append(r)
paired={r["second"]:r["source"] for r in read("core/infrastructure/preparation") if r["same"]=="True"}
def match(s,i):
    if s in parts:
        t=parts[s]
        j=i+int(t["first_line"] or 1)-1
        return t["source"],j
    if s in combined:
        found=[t for t in combined[s] if int(t["bundle_first"])<=i<=int(t["bundle_last"])]
        if not found:return s,i
        assert len(found)==1
        t=found[0]
        return t["source"],i+int(t["source_first"])-int(t["bundle_first"])
    return paired.get(s,s),i

owners=collections.defaultdict(list)
for i,row in enumerate(read("coverage"),2):
    owners[row["source"]].append((i,row["section"]))
review={r["original"]:r["section"] for r in read("embedded_review")}
contact={r["source"]:r["section"] for r in read("contacts/log_review")}
# Check the nonstandard mathematical fences even if another block has
# already been reviewed in the same document. This table maps each
# equation or scientific discussion to its actual calculation.
examples={
"investigations/composition/methods.md":"60_composition/section_60o_joint_bounds.R",
"investigations/contacts/abc.md":"32_promoters/section_32o2_abc_components.R",
"investigations/discordance/chemistry.md":"86_chemical_balance/section_86a_individual_amounts.R",
"investigations/dyads/relative.md":"51_dyads/section_51d_relative_share.R",
"investigations/gene_contacts/scale_methods.md":"38_gene_contacts/section_38g3_scale_contrasts.R",
"reviews/synthesis_activity/methods.md":"87_activity_limits/curve_limits.R",
"reviews/synthesis_gene_check/methods.md":"38_gene_contacts/section_38l4_CA_and_CG.R",
"reviews/synthesis_region_check/methods.md":"85_region_review/section_85r08_proportional_change.R",
"discussion/5hmc-k27ac.md":"96_gene_development/README.md",
"discussion/DNTM3A1-experiment.md":"97_explanations/README.md",
"discussion/astra-interpretation.md":"97_explanations/README.md",
"codex/discussion/astra-interpretation.md":"97_explanations/README.md",
"discussion/h3k36me2.md":"97_chromatin_discussion/README.md",
"discussion/normalization-issue.md":"97_chromatin_discussion/section_97c06_regional_calls.R"}
package={
    "align_filters":"91_alignment/section_91h3_counting_history.R",
    "atac_counts":"64_atac/README.md",
    "crossmark_diffbind":"65_histones/02_crossmark/section_65l2_defaults.R",
    "diffbind_runs":"65_histones/01_runs/section_65g2_package_defaults.R",
    "histone_overlap":"65_histones/04_overlap/section_65s_archive_settings.R",
    "gst_scale":"65_gst_scale/README.md",
    "polycomb":"29_me1_design/section_29md14_diffbind_defaults.R",
    "offset_consumers":"24_consumers/section_24an_claim_locations.R"}
texts={}
def lines(p):
    if p not in texts:texts[p]=(Path("..")/p).read_text(errors="replace").splitlines()
    return texts[p]
def kind(s,i,tag):
    if s in examples and (tag.startswith("fence") or tag=="R"):
        if s=="investigations/dyads/relative.md" and i==48:
            return "displayed formula","51_dyads/section_51e_paired_odds.R"
        return ("interpretation or diagram" if "discussion/" in s else "displayed formula"),examples[s]
    if s.startswith(("astra-bap1/","setup/","codex/astra-bap1/","discussion/r-translation/")):
        return "archived setup or protocol",review.get(s,"verification/core/infrastructure/README.md")
    if s in roles:
        sections=list(dict.fromkeys(v[1] for v in owners[s]))
        return "program or evidence mapped in coverage"," | ".join(sections)
    if s in review:return "additional marker in reviewed record",review[s]
    if s in contact:return "command or trace in contact log",contact[s]
    if s=="synthesis/genes.html":return "interactive gene reader","38_gene_contacts/section_38w3_gene_viewer.R"
    if tag=="R" and any(p in s.split("/") for p in package):
        p=next(p for p in package if p in s.split("/"))
        return "printed package or script lines",package[p]
    if s.startswith(("investigations/polycomb/logs/",)) and s.endswith(".txt"):
        return "earlier change or orchestration","29_protocol/README.md"
    if s.endswith((".log",".out",".err")):
        text=lines(s)
        before=" ".join(text[max(0,i-3):i-1])
        if re.search(r"Warning:|Warning\(",before):return "printed warning context",""
        if re.search(r'File ".+", line \d+|\.cpp:\d+:',before):return "traceback or compiler context",""
        if "install" in s and tag=="R":return "package diagnostic","verification/core/infrastructure/README.md"
        return "command or output excerpt",""
    if tag.startswith("fence"):return "command list or documentary example",""
    return "prose or command excerpt",""
records=[]
changes=[]
canonical=set()
for s,i,tag,_,h in extra:
    source,n=match(s,i)
    if (source,n)!=(s,i):
        original=lines(source)[n-1]
        if hashlib.sha256(original.encode()).hexdigest()!=h:
            changes.append((s,i,source,n))
            source,n=s,i
    status,section=kind(source,n,tag)
    for target in section.split(" | "):
        if target: assert Path(target.split("#")[0]).exists(),(source,n,target)
    records.append((s,i,tag,h,source,n,status,section))
    canonical.add((source,n))
save("additional_markers","source line indicator sha256 primary primary_line context section",records)
print("Supplementary locations",len(records),"in",len({r[0] for r in records}),"files")
print("Independent locations",len(canonical),"in",len({s for s,i in canonical}),"files")
print("Mapped lines altered",len(changes),changes[:3])
print("Locations by kind",collections.Counter(r[6] for r in records if r[0]==r[4]))
print("Extra fences",collections.Counter(r[2] for r in records if r[0]==r[4] and r[2].startswith("fence")))
print("No explicit section",len({r[4] for r in records if not r[7]}))
