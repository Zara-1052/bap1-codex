# python -B verification/contacts/check_92q5_inputs.py from research/R
# Check the exact original SRA-source file signatures within approved
# local sequencing inputs. No accessions are requested from a server.
import csv
import hashlib
import os
from pathlib import Path
import re

out=Path("verification/contacts")
with Path("20_fragments/tables/public_metadata.tsv").open() as handle:
    registry=list(csv.DictReader(handle,delimiter="\t"))
with Path("92_provenance/tables/markers/cre_inputs.tsv").open() as handle:
    expected=list(csv.DictReader(handle,delimiter="\t"))
assert len(expected)==8
sizes={}
for row in expected:
    selected,=[r for r in registry if r["run_accession"]==row["srr"]]
    m=row["mate"]
    assert selected["filename"+m]==row["name"]
    key=int(selected["size"+m])
    assert key not in sizes
    sizes[key]=(row["srr"],row["name"],selected["md5"+m])

# Include renamed raw mates using the exact compressed size, then hash.
# A matching lab label alone cannot establish the submitted read order.
work=Path("/data2/codex/work")
roots=[work/folder for folder in ("downloads/bap1","scratch/fragments",
                  "scratch/opus_audit/provenance_verify/cre","retained/fragments")]
roots.extend(Path(base)/"workdir" for base in ("/data/rs_256","/data2/rs_256","/media/rs_256"))
roots.extend(Path(base)/"fastq" for base in ("/data/rs_256","/media/rs_256"))
file_ending=re.compile(r"[.](?:fastq|fq)(?:[.]gz)?(?:[.]1)?$",re.I)
evidence=[]
recovered=[]
for base in roots:
    reads=0
    candidates=0
    found=0
    problems=[]
    if base.is_dir():
        for folder,dirs,names in os.walk(base,onerror=problems.append,followlinks=False):
            for name in names:
                if not file_ending.search(name):
                    continue
                path=Path(folder)/name
                if not path.is_file():
                    continue
                reads+=1
                size=path.stat().st_size
                if size not in sizes:
                    continue
                candidates+=1
                accession,original,md5=sizes[size]
                with path.open("rb") as f:
                    actual=hashlib.file_digest(f,"md5").hexdigest()
                if actual==md5:
                    print("Exact match",accession,original,path)
                    recovered.append((accession,original,path))
                    found+=1
    evidence.append([str(base),base.is_dir(),reads,candidates,found,len(problems)])
with (out/"92q5_input_search.tsv").open("w") as handle:
    writer=csv.writer(handle,delimiter="\t",lineterminator="\n")
    writer.writerow(("folder","available","read_files","same_bytes","same_md5","unreadable"))
    writer.writerows(evidence)
print("Number of local files with the original byte count and digest",len(recovered))
for result in evidence:
    print(result)
