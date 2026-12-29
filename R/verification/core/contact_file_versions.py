"""Record the exact encoding checked on EC2 for derived contact arrays."""
from pathlib import Path
import os, hashlib, csv
source = Path(os.getenv("BAP1_WORK","/data2/codex/work"))/"retained"
with open("verification/core/contact_file_versions.tsv", "x") as out:
    rows = csv.writer(out, delimiter="\t", lineterminator="\n")
    rows.writerow(["source","bytes","sha256","values_checked_in"])
    for glob, expected, evidence in [
        ("contacts/maps/*_chr*.npy",228,"32b_pixels"),
        ("contacts/promoter_contacts/*.npy",12,"32i_values"),
        ("nuclear/lab25/*.cool",12,"37c_12")]:
        files = sorted(source.glob(glob))
        assert len(files) == expected and not any(x.is_symlink() for x in files)
        print(glob, len(files), sum(p.stat().st_size for p in files), flush=True)
        for p in files:
            with p.open("rb") as stream:
                sha = hashlib.file_digest(stream, "sha256").hexdigest()
            rows.writerow(["retained/"+str(p.relative_to(source)),p.stat().st_size,sha,"verification/contacts/"+evidence+".tsv"])
            out.flush()
