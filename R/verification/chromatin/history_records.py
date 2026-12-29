"""Read the earlier code as text and recover its small data checks.

Run from research/R with astra Python -B. No archived program is executed.
The original tree and all Git data are read only. Histories concern code
under review. The presence of a source in a commit alone does not show
that the command was run. See the separate tables and console evidence.
"""
from pathlib import Path
import csv
import difflib
import hashlib
import os
import re
import subprocess

dest = Path("verification/chromatin/history")
dest.mkdir(exist_ok=True)
command = ["git", "--no-pager", "--no-optional-locks", "-C", ".."]
os.environ.update(GIT_NO_LAZY_FETCH="1", GIT_TERMINAL_PROMPT="0", GIT_OPTIONAL_LOCKS="0")

def git(*args):
    return subprocess.check_output(command + list(args))

def select(path):
    return re.match(r"(?:investigations/(?:temporal_order|ub_composition|fragments|asymmetry)/"
                    r"|code/opus/bam_fragments[.]py$|reviews/opus_audit/norm_compare/)", path)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def put(path, data):
    path = dest / path
    if path.exists():
        assert path.read_bytes() == data, "Different archived bytes for " + str(path)
    else:
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(data)

def write_table(name, fields, rows):
    import io
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(fields.split())
    writer.writerows(rows)
    put(name, buffer.getvalue().encode())

with Path("verification/core/history/program_history.tsv").open() as f:
    old = [r for r in csv.DictReader(f, delimiter="\t")
           if not r["same_bytes_now"] and select(r["example_path"])]
assert len(old) == 32
source_names = sorted({r["example_path"] for r in old})
history = git("log", "--all", "--raw", "--no-renames", "--no-abbrev",
              "--format=%H", "--diff-filter=AM", "--", *source_names).decode()
changes = {}
for line in history.splitlines():
    if line.startswith(":"):
        info, path = line.split("\t", 1)
        assert path in source_names
        changes.setdefault((path, info.split()[3]), []).append(commit)
    elif line:
        assert re.fullmatch("[0-9a-f]{40}", line)
        commit = line
programs = []
for r in old:
    path = r["example_path"]
    obj = r["object"]
    data = git("cat-file", "blob", obj)
    assert sha(data) == r["sha256"] and len(data) == int(r["bytes"])
    present = (Path("..") / path).read_bytes()
    commits = changes[path, obj]
    lines = list(difflib.unified_diff(data.decode().splitlines(), present.decode().splitlines(),
                       fromfile=obj + "/" + path, tofile="research/" + path, n=3, lineterm=""))
    assert lines
    file = "edits/" + obj[:10] + ".diff"
    put(file, ("\n".join(lines) + "\n").encode())
    programs.append([obj, path, ",".join(commits), sha(data), sha(present),
                     len(data), len(present), r["logs"], file])
write_table("programs.tsv", "object source changed_in old_sha256 current_sha256 "
            "old_bytes current_bytes logged_sources diff", programs)
print(len(programs), "earlier sources at", len(source_names), "paths, exact digests and text diffs")

# Keep the original observations separate from all values calculated in R.
# Any prefix below is resolved to a unique full commit by this repository.
ub = "investigations/ub_composition/"
selected = {
    "35ef0c8c": [
        (ub+"sensitivity/", "nine", r"results/[^/]+[.]tsv|logs/(?:labels_extra|count_variants_[123])[.]log|figures/[^/]+[.]png"),
        (ub+"other_assays/", "first_assays", r"results/[^/]+[.]tsv")],
    "5794ed59": [
        (ub+"other_assays/", "early_pairs", r"results/[^/]+[.]tsv|figures/[^/]+[.]png"),
        (ub+"specific/", "density", r"results/summary/density_summary[.]tsv|figures/specific_losses[.]png")],
    "60d02309": [
        (ub+"other_assays/", "all_pairs", r"results/[^/]+[.]tsv|figures/[^/]+[.]png")],
    "00021e35": [(ub, "first_main", r"figures/ub_composition_main[.]png")],
    "93f0b33a": [(ub, "second_main", r"figures/ub_composition_main[.]png")],
    "da1a74f7": [("logs/", "support", r"asymmetry_balance[.]log")],
}
receipts = []
for revision, groups in selected.items():
    commit = git("rev-parse", "--verify", revision+"^{commit}").decode().strip()
    for stem, name, wanted in groups:
        results = git("ls-tree", "-r", "-l", commit, "--", stem).decode().splitlines()
        seen = 0
        for row in results:
            fields, path = row.split("\t", 1)
            tail = path.removeprefix(stem)
            if not re.fullmatch(wanted, tail):
                continue
            mode, kind, obj, n = fields.split()
            assert kind == "blob" and 0 < int(n) < 3000000
            data = git("cat-file", "blob", obj)
            assert len(data) == int(n)
            local = name + "/" + Path(tail).name
            put(local, data)
            current = Path("..") / path
            same = current.is_file() and data == current.read_bytes()
            receipts.append([name, commit, path, obj, len(data), sha(data), same, local])
            seen += 1
        assert seen > 0
        print(name, seen, "archived products")
write_table("receipts.tsv", "group commit source object bytes sha256 same_as_current copy", receipts)
print("Checks only.", len(receipts), "files recovered.", sum(r[6] for r in receipts),
      "identical to the present file at the same path.")
