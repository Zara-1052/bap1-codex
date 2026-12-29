# From research/R   /data2/codex/work/environments/astra/bin/python -B verification/rna/check_history_programs.py
# Read-only history check. The original files are text throughout.
# No program is run from the commit, no directory is checked out.
import ast
import csv
import difflib
import gzip
from hashlib import sha256
from pathlib import Path
from subprocess import check_output

history = Path("verification/core/history")
here = Path("verification/rna")
studies = ("investigations/long_genes/", "investigations/composition/",
           "investigations/rna/", "reviews/opus_audit/snp_blocks/")
with (history / "program_history.tsv").open() as f:
    versions = [r for r in csv.DictReader(f,delimiter="\t")
                if not r["same_bytes_now"] and r["example_path"].startswith(studies)]
with gzip.open(history / "receipts.tsv.gz","rt") as f:
    receipts = list(csv.DictReader(f,delimiter="\t"))
assert len(versions) == 7

# An earlier and a later RNA plot differ only in the title or footnote
# call. Remove those specific calls to test the remaining Python syntax.
def strip_titles(program):
    parsed = ast.parse(program)
    kept = []
    captions = {}
    for stmt in parsed.body:
        if isinstance(stmt,ast.Expr) and isinstance(stmt.value,ast.Call):
            name = ast.unparse(stmt.value.func)
            if name in ("fig.suptitle","fig.text"):
                captions[(name,stmt.lineno)] = ast.unparse(stmt.value)
                continue
        kept.append(stmt)
    parsed.body = kept
    return ast.dump(parsed), captions

edits = []
programs = []
launches = []
for row in versions:
    source = row["example_path"]
    obj = row["object"]
    assert len(obj) == 40 and all(c in "0123456789abcdef" for c in obj)
    previous = check_output(["git","--no-pager","--no-optional-locks","-C","..","cat-file","blob",obj])
    current = (Path("..") / source).read_bytes()
    assert sha256(previous).hexdigest() == row["sha256"] and len(previous) == int(row["bytes"])
    assert previous != current
    old, new = previous.decode(), current.decode()
    a, b = old.splitlines(), new.splitlines()
    opcodes = difflib.SequenceMatcher(None,a,b,autojunk=False).get_opcodes()
    tags = [op for op in opcodes if op[0] != "equal"]
    for kind, i, j, k, l in tags:
        edits.append(dict(object=obj, source=source, kind=kind, first_old=i+1, old_count=j-i,
                          first_new=k+1, new_count=l-k, old_text=" ⏎ ".join(a[i:j]),
                          new_text=" ⏎ ".join(b[k:l])))
    caption_changes = ""
    if source.startswith("investigations/rna/plot"):
        original, old_titles = strip_titles(old)
        revised, new_titles = strip_titles(new)
        assert original == revised and old_titles.keys()==new_titles.keys()
        caption_changes = sum(new_titles[key] != s for key,s in old_titles.items())
        assert caption_changes == (2 if source.endswith("/plot_core.py") else 1)
    logs = [r for r in receipts if r["sha256"]==row["sha256"]]
    assert len(logs)==int(row["logs"])
    for r in logs:
        text = (Path("..") / r["log"]).read_text().splitlines()
        assert row["sha256"] in text[int(r["line"])-1]
        command = next(s.strip() for s in text if s.startswith("run "))
        assert source in command
        launches.append(dict(object=obj,log=r["log"],line=r["line"],command=command))
    programs.append(dict(object=obj,source=source,sha256=row["sha256"],bytes=len(previous),
                         current_sha256=sha256(current).hexdigest(),old_lines=len(a),current_lines=len(b),
                         edit_blocks=len(tags),caption_changes=caption_changes,receipts=len(logs)))
    print(source,len(tags),"edited blocks,",len(logs),"earlier logged runs")
for suffix, values in (("programs",programs), ("edits",edits), ("launches",launches)):
    with (here / f"history_{suffix}.tsv").open("x") as f:
        cols = csv.DictWriter(f,fieldnames=list(values[0]),delimiter="\t",lineterminator="\n")
        cols.writeheader()
        cols.writerows(values)
