"""Run from research/R with the recorded astra CPython 3.12 and -B.
Check which source revisions explain the stored compilation caches.
Compile in memory only. No original or cached program is executed.
Never deserialize a cache. Only compare its bytes with a newly compiled object.
"""
from pathlib import Path
import csv, sys, marshal, importlib.util, struct, subprocess, hashlib
from collections import Counter, defaultdict

base=Path.cwd().parent
dest=Path("verification/core/history")
def rows(file):
    with file.open() as handle:
        return list(csv.DictReader(handle,delimiter="\t"))
def digest(b):
    return hashlib.sha256(b).hexdigest()
programs=defaultdict(list)
for item in rows(dest/"program_history.tsv"):
    programs[item["example_path"]].append(item)
output=[]
for record in rows(Path("verification/reference_files.tsv")):
    name=record["source"]
    if not name.endswith(".pyc"):continue
    file=Path(name)
    source=(file.parent.parent/(file.name.split(".cpython-")[0]+".py")).as_posix()
    data=(base/file).read_bytes()
    assert digest(data)==record["sha256"] and data[:4]==importlib.util.MAGIC_NUMBER
    flags,mtime,size=struct.unpack("<III",data[4:16])
    assert flags==0
    # The original stored an absolute source path in 35 code objects
    # and a path relative to its study in one. Use the recorded prefix
    # even if the project has since moved.
    relative=source=="investigations/ub_composition/specific/code/specific.py"
    filename="code/specific.py" if relative else "/data2/codex/research/"+source
    candidates=[v for v in programs[source] if int(v["bytes"])==size]
    assert candidates,source
    for version in candidates:
        raw=subprocess.check_output(["git","--no-pager","--no-optional-locks","-C",str(base),
                                     "cat-file","blob",version["object"]])
        assert digest(raw)==version["sha256"]
        compiled=compile(raw,filename,"exec",dont_inherit=True,optimize=0)
        payload=marshal.dumps(compiled)
        output.append([name,record["sha256"],source,version["object"],version["sha256"],
                       version["current_path"],size,mtime,digest(data[16:]),digest(payload),
                       payload==data[16:]])
with (dest/"compiled_inputs.tsv").open("w") as f:
    writer=csv.writer(f,delimiter="\t",lineterminator="\n")
    writer.writerow("cache sha256 source object source_sha256 current_path bytes claimed_mtime stored_payload compiled_payload equal".split())
    writer.writerows(output)
print(sys.version)
selected=[r for r in output if r[-1]]
print(len(set(r[0] for r in output)),"caches,",len(output),"same-size candidates,",len(selected),"matches")
print("Current source by matching cache",Counter(r[5] for r in selected))
assert Counter(r[0] for r in selected)==Counter(set(r[0] for r in output))
for row in selected:
    if row[5]!="True":print("Earlier",row[2],row[3])
