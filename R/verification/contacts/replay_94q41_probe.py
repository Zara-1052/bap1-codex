"""Replay the partial probe with its original arithmetic in a fresh destination.
The first launch left an index, not a list of arguments or numerical results.
Re-test all available study paths and keep decoder failures separate.
From research/R use astra Python -B verification/contacts/replay_94q41_probe.py.
"""
import csv
from pathlib import Path
from hashlib import sha256
import os
import math
import struct
import sys
import time
import numpy as np
import pyBigWig

out = Path("verification/contacts/94q41")
source = (out / "probe.py.txt").read_bytes()
assert sha256(source).hexdigest() == "91a36e8ecbfec89c0e206d0111385b9c7405b399f2ab4cda2664f4d83f69cc03"
program = compile(source, "historical_probe.py", "exec")
# Eight PC1 / insulation files have non-finite summaries. Calling
# pyBigWig 0.3.30 header() on these files terminated the historical
# probe replay. Read only the header directly for those eight files.
# The interval query and all following arithmetic are unchanged.
alternate = compile(source.replace(b"bw.header()", b"safe_header"), "safe_probe.py", "exec")
fields = ["index","path","outcome","chromosomes","first_three","version","nLevels","nBasesCovered","minVal","maxVal",
          "sumData","sumSquared","intervals","aligned_start","aligned_end","gaps","first","last","chr19_length","min_positive","zeros"]
# Two explicit runs keep the later dev relocation separate from the
# paths still available at their original locations.
moved = bool(int(os.environ.get("BAP1_MOVED_ONLY","0")))
args = []
with open("94_claims/inputs/bw_index.tsv") as f:
    for i,(size,stamp,path) in enumerate(csv.reader(f,delimiter="\t"),1):
        p = Path(path)
        if not path.startswith(("/data/rs_256/","/data2/rs_256/","/media/rs_256/","/data2/codex/repos/")):
            assert path.startswith("/home/ubuntu/")
            continue
        if moved:
            if p.exists() or p.parent.name != "bigwigs" or not p.name.startswith("sorted_H2AZ"):
                continue
            p = p.parent/"dev"/p.name
            path = str(p)
        if int(size) and p.is_file() and p.stat().st_size == int(size):
            args.append((i,path,int(size)))

def one(request):
    i,path,size = request
    answers = dict(index=i,path=path,outcome="measured")
    def report(*parts):
        if len(parts) == 4:
            _,n,listed,header = parts
            answers.update(chromosomes=n, first_three=",".join(f"{c}={v}" for c,v in listed), **header)
        else:
            _,n,_,start,_,end,_,gaps,_,first,_,last,length,_,positive,_,zeros,_,seconds = parts
            answers.update(intervals=n,aligned_start=start,aligned_end=end,gaps=gaps,
                           first=int(first),last=int(last),chr19_length=length,min_positive=positive,zeros=zeros)
    old_argv = sys.argv
    scope = dict(print=report)
    command = program
    with open(path,"rb") as f:
        fixed = struct.unpack("<IHHQQQHHQQIQ",f.read(64))
        if fixed[0] == 2291137574:
            f.seek(fixed[9])
            numbers = struct.unpack("<Qdddd", f.read(40))
            if not all(map(math.isfinite,numbers)):
                scope["safe_header"] = dict(version=fixed[1],nLevels=fixed[2],nBasesCovered=numbers[0],
                    minVal="",maxVal="",sumData="",sumSquared="")
                command = alternate
                print(i, "nonfinite header decoded directly", flush=True)
    try:
        sys.argv = ["historical_probe.py",path]
        exec(command,scope)
    except Exception as err:
        answers["outcome"] = "probe failed"
        print(i,path,type(err).__name__,str(err)[:240],flush=True)
    finally:
        sys.argv = old_argv
        if "bw" in scope:
            scope["bw"].close()
        scope.clear()
    return answers

if __name__ == "__main__":
    version = os.environ.get("BAP1_PROBE_COPY", "moved" if moved else "complete")
    assert version.isalnum()
    target = out / f"probe_{version}.tsv"
    print(sys.version, pyBigWig.__version__, np.__version__)
    print(f"{len(args)} available nonempty study paths. The original argument order is unknown.")
    # Release each interval array before testing another file.
    with target.open("x") as stream:
        writer = csv.DictWriter(stream,fieldnames=fields,delimiter="\t")
        writer.writeheader()
        completed = 0
        # Optional continuation only for the same full replay when the
        # shell was terminated. Validate the ordered prefix before copying
        # its complete rows. With no source specified all paths are rerun.
        previous = os.environ.get("BAP1_PROBE_PREFIX")
        if previous:
            assert previous.isalnum() and previous != version
            with (out / f"probe_{previous}.tsv").open() as prior:
                reader = csv.DictReader(prior,delimiter="\t")
                assert reader.fieldnames == fields
                for row in reader:
                    assert None not in row.values()
                    assert (int(row["index"]),row["path"]) == args[completed][:2]
                    writer.writerow(row)
                    completed += 1
            print("Reused completed probe rows from the same invocation", completed)
            stream.flush()
        for request in args[completed:]:
            writer.writerow(one(request))
            completed += 1
            stream.flush()
            if completed % 25 == 0 or request[2] >= 10**9:
                print(time.strftime("%H:%M:%S UTC", time.gmtime()),completed,"complete")
                stream.flush()
    print("Finished",completed,"comparisons.")
