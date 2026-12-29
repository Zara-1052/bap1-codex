"""Independent comparison of the C++ alignment subset with R.
No downloads. Test only the original fixture and the four read pairs
printed in the successful acquisition log. Writes land under the private
translation TMPDIR and a new copy of the QC and calls under verification.
"""
from pathlib import Path
import sys, os, tempfile, gzip, shutil, subprocess, re
record=Path("..").resolve()
study=record/"investigations/cerebellar_dnmt"
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(record),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                  MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
private=Path(tempfile.mkdtemp(prefix="check_cerebellar_",dir=os.environ["TMPDIR"]))
assert Path("/data2/bap1-r") in private.parents
base=Path("verification/external/iterations/59d")
out=base/os.getenv("D59_ALIGNMENT","mapped_checks")
assert out.parent==base
out.mkdir(exist_ok=False)
sys.path[:0]=[str(study),str(record/"code/core")]
import raw_map as m
m.EXE=private/"filter_subset"
m.SCRATCH=private
assert m.hash_file(study/"filter_subset.cpp")=="ae90c1b75ed02de800dc409e2de07052d72b4e49eab018809ffaff70ed38a5ed"
subprocess.run(["g++","--version"],check=True)
command=["g++","-std=c++17","-O3","-Wall","-Wextra","-o",str(m.EXE),str(study/"filter_subset.cpp"),"-lz"]
print(command,flush=True)
subprocess.run(command,check=True)
print("binary",m.hash_file(m.EXE),flush=True)
m.test()
for file in private.glob("fixture*"):
    shutil.copyfile(file,out/file.name)
lines=(study/"logs/raw_sources.log").read_text().splitlines()
pairs={}
for i,line in enumerate(lines):
    match=re.fullmatch(r"(GSM[0-9]+) (SRR[0-9]+) ([12]) ([a-f0-9]{32})",line)
    if not match: continue
    gsm,run,mate,md5=match.groups()
    snippet=lines[i+1:i+5]
    assert snippet[0].split()[0]=="@"+run+".1" and snippet[2]=="+"
    assert len(snippet[1])==len(snippet[3])
    with gzip.open(private/(run+"_"+mate+".fastq.gz"),"wt") as fp:
        fp.write("\n".join(snippet)+"\n")
    pairs.setdefault(run,[]).append(mate)
assert len(pairs)==4 and all(mates==["1","2"] for mates in pairs.values())
print("Read pairs limited to first pair per run",sorted(pairs))
subprocess.run([m.EXE,m.REF,out/"first_pairs.tsv",*[private/run for run in sorted(pairs)]],check=True)
for run in pairs:
    name=run+"_cg.tsv.gz"
    shutil.copyfile(private/name,out/name)
print((out/"first_pairs.tsv").read_text())
