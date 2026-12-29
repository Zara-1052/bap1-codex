"""Revisit the Dec 19 release and its later Hi-C handoff. From research/R:
use astra Python -B, private TMPDIR and the same BAP1_RELEASE_DIR as
restore_snapshots.py. Keep both complete read-only source inventories.
"""
from pathlib import Path
import csv,hashlib,os,re,shutil,sys,subprocess as sp,tempfile
out=Path("verification/core/snapshots").resolve()
tmp=Path(os.environ["TMPDIR"]).resolve()
lab=Path(os.getenv("BAP1_WORK","/data2/codex/work"))/"environments/mariner_env"
folder=Path(os.environ["BAP1_RELEASE_DIR"]).resolve()
assert tmp in folder.parents and shutil.disk_usage(folder).free>50*1024**3
source=Path("..").resolve()
git=["git","--no-optional-locks","-C",str(source),"-c","gc.auto=0"]
def sha(p):
    with p.open("rb") as h:return hashlib.file_digest(h,"sha256").hexdigest()
def get(*args):return sp.check_output(git+list(args))
# Reuse only matching private scratch members. The HTML output is
# always a separate copy. No source in the research tree is linked.
with (out/"snapshot.tsv").open() as f:
    known={row["blob"]:(folder/"snapshot/research"/row["path"],row["sha256"])
           for row in csv.DictReader(f,delimiter="\t") if not int(row["local_lfs"])}
failures=[]
for tag in ["revision_export","complete_copy"]:
    log=(source/"logs"/(tag+".log")).read_text()
    version=re.search(r"Exporting (\w+) with (\d+) tracked paths",log)
    total=int(re.search(r"Recovered every tracked file. Bytes (\d+)",log)[1])
    commit=version[1]
    assert get("rev-parse","--verify",commit+"^{commit}").decode().strip()==commit
    members=get("ls-tree","-rl","-z",commit).decode().split("\0")[:-1]
    assert len(members)==int(version[2])
    root=folder/tag/"research"
    root.mkdir(parents=True,exist_ok=True)
    dest=out/(tag+os.getenv("BAP1_REVIEW_ATTEMPT","_1"))
    dest.mkdir(exist_ok=False)
    reused=0
    size=0
    with sp.Popen(git+["cat-file","--batch"],stdin=sp.PIPE,stdout=sp.PIPE) as proc, \
             (dest/"inventory.tsv").open("x") as f:
        table=csv.writer(f,delimiter="\t",lineterminator="\n")
        table.writerow(["path","blob","bytes","sha256"])
        for line in members:
            meta,name=line.split("\t",1)
            mode,kind,oid,n=meta.split()
            assert kind=="blob" and mode in ("100644","100755")
            assert not name.startswith("preflight/") and name!="opus-transcript.md"
            target=root/name
            assert target.resolve().is_relative_to(root) and not target.is_symlink()
            target.parent.mkdir(exist_ok=True,parents=True)
            if oid in known and name!="Review.html":
                current,digest=known[oid]
                if not target.exists():os.link(current,target)
                reused+=1
            else:
                proc.stdin.write((oid+"\n").encode())
                proc.stdin.flush()
                assert proc.stdout.readline().decode().split()==[oid,"blob",n]
                data=proc.stdout.read(int(n))
                assert len(data)==int(n) and proc.stdout.read(1)==b"\n"
                digest=hashlib.sha256(data).hexdigest()
                if not target.exists():target.write_bytes(data)
            assert target.stat().st_size==int(n) and sha(target)==digest
            table.writerow([name,oid,n,digest])
            size+=int(n)
        proc.stdin.close()
        assert proc.wait()==0
    assert size==total
    recorded={p:key for key,p in re.findall(r"^([0-9a-f]{64}) (\S+)$",log,re.M)}
    assert len(recorded)==5 and all(sha(root/p)==h for p,h in recorded.items())
    assert (root/"Review.html").stat().st_nlink==1
    print(tag,commit,len(members),size,reused,"shared with private archive",flush=True)
    home=Path(tempfile.mkdtemp(dir=tmp,prefix=tag+"_"))
    (home/"scratch").mkdir()
    env=dict(HOME=str(home),TMPDIR=str(home),LANG="C.UTF-8",PATH=str(Path(sys.executable).parent)+":/usr/bin:/bin",
           XDG_CACHE_HOME=str(home),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",
           JOBLIB_MULTIPROCESSING="0",MOZ_CRASHREPORTER_DISABLE="1")
    # Reuse the same private, offline Firefox preferences used for the
    # synthesis tests. Keep temporary test profiles instead of cleaning.
    helper=Path("verification/core/check_snapshot.py").read_text()
    begin=helper.index("preferences={")
    end=helper.index('programs=["verification')
    import json
    exec(helper[begin:end])
    programs=["verification/check.py","verification/report_tables.py","code/review/local_links.py",
              "code/review/reader.py","code/review/reader_test.py","code/review/delivery.py"]
    with (dest/"checks.tsv").open("x") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(["program","source_sha256","exit","log"])
        for p in programs:
            interpreter=lab/"bin/python" if p.endswith("/reader.py") else Path(sys.executable)
            cmd=[str(interpreter),"-I","-B","-u"]
            current_env=env.copy()
            if p.endswith("/reader_test.py"):
                current_env["WORK"]=str(home)
                cmd.append(str(probe))
            if p.endswith("/delivery.py"):
                current_env["MARINER"]=str(lab)
                # Only the invocation of parse() is adjusted. No R
                # workspace, shell credentials or original paths enter.
                cmd+=["-c","from pathlib import Path; p=Path('code/review/delivery.py').resolve(); "+
                      "exec(compile(p.read_text().replace(chr(34)+'--vanilla'+chr(34)+',',''),"+
                      "str(p),'exec'),dict(__name__='__main__',__file__=str(p)))"]
            else:
                cmd.append(p)
            output=dest/(Path(p).stem+".log")
            with output.open("xb") as h:
                run=sp.run(cmd,cwd=root,env=current_env,stdout=h,stderr=sp.STDOUT)
            writer.writerow([p,sha(root/p),run.returncode,output.name])
            print(tag,p,run.returncode,output.read_text()[-160:],flush=True)
            f.flush()
            if run.returncode:failures.append((tag,p))
    assert sha(root/"Review.html")==recorded["Review.html"]
    for path in home.glob("scratch/local_reader_*/*/check.png"):
        shutil.copyfile(path,dest/("reader_"+path.parent.name+".png"))
    print("Byte-identical Review.html",recorded["Review.html"])
if failures:raise RuntimeError(failures)
