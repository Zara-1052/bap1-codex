"""Read two private release trees without checking out or modifying Git.
Run from research/R using astra Python -B with a private TMPDIR and
BAP1_RELEASE_DIR for the fresh scratch directory. The summaries here are
identities of historical inputs, not scientific equivalence checks.
"""
import csv,hashlib,os,re,shutil,subprocess as sp
from pathlib import Path
root=Path("..").resolve()
temp=Path(os.environ["TMPDIR"]).resolve()
folder=Path(os.environ["BAP1_RELEASE_DIR"]).resolve()
assert temp in folder.parents
folder.mkdir(exist_ok=True,parents=True)
out=Path("verification/core/snapshots")
out.mkdir(exist_ok=True)
git=["git","-C",str(root),"--no-optional-locks","-c","gc.auto=0"]
def run(*args):
    return sp.check_output(git+list(args))
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def content_sha(data):
    return hashlib.sha256(data).hexdigest()
def source_manifest(label):
    log=(root/"synthesis/logs"/(label+".log")).read_text()
    fields=re.search(r"Recovering ([0-9a-f]+) (\d+) tracked files\nAll files recovered (\d+) bytes",log)
    expected={name:h for h,name in re.findall(r"^read ([0-9a-f]{64}) (\S+)$",log,re.M)}
    assert fields and len(expected)==11
    return fields[1],int(fields[2]),int(fields[3]),expected
# Only these outputs are rewritten by reader.py and brief.py. Keep
# private trees independent here. All other reused blobs stay read only.
generated={"Synthesis.pdf","Synthesis.html","synthesis/data/brief_sources.sha256",
           "synthesis/data/brief_contacts.tsv","synthesis/data/reader.tsv"}
store={}
with (out/"versions.tsv").open("w") as records:
    versions=csv.writer(records,delimiter="\t",lineterminator="\n")
    versions.writerow(["release","recorded_commit","recorded_commit_available","content_revision",
                       "members","bytes","recorded_identities","lfs_expansions","private_reused"])
    for label,prefix in [("snapshot","f5301af0"),("final_snapshot","4a52d626")]:
        old,count,total,expected=source_manifest(label)
        original=sp.run(git+["rev-parse","--quiet","--verify",old+"^{commit}"],
                        stdout=sp.PIPE).returncode==0
        revision=run("rev-parse","--verify",prefix+"^{commit}").decode().strip()
        items=run("ls-tree","-rl","-z",revision).decode().split("\0")[:-1]
        base=folder/label/"research"
        base.mkdir(parents=True,exist_ok=True)
        if not store and not any(base.iterdir()):
            assert shutil.disk_usage(folder).free > total+50*1024**3
        print(label, "preserved commit available",original, "local",revision,"in",base,flush=True)
        seen=set()
        size=0
        expanded=0
        reused=0
        with sp.Popen(git+["cat-file","--batch"],stdin=sp.PIPE,stdout=sp.PIPE) as process, \
             (out/(label+".tsv")).open("w") as f:
            rows=csv.writer(f,delimiter="\t",lineterminator="\n")
            rows.writerow(["path","mode","blob","bytes","sha256","local_lfs"])
            for line in items:
                info,name=line.split("\t",1)
                mode,kind,oid,n=info.split()
                assert mode in ("100644","100755") and kind=="blob"
                # This attributes file accompanied conversion to two local
                # Git LFS pointers. It was absent in the published releases.
                if name==".gitattributes":
                    data=run("cat-file","blob",oid).decode().splitlines()
                    assert len(data)==2 and all(line.startswith("/investigations/discordance/results/") and
                            line.endswith(" filter=lfs diff=lfs merge=lfs -text") for line in data)
                    continue
                p=base/name
                assert not name.startswith("preflight/") and name!="opus-transcript.md"
                assert name not in seen and p.resolve().is_relative_to(base) and not p.is_symlink()
                seen.add(name)
                p.parent.mkdir(parents=True,exist_ok=True)
                # Share private immutable data only across the two scratch
                # copies. No link points to the original research repository.
                if oid in store and name not in generated and store[oid][0].name not in generated:
                    q,digest,length,lfs=store[oid]
                    if not p.exists():os.link(q,p)
                    assert sha(p)==digest
                    reused+=1
                else:
                    process.stdin.write((oid+"\n").encode())
                    process.stdin.flush()
                    reply=process.stdout.readline().decode().strip().split()
                    assert reply==[oid,"blob",n],(name,reply)
                    data=process.stdout.read(int(n))
                    assert len(data)==int(n) and process.stdout.read(1)==b"\n"
                    lfs=0
                    if data.startswith(b"version https://git-lfs.github.com/spec/v1\n"):
                        lines=data.decode().splitlines()
                        h=lines[1].split(":")[1]
                        assert re.fullmatch("[0-9a-f]{64}",h)
                        raw=root/".git/lfs/objects"/h[:2]/h[2:4]/h
                        assert raw.stat().st_size==int(lines[2].split()[1])
                        data=raw.read_bytes()
                        assert content_sha(data)==h
                        lfs=1
                    digest=content_sha(data)
                    length=len(data)
                    if not p.exists():
                        tmp=p.with_name(p.name+".writing")
                        tmp.write_bytes(data)
                        tmp.chmod(0o700 if mode=="100755" else 0o600)
                        tmp.rename(p)
                    assert sha(p)==digest, name
                    if name not in generated: store[oid]=(p,digest,length,lfs)
                size+=length
                expanded+=lfs
                rows.writerow([name,mode,oid,length,digest,lfs])
                if len(seen)%3000==0: print(len(seen),size,"bytes",flush=True)
            process.stdin.close()
            assert process.wait()==0
        assert (len(seen),size,expanded)==(count,total,2),(len(seen),size,count,total)
        for name,h in expected.items():assert sha(base/name)==h,name
        # Verify every code digest listed in each dated launch record.
        code=re.findall(r"^([0-9a-f]{64})  ((?:code/|\.\./code/)\S+)$",
                        (root/"synthesis/logs"/(label+".log")).read_text(),re.M)
        for h,filename in code:
            assert sha(base/"synthesis"/filename)==h,filename
        print(label,count,total,"bytes, matches",len(expected),"outputs and",len(code),"launcher sources",flush=True)
        versions.writerow([label,old,original,revision,count,total,len(expected),expanded,reused])
        records.flush()
