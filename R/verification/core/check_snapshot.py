"""Restore both dated trees with restore_snapshots.py first.
Run from research/R. Each call checks exactly one named private release.
The analytical scripts use the historical tree and no lab variables.
The browser probes read local files only and preserve their scratch folders.
"""
from pathlib import Path
import csv,hashlib,json,os,re,shutil,sys,tempfile,subprocess as sp
out=Path("verification/core/snapshots").resolve()
release=os.environ["BAP1_PHASE"]
assert release in ("snapshot","final_snapshot")
location=Path(os.environ["BAP1_RELEASE_DIR"]).resolve()
tmp=Path(os.environ["TMPDIR"]).resolve()
assert tmp in location.parents
root=location/release/"research"
assert root.is_dir() and root.resolve()==root
dest=out/os.getenv("BAP1_SNAPSHOT_LOG",release)
dest.mkdir(parents=True,exist_ok=False)
home=Path(tempfile.mkdtemp(prefix="offline_read_",dir=tmp))
print("Private study",root,"and new isolated test folder",home,flush=True)
mariner=Path(os.getenv("BAP1_WORK","/data2/codex/work"))/"environments/mariner_env/bin/python"
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
record=(Path("../synthesis/logs")/(release+".log")).read_text()
expected={name:h for h,name in re.findall(r"^read ([0-9a-f]{64}) (\S+)$",record,re.M)}
assert len(expected)==11
with (out/(release+".tsv")).open() as f:
    members={q["path"]:q["sha256"] for q in csv.DictReader(f,delimiter="\t")}
assert set(members)=={str(p.relative_to(root)) for p in root.rglob("*") if p.is_file()}
for filename,digest in expected.items():
    assert members[filename]==sha(root/filename)==digest
for p in ["Synthesis.pdf","Synthesis.html","synthesis/data/brief_sources.sha256",
          "synthesis/data/brief_contacts.tsv","synthesis/data/reader.tsv"]:
    assert (root/p).stat().st_nlink==1, p
assert all(sha(root/p)==members[p] for p in members if p.endswith((".py",".R",".sh")))
env=dict(PATH=str(Path(sys.executable).parent)+":/usr/bin:/bin", LANG="C.UTF-8",
    HOME=str(home),TMPDIR=str(home),MPLBACKEND="Agg",MPLCONFIGDIR=str(home),
    XDG_CACHE_HOME=str(home),PYTHONNOUSERSITE="1",PYTHONDONTWRITEBYTECODE="1",
    MKL_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1",
    JOBLIB_MULTIPROCESSING="0",MOZ_CRASHREPORTER_DISABLE="1")
# Block remote assets, discovery, telemetry and update checks in all
# test profiles. Keep the release programs byte-for-byte as restored.
preferences={"app.update.enabled":False,"browser.shell.checkDefaultBrowser":False,
 "browser.startup.homepage":"about:blank","browser.startup.page":0,"browser.newtabpage.enabled":False,
 "browser.safebrowsing.downloads.enabled":False,"browser.safebrowsing.phishing.enabled":False,
 "browser.safebrowsing.malware.enabled":False,"browser.discovery.enabled":False,
 "captivedetect.canonicalURL":"","datareporting.healthreport.uploadEnabled":False,
 "datareporting.policy.dataSubmissionEnabled":False,"network.captive-portal-service.enabled":False,
 "network.connectivity-service.enabled":False,"network.dns.disablePrefetch":True,
 "network.prefetch-next":False,"network.proxy.type":1,"network.proxy.http":"127.0.0.1",
 "network.proxy.http_port":9,"network.proxy.ssl":"127.0.0.1","network.proxy.ssl_port":9,
 "network.proxy.no_proxies_on":"","network.trr.mode":5,"toolkit.telemetry.enabled":False,
 "toolkit.telemetry.server":"data:,"}
(home/"prefs.txt").write_text("\n".join(f"user_pref({json.dumps(k)},{json.dumps(v)});" for k,v in preferences.items()))
# Use a test harness for the two presentation-only calls, for the lifetime
# of private folders and offline profile settings. No assertions are removed.
probe=home/"local_browser.py"
probe.write_text('''
import subprocess as sp,sys,os,shutil,contextlib,tempfile
from pathlib import Path
file=Path(sys.argv[1]).resolve()
base=Path(os.environ["TMPDIR"])
def keep(*args,**kwargs):
    return contextlib.nullcontext(tempfile.mkdtemp(*args,**kwargs))
orig=sp.run
def local(args,*par,**kw):
    if args[0]=="firefox":
        profile=Path(args[args.index("--profile")+1])
        assert profile.is_relative_to(base)
        assert args[-1].startswith("file:///")
        shutil.copyfile(base/"prefs.txt",profile/"user.js")
    return orig(args,*par,**kw)
sp.run=local
tempfile.TemporaryDirectory=keep
sys.argv=[str(file)]
exec(compile(file.read_bytes(),str(file),"exec"),dict(__name__="__main__",__file__=str(file)))
''')
programs=["verification/check.py","verification/report_tables.py","synthesis/code/verify.py",
          "synthesis/code/verify_mutant.py"]
if release=="final_snapshot":programs+=["synthesis/code/verify_chemistry.py"]
programs+=["synthesis/code/brief.py","code/review/local_links.py","synthesis/code/reader.py",
           "synthesis/code/reader_test.py","synthesis/code/explore_test.py","synthesis/code/files.py"]
assert set(programs)==set(re.findall(r"^result ([^ ]+) 0$",record,re.M))
links=["README.md","SYNTHESIS.md","REPRODUCE.md","STATUS.md","CONTINUATION.md","memory/MEMORY.md",
       "memory/delegates.md","memory/hypotheses.md","memory/communications.md","literature/synthesis.md",
       "investigations/discordance","investigations/gene_contacts","synthesis"]
links+=sorted(str(p.relative_to(root)) for p in (root/"reviews").glob("synthesis*") if p.is_dir())
failed=[]
with (dest/"tests.tsv").open("x") as f:
    report=csv.writer(f,delimiter="\t",lineterminator="\n")
    report.writerow(["program","sha256","exit","log"])
    for p in programs:
        test=p.endswith("_test.py")
        py=str(mariner) if p.endswith("/reader.py") else sys.executable
        cmd=[py,"-B","-u"]+([str(probe)] if test else [])+[p]+(links if p.endswith("/local_links.py") else [])
        log=dest/(Path(p).stem+".log")
        print("Running",p,"->",log.name,flush=True)
        with log.open("xb") as console:
            result=sp.run(cmd,cwd=root,env=env,stdout=console,stderr=sp.STDOUT)
        report.writerow([p,members[p],result.returncode,log.name])
        f.flush()
        if result.returncode:
            failed.append(p)
            print(log.read_text()[-640:])
        else:
            print(log.read_text()[-180:],flush=True)
with (dest/"output_versions.tsv").open("x") as f:
    rows=csv.writer(f,delimiter="\t",lineterminator="\n")
    rows.writerow(["path","recorded","observed","identical"])
    for p,digest in expected.items():
        value=sha(root/p)
        rows.writerow([p,digest,value,digest==value])
        if digest!=value:failed.append(p)
for f in home.glob("*.png"):shutil.copyfile(f,dest/f.name)
print(len(programs),"programs",len(expected),"outputs",len(list(dest.glob("*.png"))),"screenshots",flush=True)
if failed:raise RuntimeError(failed)
