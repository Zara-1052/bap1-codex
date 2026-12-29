"""From research/R with astra Python -B and a private TMPDIR. Test the R
blocks in the current study guides. Only run separately reviewed excerpts
at the recorded hashes. Never use archived launch or setup instructions.
"""
from pathlib import Path
from collections import Counter
import csv,hashlib,os,re,shutil,subprocess,tempfile
root=Path.cwd()
dest=Path("verification/core/reading")
private=Path(os.environ["TMPDIR"])
assert private.resolve().is_relative_to(Path("/data2/bap1-r"))
def digest(b):return hashlib.sha256(b).hexdigest()
def paragraphs():
    pattern=re.compile(r"(?:\x60{3}|~~~)(?:r|R)\s*\n(.*?)\n(?:\x60{3}|~~~)",re.S)
    for guide in [Path("README.md"),Path("documentation/changes.md"),*sorted(Path().glob("[0-9][0-9]_*/**/*.md"))]:
        text=guide.read_text()
        for n,m in enumerate(pattern.finditer(text),1):
            yield str(guide),n,text.count("\n",0,m.start())+2,m[1]
def save(path,fields,rows):
    with path.open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)
def run():
    with (dest/"reviewed_blocks.tsv").open() as f:
        allowed={(r["guide"],int(r["block"])):r["sha256"] for r in csv.DictReader(f,delimiter="\t")}
    blocks={}
    for guide,n,start,s in paragraphs():
        if allowed.get((guide,n))!=digest(s.encode()):raise ValueError(("Review edited code before running",guide,n))
        blocks.setdefault(guide,[]).append((n,start,s))
    assert len(allowed)==sum(map(len,blocks.values()))
    tmp=Path(tempfile.mkdtemp(dir=private,prefix="walk_"))
    proof=dest/tmp.name
    proof.mkdir()
    print("Evidence",proof,"workspace",tmp,flush=True)
    output=[]
    for i,(guide,parts) in enumerate(blocks.items(),1):
        scratch=tmp/str(i)
        scratch.mkdir()
        wd=root
        overlay=Path("92_provenance/tables/overlay")
        if guide=="92_provenance/BED_COORDINATES.md":
            # Only this guide has a block that writes results. Stage all
            # of its inputs in a new folder, and no expected output.
            wd=scratch/"R"
            staging=[Path(s) for s in ("22_ubiquitin/section_22e_shares.R","25_assays/section_25f_share_changes.R",
                  "22_ubiquitin/tables/library_key.tsv","shared/precision.R","92_provenance/overlay_paths.R",
                  "22_ubiquitin/bin_annotations.R","23_peak_coordinates/full_peak_definition.R")]
            staging.extend(overlay/f for f in ("territory.tsv","midpoint_ties.tsv","assays/all_counts.rds",
                                      "assays/cells.tsv","consequences/filter_decision_changes.tsv"))
            staging.extend(sorted((overlay/"counts").glob("*.rds")))
            for item in staging:
                (wd/item.parent).mkdir(parents=True,exist_ok=True)
                shutil.copyfile(item,wd/item)
        env=dict(os.environ,HOME=str(scratch),TMPDIR=str(scratch),XDG_CACHE_HOME=str(scratch/"cache"),
                 OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",R_DATATABLE_NUM_THREADS="1",
                 RETICULATE_USE_MANAGED_VENV="no",UV_OFFLINE="1",BAP1_WORKERS="1")
        program=scratch/"example.R"
        text='options(max.print=220L,datatable.print.nrows=12L,datatable.print.topn=5L)\n'
        for n,first,body in parts:
            text+=f'cat("Guide block {n} line {first}\\n")\n'+body+f'\ncat("End block {n}\\n")\n'
        program.write_text(text)
        log=proof/(str(i).zfill(2)+"_"+Path(guide).parent.name+"_"+Path(guide).stem+".log")
        with log.open("w") as f:
            print(guide,shutil.which("Rscript"),file=f,flush=True)
            code=subprocess.run(["Rscript",str(program)],cwd=wd,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
            print("exit",code,file=f)
        content=log.read_text(errors="replace")
        for n,first,s in parts:
            status="ran" if f"End block {n}\n" in content else ("stopped" if f"Guide block {n} line " in content else "unreached")
            output.append([guide,n,first,digest(s.encode()),status,str(log)])
        print(i,guide,code,flush=True)
        save(proof/"blocks.tsv","guide block line sha256 status log",output)
        if wd!=root and code==0:
            fresh=sorted(p.relative_to(wd) for p in wd.rglob("*") if p.is_file() and p.relative_to(wd) not in staging)
            comparison=[(str(path),digest(path.read_bytes()),digest((wd/path).read_bytes())) for path in fresh]
            save(proof/"overlay.tsv","file project repeated",comparison)
            assert comparison and all(a==b for _,a,b in comparison)
    print(len(blocks),"guides",len(allowed),"blocks",Counter(r[4] for r in output))
    assert all(r[4]=="ran" for r in output)
if __name__=="__main__":run()
