"""Run in research/R with astra -B and mariner R on PATH.
Recheck three current study texts against the outputs of prior runs.
Use a private scratch replay with new output files. Only input locations
in the temporary workspace point at project files.
"""
from pathlib import Path
import os,tempfile,hashlib,csv,subprocess,fitz,shutil
base=Path.cwd()
tmp=Path(os.environ["TMPDIR"])
assert tmp.resolve().is_relative_to(Path("/data2/bap1-r"))
work=Path(tempfile.mkdtemp(prefix="refresh_",dir=tmp))
proof=Path("verification/core/reading")/work.name
proof.mkdir()
print("Evidence",proof,"workspace",work,flush=True)
for stem in ["shared","01_measurements","02_chromatin_signals","03_regions",
             "06_reported_regions","08_pool_models","10_rna","15_cell_identity",
             "45_acquisition","56_direction"]:
    (work/stem).symlink_to(base/stem,target_is_directory=True)
a=Path("47_progression")
b=Path("58_evoc")
for d in [a/"tables",b]:
    (work/d).mkdir(parents=True)
for location in [a/"directions.R",a/"pool_uncertainty.R",a/"measurements"]:
    (work/location).symlink_to(base/location)
for name in ["release_comparison.tsv.gz","genes_mc.tsv.gz","genes_hmc.tsv.gz","reference_signal.tsv.gz",
             "pools.tsv","switch_quintile_ids.tsv.gz","matched_dna.rds","rankings.rds","switch_quintiles.tsv.gz",
             "second_study_libraries.tsv.gz","second_study_effects.tsv"]:
    f=a/"tables"/name
    assert f.is_file(),f
    (work/f).symlink_to(base/f)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for stem in [a/"section_47l_early_responders.R",a/"section_47s_activity_figure.R",b/"section_58a_expected_sums.R"]:
    shutil.copyfile(stem,work/stem)
    log=proof/(stem.stem+".log")
    with log.open("w") as f:
        print("Rscript",stem,file=f)
        print(digest(work/stem),"",stem,file=f,flush=True)
        result=subprocess.run(["Rscript",str(stem)],cwd=work,stdout=f,stderr=subprocess.STDOUT)
        print("exit",result.returncode,file=f)
    print(stem,result.returncode,flush=True)
    if result.returncode:raise ValueError(log)
def render(p):
    with fitz.open(p) as pdf:
        return [(page.get_text(),page.get_pixmap(matrix=fitz.Matrix(2,2)).samples) for page in pdf]
records=[]
for d in (a/"tables",a/"figures",b/"request"):
    for file in sorted((work/d).iterdir()):
        if file.is_symlink():continue
        old=file.relative_to(work)
        status="identical bytes" if digest(file)==digest(old) else "changed"
        if old.suffix==".pdf" and render(old)==render(file):status="identical rendering"
        records.append([str(old),digest(old),digest(file),status])
        print(old,status)
with (proof/"repeated.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow("file saved_sha256 repeat_sha256 status".split())
    w.writerows(records)
assert len(records)==14 and all(t[-1]!="changed" for t in records)
