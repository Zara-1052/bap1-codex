"""From research/R use astra Python -B. Test the advertised local starting points.
Each example has a new directory. Stage only its R files and stated inputs.
This is a verification experiment using the EC2 R installations. It does not
test another operating system or require an installed scientific pipeline.
"""
from pathlib import Path
from collections import Counter
import os, csv, gzip, hashlib, tempfile, subprocess, shutil
import fitz
root=Path.cwd()
dest=root/"verification/core/reading"
private=Path(os.environ["TMPDIR"])
assert private.resolve().is_relative_to(Path("/data2/bap1-r"))
assert shutil.disk_usage(private).free>49*1024**3
trial=Path(tempfile.mkdtemp(prefix="reader_",dir=private))
evidence=dest/trial.name
evidence.mkdir()
print("Results",evidence.relative_to(root),flush=True)
print("Fresh working copies",trial,flush=True)
mariner=Path("/data2/codex/work/environments/mariner_env/bin")
cleave=Path("/home/ubuntu/miniconda3/envs/cleave/bin")

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def save(name,cols,rows):
    with (evidence/name).open("w") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(cols.split())
        writer.writerows(rows)
def files(folder,names):
    return [str(Path(folder)/item) for item in names.split()]
def rendered(file):
    with fitz.open(file) as pdf:
        return [(page.get_text(),hashlib.sha256(page.get_pixmap(matrix=fitz.Matrix(2,2)).samples).hexdigest())
                for page in pdf]

# A fixed reading test, intentionally separate from analysis. Files such as
# the two 79 ZIPs retain their location one directory above the R root.
data09=["08_pool_models/tables/designs.rds","07_regional_counts/historical/adult_genes_records.tsv.gz",
        "07_regional_counts/tables/adult_genes.rds","09_endpoint_effects/tables/adult_genes_effects.tsv.gz"]
data14=files("10_rna/tables","""adult_te_genes.tsv adult_te_age_sex_adjusted_genes.tsv
    public_rnaseq_biology.tsv salmon_p12_adjusted_normalized_counts.tsv salmon_p12_adjusted_genes.tsv""")
data14+=["14_perturbations/tables/published_gene_sets"+s+".tsv" for s in ["","_parent_id","_verified","_strict"]]
data48=["01_measurements/tables/evoc_samples.tsv","03_regions/tables/ub.tsv.gz",
        "10_rna/tables/public_rnaseq_biology.tsv","10_rna/tables/salmon_joint_unadjusted_normalized_counts.tsv"]
data48+=files("48_inside_genes/tables","four_genes.rds four_dna.rds control_centers.tsv.gz")
data48+=["29_polycomb/tables/four_groups/retained/methyl_disjoint_"+s+"_weights.tsv.gz"
         for s in ("main","genes","control_A","control_B")]
data79=[r["file"] for r in table(root/"79_same_sites/tables/local_inputs.tsv")]
data79+=files("79_same_sites/regions","Ac.bed CpGs.tsv.gz KR.bed assignments.tsv windows.tsv.gz")
data88=files("88_maturation/tables","""figure_windows.rds figure_weights.rds chromosome_draws.rds
       figure_ids.tsv extended_levels.tsv figure_values.tsv figure_samples.tsv extended_changes.tsv
       extended_bounds.tsv extended_sums.tsv.gz cg_assignments.tsv.gz cg_bounds.tsv
       cac_assignments.tsv.gz cac_bounds.tsv conditional_assignments.tsv conditional.tsv""")
data96=files("38_gene_contacts/tables","genes.rds scale_input.rds grid.rds libraries.tsv")
examples=[
  ("09c",mariner,["09_endpoint_effects/section_09c_equivalence.R"],data09),
  ("14c",cleave,["14_perturbations/section_14c_directions.R"],data14),
  ("48cd",mariner,files("48_inside_genes","""section_48c_RNA_check.R section_48d_four_histone_groups.R
                            historical/section_48d2_undefined_shares.R"""),data48),
  ("79hi",mariner,files("79_same_sites","section_79h_laptop.R section_79i_from_bed.R"),data79),
  ("88m18",mariner,["88_maturation/section_88m18_portable_checks.R"],data88),
  ("96gd",mariner,files("96_gene_development","""section_96gd01_fixed_fifths.R section_96gd02_age_changes.R
                         section_96gd03_age_figure.R section_96gd04_amount_balance.R"""),data96)]
imports=table(root/"verification/core/imports.tsv")
checks,inventory,attempts=[],[],[]
for label,prefix,sections,inputs in examples:
    folder=trial/label
    work=folder/"research/R"
    work.mkdir(parents=True)
    scratch=folder/"temporary"
    scratch.mkdir()
    dependencies=set(sections)
    while True:
        helpers={r["path"] for r in imports if r["script"] in dependencies}
        if helpers.issubset(dependencies):break
        dependencies.update(helpers)
    selected=sorted(dependencies)+inputs
    assert len(set(selected))==len(selected)
    for rel in selected:
        reference=root/rel
        path=work/rel
        assert path.resolve().is_relative_to(folder/"research") and not path.exists()
        path.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(reference,path)
        assert sha(reference)==sha(path)
        inventory.append([label,"script" if rel in dependencies else "input",rel,path.stat().st_size,sha(path)])
    save("inputs.tsv","example type path bytes sha256",inventory)
    before={p.resolve():sha(p) for p in (folder/"research").rglob("*") if p.is_file()}
    env={"PATH":str(prefix)+":/usr/bin:/bin","HOME":str(scratch),"TMPDIR":str(scratch),
         "XDG_CACHE_HOME":str(scratch/"cache"),"LANG":"C.UTF-8","TZ":"Etc/UTC",
         "BAP1_WORKERS":"1","RETICULATE_PYTHON":str(scratch/"absent"),
         "BAP1_WORK":str(scratch/"no_work"),"BAP1_REPOS":str(scratch/"no_repos"),
         "LAB_2":str(scratch/"no_lab"),"UV_OFFLINE":"1","RETICULATE_USE_MANAGED_VENV":"no",
         "OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}
    print(label,len(inputs),"data inputs,",len(dependencies),"R files",flush=True)
    for script in sections:
        logfile=evidence/(Path(script).stem+".log")
        with logfile.open("w") as f:
            print(prefix/"Rscript",script,file=f,flush=True)
            proc=subprocess.run([prefix/"Rscript",script],cwd=work,env=env,stdout=f,stderr=subprocess.STDOUT)
            print("exit",proc.returncode,file=f)
        attempts.append([label,script,proc.returncode,str(logfile.relative_to(root))])
        save("commands.tsv","example section exit log",attempts)
        print(script,"exit",proc.returncode,flush=True)
        if proc.returncode: break
    else:
        assert all(sha(path)==key for path,key in before.items())
        observed=sorted(p for p in work.rglob("*") if p.is_file() and p.resolve() not in before)
        if label=="88m18":assert not observed
        else:assert observed
        for path in observed:
            rel=path.relative_to(work)
            saved=root/rel
            same="missing comparator"
            if saved.is_file():
                same="bytes" if sha(path)==sha(saved) else "different"
                if same=="different" and path.suffix==".gz" and gzip.decompress(path.read_bytes())==gzip.decompress(saved.read_bytes()):
                    same="decompressed bytes"
                if same=="different" and path.suffix==".pdf" and rendered(path)==rendered(saved):
                    same="text and rendered pixels"
            checks.append([label,str(rel),sha(path),sha(saved) if saved.is_file() else "",same])
        save("outputs.tsv","example file fresh_sha256 saved_sha256 agreement",checks)
        print(label,Counter(r[-1] for r in checks if r[0]==label),flush=True)
assert all(x[2]==0 for x in attempts),attempts
assert all(x[-1] in ["bytes","decompressed bytes","text and rendered pixels"] for x in checks)
print("All isolated runs complete",len(attempts),"sections",len(checks),"outputs")
