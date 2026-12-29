# verification/chromatin/replay_29sp20.py
# Offline, isolated replays of five captured source programs and their
# corrected runs. Use the astra interpreter from research/R. One fresh
# private destination per invocation. All source data stay read-only.
import os, io, csv, contextlib, importlib.util, hashlib, gzip, traceback, warnings, shutil, sys
from pathlib import Path
import numpy as np, pandas as pd
from replay_29_panels import retained_panels, P, W

receipt = Path("verification/chromatin/29sp20") / os.getenv("BAP1_EARLY_CHECK", "run1")
receipt.mkdir(parents=True, exist_ok=False)
scratch = retained_panels("genes_link external_response joint regional_grid regional_measures "
      "events fragment_quant raw_stats age_scores age_interaction k36_six side_evidence "
      "specificity specificity_panel laas_windows gene_timing gene_locations "
      "zic_rna k36_sensitivity k36_uniform quiet_rna")
for name,folder in (("fragment_quant","DEST"),("specificity_panel","FOLDER")):
    path = scratch/(name+".py")
    old = path.read_text()
    call = folder+".mkdir(exist_ok=True)"
    assert old.count(call)==1
    path.write_text(old.replace(call,"assert "+folder+".is_dir()"))
print("Private location", scratch, "receipts", receipt)
print(sys.version, np.__version__, pd.__version__)
# Only these two files are read through a shared pointer that also
# receives writes. Copy them before pointing it to the fresh directory.
original = W/"retained/polycomb/specificity"
public = scratch/"public"
public.mkdir()
for file in ("GSE223486_RNAseq_counts.csv.gz","regions.parquet"):
    shutil.copyfile(original/file,public/file)
# Quiet counts have their own scratch destinations, empty on first pass.
rna = scratch/"rna"
rna.mkdir()
launches=[]
products=[]
def sha(path):
    if path.suffix==".gz":
        with gzip.open(path,"rb") as stream:
            return hashlib.file_digest(stream,"sha256").hexdigest()
    return hashlib.sha256(path.read_bytes()).hexdigest()

def replay(label,name,source,entry,expected=None):
    active=scratch/label
    active.mkdir()
    log=(P/"logs"/(label+".log")).read_text().splitlines()
    key=sha(source)
    assert any(line.startswith(key+" ") and line.endswith("/"+name+".py") for line in log)
    assert next(line for line in log if line.startswith("run ")).strip().endswith("/"+name+".py")
    assert log[-1].startswith("exit "+("1" if expected else "0")+" ")
    print("Testing",label,name,key,flush=True)
    file=active/(name+".py")
    shutil.copyfile(source,file)
    spec=importlib.util.spec_from_file_location("early_"+label,file)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    def save(d, path, **kw):
        d.to_csv(active/path.name,sep="\t",index=False,na_rep="NA",**kw)
    module.write=save
    if name=="laas_windows" or name=="k36_uniform":
        module.FOLDER=public
    if name=="quiet_rna":
        module.FOLDER=rna
    status="succeeded"
    with (receipt/(label+".log")).open("x") as output:
        with contextlib.redirect_stdout(output),contextlib.redirect_stderr(output):
            with warnings.catch_warnings(record=True) as messages:
                warnings.simplefilter("always")
                try:
                    getattr(module,entry)()
                except Exception as err:
                    if expected is None or type(err).__name__!=expected:
                        raise
                    status=type(err).__name__
                    traceback.print_exc(file=output)
                    if isinstance(err,KeyError):
                        assert log[-2]==traceback.format_exception_only(err)[0].strip()
                    if label=="k36_uniform":
                        for sentence in log[-7:-1]:
                            if sentence.strip():
                                assert sentence.strip() in str(err)
                    if label=="laas_windows":
                        assert not (public/"public_windows.parquet").exists()
                else:
                    if expected:
                        raise AssertionError("Expected a preserved stop")
            for w in messages:
                print(w.category.__name__,str(w.message))
    dtype=sum(w.category is pd.errors.DtypeWarning for w in messages)
    if name=="quiet_rna":
        assert dtype == int(label=="verified_quiet_rna")
        assert len(list(rna.glob("*_window.parquet")))==14
        for path in sorted(rna.iterdir()):
            previous=original/path.name
            assert sha(path)==sha(previous)
    files=list(active.glob("*.tsv*"))
    if label=="laas_windows_mus":
        files.append(public/"public_windows.parquet")
    for f in sorted(files):
        if f.suffix==".parquet":
            result=original/f.name
        elif label=="location_six" and f.name.startswith("gene_rematch"):
            result=P/"earlier/gene_separate"/f.name
        else:
            result=P/"results"/f.name
        a,b=sha(f),sha(result)
        products.append(dict(label=label,file=f.name,computed=a,archived=b,identical=a==b,
                             reference=str(result.relative_to(P)) if P in result.parents else "specificity/"+f.name))
    launched=dict(label=label,source=str(source.relative_to(P)),sha256=key,status=status,
                  dtype_warnings=dtype,products=len(files))
    launches.append(launched)
    print(launched,flush=True)
    pd.DataFrame(launches).to_csv(receipt/"launches.tsv",index=False,sep="\t")
    pd.DataFrame(products).to_csv(receipt/"products.tsv",index=False,sep="\t")

code=P/"code"
logs=P/"logs"
replay("specificity","specificity",logs/"specificity_initial.py.txt","main","KeyError")
replay("specificity_init_hold","specificity",code/"specificity.py","main")
replay("laas_windows","laas_windows",logs/"laas_windows_initial.py.txt","main","AssertionError")
replay("laas_windows_mus","laas_windows",code/"laas_windows.py","main")
replay("k36_uniform","k36_uniform",logs/"k36_uniform_first.py.txt","run","AssertionError")
replay("uniform_select_recheck","k36_uniform",code/"k36_uniform.py","run")
replay("location_check","gene_locations",logs/"location_initial.py.txt","run","KeyError")
replay("location_six","gene_locations",P/"earlier/gene_separate/gene_locations.py","run")
replay("location_both","gene_locations",code/"gene_locations.py","run")
assert not list(rna.iterdir())
replay("verified_quiet_rna","quiet_rna",logs/"quiet_rna_first.py.txt","main")
# The historical second pass reuses just the 14 new BAM counts after
# checking ordered identities, sizes and hashes in the revised loader.
replay("quiet_rna_cast","quiet_rna",code/"quiet_rna.py","main")
print("Finished",len(launches),"versions,",sum(x["identical"] for x in products),"of",len(products),"products matched.")
for row in products:
    if not row["identical"]:print(row)

