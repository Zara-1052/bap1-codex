"""Verify both portable exporters on the historical seeded rows.

Run with astra Python -B in research/R. Keep every path used by the
exporters in a fresh verification folder. No external source reads.
The eight real controls and regenerated 56a target order are local.
"""
import os,sys,csv,shutil,tempfile,contextlib,hashlib,json,subprocess
from pathlib import Path
from zipfile import ZipFile
base=Path.cwd().parent
source=base/'investigations/direction'
stages=Path("56_direction/tables")
root=Path("verification/external/iterations/56_software").absolute()
root.mkdir(exist_ok=True)
attempt=Path(tempfile.mkdtemp(dir=root,prefix="fixtures_"))
os.environ.update(RESEARCH=str(base),WORK="/data2/codex/work",REPOS="/data2/codex/repos")
sys.path.insert(0,str(base/"code/core"))
script=(source/"test_export.py").read_text()
status=(base/"logs/direction_export_verify.log").read_text()
assert hashlib.sha256(script.encode()).hexdigest() in status
with open("verification/external/56b_synthetic.tsv") as f:
    expected={x["sample"]:x["records_sha256"] for x in csv.DictReader(f,delimiter="\t")}
for step in ['initial','current']:
    folder=attempt/step
    kit=folder/"external_check"
    kit.mkdir(parents=True)
    for name in ("sites.tsv.gz","panel.json"):
        shutil.copyfile(stages/name,kit/name)
    historical=source/("earlier/extract_first.py" if step=="initial" else "external_check/extract.py")
    shutil.copyfile(historical,kit/"extract.py")
    identifier=hashlib.sha256((kit/"extract.py").read_bytes()).hexdigest()
    print(step,identifier)
    if step=="current":assert identifier in status
    # Only a template comparison reads the historical Parquet. The
    # exporter itself receives the regenerated order and fixture rows.
    path=folder/"test_export.py"
    path.write_text(script)
    ns=dict(__file__=str(path),__name__="fixture")
    sys.modules.pop("extract",None)
    exec(compile(script,str(path),"exec"),ns)
    ns["BASE"]=source
    ns["TemporaryDirectory"]=lambda **kwargs:contextlib.nullcontext(str(folder))
    assert ns["SCRIPT"].is_relative_to(folder)
    if step=="initial":
        try:
            ns["run"]()
        except subprocess.CalledProcessError as failure:
            assert failure.returncode==1 and not (folder/"simulated.zip").exists()
            label=ns["extract"].template()[0]["libraries"][0]
            first=next(folder.glob(label["prefix"]+"_CpG.*"))
            try:
                ns["extract"].collect(label,first,ns["extract"].template()[1],211420)
            except ValueError as error:
                assert "100.00" in str(error)
                print("first recorded parse error",error)
            else:
                raise AssertionError("first version should reject the fixture")
        else:
            raise AssertionError("missing earlier parsing error")
    else:
        ns["run"]()
        with ZipFile(folder/"simulated.zip") as f:
            received=json.loads(f.read("manifest.json"))
            for row in received["libraries"]:
                sample=row["sample"]
                assert expected[sample]==row["records_sha256"]
                assert hashlib.sha256(f.read(sample+".bin")).hexdigest()==expected[sample]
                print(sample,"R and original exporter bytes agree")
print(attempt)
