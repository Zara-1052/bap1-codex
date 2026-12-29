"""Run the two read-only historical GEO computations against retained files.
The only writes are the redirected measurement tables inside the R branch."""
import hashlib,os,sys,types,traceback
from pathlib import Path
research=Path("..").resolve()
study=research/"reviews/mixture_critique"
os.environ.update(RESEARCH=str(research),WORK=os.environ.get("BAP1_WORK","/data2/codex/work"),REVIEW=str(study))
sys.path.insert(0,str(study))
sys.dont_write_bytecode=True
import pandas as pd
target=Path("verification/rna/iterations/62_geo")
target.mkdir(parents=True,exist_ok=True)
versions=[("qc","logs/initial_qc.py"),("confirmed_qc","geoqc.py")]
def save(rows,name):
    path=target/(label+"_"+name)
    table=pd.DataFrame(rows)
    table.to_csv(path,sep="\t",index=False,float_format="%.12g")
    print(path,len(table),flush=True)
    return table
for label,script in versions:
    text=(study/script).read_bytes()
    digest=hashlib.sha256(text).hexdigest()
    assert digest in (study/f"logs/{label}.log").read_text().splitlines()[1]
    module=types.ModuleType(label)
    exec(compile(text,label+".py","exec"),module.__dict__)
    module.save=save
    if label=="qc":
        values=module.deposited()
        try:
            module.test(values)
        except TypeError as error:
            assert "agg function failed" in str(error)
            traceback.print_exc()
        else:
            raise AssertionError("Expected a mixed text/number aggregation error")
    else:
        module.test(values)
for line in (study/"logs/initial_qc_checksums.txt").read_text().splitlines():
    digest,path=line.split()
    for label,script in versions:
        product=target/(label+"_"+Path(path).name)
        assert hashlib.sha256(product.read_bytes()).hexdigest()==digest
    print(Path(path).name,digest,"both exports identical")
