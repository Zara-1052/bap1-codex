"""From research/R with astra Python   python -B verification/rna/replay_62_record.py.
Only the inventory file path is virtualized. All original materials stay read-only.
A new empty path represents the absent inventory at the first historical check."""
from pathlib import Path
import os,sys,hashlib,traceback
study=Path("../reviews/mixture_critique").resolve()
root=Path("verification/rna/iterations/62_record").resolve()
root.mkdir(parents=True,exist_ok=True)
fresh=root/"inventory.tsv"
i=1
while fresh.exists():
    i+=1
    fresh=root/("inventory."+str(i)+".tsv")
sys.dont_write_bytecode=True
os.chdir(study)
for log,file in [("record","logs/initial_record.py"),("record_final","check_record.py")]:
    script=Path(file).read_text()
    recorded=Path("logs",log+".log").read_text().splitlines()
    digest=hashlib.sha256(script.encode()).hexdigest()
    assert digest in recorded[1]
    print(log,digest,flush=True)
    assert script.count("open('results/inventory.tsv','w')")==1
    assert script.count("Path(target).exists()")==1
    isolated=script.replace("open('results/inventory.tsv','w')","open(fresh,'w')")
    isolated=isolated.replace("Path(target).exists()","(fresh if target=='results/inventory.tsv' else Path(target)).exists()")
    try:
        exec(compile(isolated,file,"exec"),{"fresh":fresh})
    except ValueError as err:
        assert log=="record" and not fresh.exists() and "results/inventory.tsv" in str(err)
        traceback.print_exc()
    else:
        assert log=="record_final" and fresh.read_bytes()==Path("results/inventory.tsv").read_bytes()
        print("Final inventory matches byte for byte",fresh)
