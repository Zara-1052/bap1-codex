# From research/R   /data2/codex/work/environments/astra/bin/python -B verification/rna/restore_15_sources.py
# Restore the pre-correction source text identified by accession-style
# file hashes in the original logs. Never execute these earlier programs.
from pathlib import Path
from hashlib import sha256
import csv

root = Path("../investigations/cell_identity")
out = Path("verification/rna/iterations/history/cell_identity")
out.mkdir(parents=True,exist_ok=True)
def restore(label,changes):
    f=root/f"{label}.py"
    initial=root/f"logs/{label}_0.log"
    program=f.read_text()
    for changed,previous in changes:
        assert program.count(changed)==1
        program=program.replace(changed,previous)
    content=program.encode()
    hashed=sha256(content).hexdigest()
    receipt=initial.read_text().splitlines()[1].split()
    assert [hashed,f.name]==receipt
    path=out/f"{label}_0.py.txt"
    if path.exists():
        assert content==path.read_bytes()
    else:
        path.write_bytes(content)
    print(label,"matched",hashed)
    return dict(program=str(f),log=str(initial),record=path,sha256=hashed,current=sha256(f.read_bytes()).hexdigest())

results=[]
results.append(restore("reference",[(",keep_default_na=False","")]))
results.append(restore("panels",[(",keep_default_na=False",""),("(?:_20","(_20")]))
results.append(restore("flanks",[("adult_mutant_sum","adult_mut_sum")]))
ambient=(root/"ambient.py").read_text()
results.append(restore("ambient",[(ambient[ambient.index("\n# Composition-preserving"):],"")]))
sorted_text=(root/"sorted_chromatin.py").read_text()
previous="""p=p.loc[p.name.isin(targets)]
assert p.name.is_unique
print('Missing vM25 names',set(targets)-set(p.name))
"""
results.append(restore("sorted_chromatin",[(sorted_text[sorted_text.index("ids=atlas"):sorted_text.index("# Reference each signal")],previous)]))
with open("verification/rna/15_earlier_sources.tsv","x") as f:
    writer=csv.DictWriter(f,fieldnames=list(results[0]),delimiter="\t",lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
