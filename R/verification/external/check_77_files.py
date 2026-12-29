"""Check the same local inventory, syntax and report links as final_check.py.
Run from research/R with the original astra interpreter. No report is rewritten.
"""
from pathlib import Path
import os,csv,subprocess,ast,re
root=Path('..').resolve()/'investigations/tet_reference'
dest=Path('verification/external')
work=Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
records=[]
for folder in ['downloads','retained']:
    for p in sorted((work/folder/'tet_reference').rglob('*')):
        if p.is_file():records.append((str(p),str(p.stat().st_size)))
with (root/'results/retained_files.tsv').open() as handle:
    previous=[(r['file'],r['bytes']) for r in csv.DictReader(handle,delimiter='\t')]
with (dest/'77_inventory.tsv').open('w') as handle:
    out=csv.writer(handle,delimiter='\t',lineterminator='\n')
    out.writerow(['file','bytes','prior_bytes','same'])
    new,old=dict(records),dict(previous)
    for p in sorted(set(new)|set(old)):
        out.writerow([p,new.get(p),old.get(p),new.get(p)==old.get(p)])
links=[]
for doc in sorted(root.glob('*.md')):
    for link in re.findall(r'\]\(([^)]+)\)',doc.read_text()):
        if not link.startswith('http'):
            links.append((doc.name,link,(root/link).exists()))
with (dest/'77_links.tsv').open('w') as handle:
    out=csv.writer(handle,delimiter='\t',lineterminator='\n')
    out.writerow(['source','target','exists'])
    out.writerows(links)
for p in (root/'code').glob('*.py'):ast.parse(p.read_text())
for p in (root/'code').glob('*.sh'):subprocess.run(['bash','-n',p],check=True)
print('Inventory',len(records),sum(int(size) for path,size in records),'bytes')
print('Local links',len(links),'missing',sum(not r[-1] for r in links))
print('Current Python and shell syntax checks complete')
assert records==previous
assert all(r[-1] for r in links)
