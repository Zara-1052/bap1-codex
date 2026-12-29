# From research/R with the astra interpreter, -B and private TMPDIR.
# Document tools only. No remote client, original writes or output flags.
from pathlib import Path
from hashlib import sha256
from collections import defaultdict
import csv, os, shutil, sys, tempfile, subprocess

project=Path.cwd()
reference=project.parent
evidence=project/'verification/core/catalog'
root=Path(tempfile.mkdtemp(prefix='catalog_',dir=os.environ['TMPDIR']))
catalog=reference/'notebook/Catalog'
originals=defaultdict(list)
with (catalog/'Inventory.tsv').open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
        originals[row['original']].append(row)
print('Archive members',len(originals),'scratch',root,flush=True)
paths={}
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def copy_input(source,target):
    assert target.is_relative_to(root) and '..' not in target.parts
    assert not target.exists()
    target.parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(source,target)

# The inventory describes the vault before the later discussion
# materials and the rearrangement of the remote research tree. Source
# selection uses its path list, never the saved document copy as input.
for name,rows in originals.items():
    source=reference/name.removeprefix('research/')
    if name=='discussion/README.md':
        source=reference/'codex/discussion/README.md'
    checksum=digest(source)
    assert all(row['sha256']==checksum for row in rows),name
    paths[name]=source.relative_to(reference).as_posix()
    copy_input(source,root/name)
print('Resolved',len(paths),'input files at recorded hashes',flush=True)

# Independent membership, exact byte reconstruction, and source line
# linkage for headings, figures and historical copies, including parts.
spans=[]
included=set()
for name,rows in originals.items():
    if rows[0]['collection'].startswith('delete/'):
        assert len(rows)==1
        original=rows[0]['canonical_original']
        assert originals[original][0]['sha256']==rows[0]['sha256']
        continue
    data=(root/name).read_bytes()
    lines=data.splitlines(keepends=True)
    accumulated=b''
    for item in rows:
        copy=item['copy']
        content=(reference/'notebook'/copy).read_bytes()
        if item['first_line']:
            a,b=int(item['first_line'])-1,int(item['last_line'])
            assert b''.join(lines[a:b])==content,copy
        start=len(accumulated)
        accumulated+=content
        assert copy not in included
        included.add(copy)
        spans.append([copy,paths[name],item['first_line'],item['last_line'],start,len(accumulated),
                      sha256(content).hexdigest(),item['sha256']])
    assert accumulated==data,name
print('Reassembled',len(spans),'parts,',sum(len(v)>1 for v in originals.values()),'split files',flush=True)
with (evidence/'parts.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['copy','source','first_line','last_line','start','end_exclusive','part_hash','original_hash'])
    w.writerows(spans)
with (evidence/'paths.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['vault','source','sha256','canonical','collection','retained_parts'])
    for name,source in paths.items():
        rows=originals[name]
        role=rows[0]['collection']
        w.writerow([name,source,rows[0]['sha256'],rows[0]['canonical_original'],role,
                    0 if role.startswith('delete/') else len(rows)])

# Run only the inspected local checks on a private copy, without any
# create option. collect.py re-derives classification, split boundaries,
# links and inventory. package.py recomputes topic assignment and byte
# ranges. Neither needs the former upload folder or any service.
dest=root/'research/notebook'
shutil.copytree(reference/'notebook',dest)
assert digest(dest/'Catalog/collect.py')=='d7ee4ce561ca0c2aeea759edeaa8894a90b04a7b8b69492f310d5818590f4cfd'
assert digest(dest/'Catalog/Packaging/package.py')=='6f78251882b28ed15c5825c7ef71c63e5f9d64e9643ba14e1e6b988ed1b505ee'
for command in [['research/notebook/Catalog/collect.py','--verify'],
                ['research/notebook/Catalog/Packaging/package.py']]:
    print('Local isolated check',*command,flush=True)
    subprocess.run([sys.executable,'-I','-B',*command],cwd=root,check=True)
