"""Run from research/R with astra Python and -B. Resolve local log records.
Never check out a file, write a Git index, or execute an archived program.
Hashes printed in bulk source listings establish availability, not execution.
"""
from pathlib import Path
from collections import Counter,defaultdict
import os,sys,subprocess,csv,hashlib,gzip,re
root=Path.cwd()
record=root.parent
folder=root/'verification/core/history'
def table(path):
    with (root/'verification'/(path+'.tsv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def file_table(name,columns,rows):
    path=folder/name
    fmt=gzip.open if name.endswith('.gz') else open
    with fmt(path,'wt',newline='',encoding="utf-8") as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)
def git(*args,stdout=None):
    command=['git','--no-pager','--no-optional-locks','-C',str(record),*args]
    if stdout:return subprocess.Popen(command,stdin=subprocess.PIPE,stdout=stdout)
    return subprocess.check_output(command).decode(errors='replace')

reference=table('reference_files')
inventory=table('source_inventory')
paths={r['source']:r['sha256'] for r in reference}
by_digest=defaultdict(list)
for r in reference:
    if r['sha256']:by_digest[r['sha256']].append(r['source'])
programs={r['source']:r['sha256'] for r in inventory}
extensions=re.compile(r'\.(?:R|py|mjs|js|sh|cpp|cc|c|h|hpp|bash|awk|pl|mm|metal|patch|diff|html\.in)(?:\.txt|\.preaudit|\.halfpair|\.old)?$',re.I)
log_hash=re.compile(r'^([0-9a-f]{64})[ \t]+[*]?(.{1,440})$')
mentions=[]
per_digest=defaultdict(set)
# Relative paths in the historical logs can refer to a study or
# a repository-root-relative name. No matching by basename alone.
def resolve(log,plain):
    explicit=plain.split('research/')[-1].removeprefix('./')
    here=Path(log)
    for parent in [Path(),*here.parents]:
        if explicit.startswith('/') or '..' in Path(explicit).parts: break
        guess=(parent/explicit).as_posix()
        if guess in paths:return guess
    return explicit

for r in reference:
    log=r['source']
    if not log.endswith(('.log','.err','.out')):continue
    for i,line in enumerate((record/log).read_text(errors='replace').splitlines(),1):
        hit=log_hash.match(line)
        if not hit or not extensions.search(hit[2]):continue
        h,version=hit.groups()
        target=resolve(log,version)
        mentions.append((log,i,target,h))
        per_digest[h].add(log)

# Only scientific program blobs in the preserved, reachable record.
# rev-list gives a path example for each object, not its unique ancestry.
objects=[]
reader=git('cat-file','--batch',stdout=subprocess.PIPE)
for line in git('rev-list','--objects','--all').splitlines():
    obj,_,path=line.partition(' ')
    if not path or not (extensions.search(path) or Path(path).name=='Makefile'):continue
    reader.stdin.write((obj+'\n').encode()); reader.stdin.flush()
    head=reader.stdout.readline().decode().split()
    if len(head)!=3:raise ValueError(head)
    kind,size=head[1],int(head[2])
    data=reader.stdout.read(size)
    assert reader.stdout.read(1)==b'\n' and len(data)==size
    if kind!='blob':continue
    h=hashlib.sha256(data).hexdigest()
    stored=by_digest.get(h,[])
    objects.append([path,obj,h,size,len(per_digest.get(h,[])),path in stored,
                    stored[0] if stored else ''])
reader.stdin.close()
assert reader.wait()==0
file_table('program_history.tsv','example_path object sha256 bytes logs current_path same_bytes_now',objects)
from_history={t[2]:t for t in objects}
print('Reachable program versions',len(objects),'no current bytestream',sum(not t[-1] for t in objects),flush=True)

# Establish whether an untracked wrapper or earlier edit was actually
# retained in this project's isolated comparisons. A mention of a hash
# is listed separately from recovery of the bytes themselves.
missing={h for h in per_digest if h not in by_digest}
replay=defaultdict(list)
citation=defaultdict(list)
identifiers=re.compile(rb'(?<![a-f0-9])[a-f0-9]{64}(?![a-f0-9])')
# A reference string can appear in an invocation, as a table value, or
# in a failed comparison. That alone cannot authenticate program bytes.
for base in ('verification','logs'):
    for path in sorted((root/base).rglob('*')):
        if path.is_relative_to(folder) or not path.is_file() or path.is_symlink():continue
        if path.stat().st_size>12_000_000:continue
        if path.suffix.lower() not in ('.r','.sh','.cpp','.py','.tsv','.txt','.log','.md','.sha256','.json','.diff','.patch'):continue
        data=path.read_bytes()
        if extensions.search(path.name) or path.suffix=='.txt':
            h=hashlib.sha256(data).hexdigest()
            if h in missing:replay[h].append(path.relative_to(root).as_posix())
        for b in set(identifiers.findall(data)):
            h=b.decode()
            if h in missing:citation[h].append(path.relative_to(root).as_posix())
matches=[]
states=Counter()
seen=defaultdict(list)
for log,i,expected,h in mentions:
    stored=by_digest.get(h,[])
    if expected in stored:
        status='same path'
        resolved=expected
    elif stored:
        status='same bytes in research'
        resolved=stored[0]
    elif h in from_history:
        status='reachable Git blob'
        resolved=from_history[h][0]
    elif h in replay:
        status='replay copy'
        resolved=replay[h][0]
    else:
        status='hash only'
        resolved=''
    states[status]+=1
    matches.append([log,i,expected,h,status,resolved])
    seen[expected,h,status,resolved].append((log,i))
file_table('receipts.tsv.gz','log line inferred_path sha256 status located',matches)
summary=[]
for (expected,h,status,resolved),links in sorted(seen.items()):
    blob=from_history[h][1] if h in from_history else ''
    summary.append([expected,h,status,resolved,len(links),len(per_digest[h]),links[0][0],links[0][1],
                    blob,' | '.join(replay[h]),' | '.join(citation[h][:4])])
file_table('versions.tsv','inferred_path sha256 status located receipts n_logs first_log first_line object replay reference_in_R',summary)
print('Receipt lines',len(mentions),dict(states))
print('Unique receipt hashes',len(per_digest),'outside tree',len(missing))
print('Earlier exact bytes by type',Counter(row[2] for row in summary))
unavailable={row[1] for row in summary if row[2]=='hash only'}
print('No matching bytes',len(unavailable),'of which mentioned in the R project',sum(bool(citation[h]) for h in unavailable))
print('Distinct program blobs in git only, by study',Counter('/'.join(row[0].split('/')[:2])
      for row in objects if not row[-1]).most_common(25))
