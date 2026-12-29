"""Run from research/R. Separate exact program identity from surviving
operation evidence, including checks whose code was replaced in place.
Requires versions.py and the central coverage table. Reads no secrets.
"""
from pathlib import Path
import csv,collections,re,hashlib,gzip
folder=Path('verification/core/history')
def read(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter='\t'))
def write(file,cols,rows):
    with (folder/file).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(cols.split())
        w.writerows(rows)
ledger=collections.defaultdict(list)
for n,row in enumerate(read(Path('verification/coverage.tsv')),2):
    ledger[row['source']].append((n,row))

# SHA-256 values for exact, independently reversed edits are recorded
# in the individual studies. Use both digest columns in the strand audit.
known={}
for t in read(Path('verification/external/iterations/56sa/source_versions.tsv')):
    if t['logged']==t['recovered']:
        known[t['logged']]='verification/external/iterations/56sa/source_versions.tsv'
for t in read(Path('verification/contacts/31q9_patches.tsv')):
    known[t['sha256']]='verification/contacts/31q9_patches.tsv'

for t in read(folder/'edit_receipts.tsv'):
    if t['same']=='True':
        assert t['logged']==t['restored']
        known[t['logged']]='verification/core/history/edit_receipts.tsv'

# External programs may be accessible under an exact source path in the
# original trace. Only the documented lab locations are permitted.
places=('/data2/rs_256/','/data2/codex/repos/','/data2/codex/work/retained/')
external={'step10_k119ub_abc_correlation.R':'reviews/audit_contacts/abc.py',
          'step6_delta_abc.py':'reviews/audit_contacts/abc.py',
          'step7_rnaseq_integration.py':'reviews/audit_contacts/abc.py',
          'color2.py':'investigations/architecture/code/public.sh',
          'cpg.sh':'investigations/architecture/code/public.sh',
          'hickit_pairs_to_con.sh':'investigations/architecture/code/public.sh',
          'loops.R':'paper/current_paths.patch','raw_maps.py':'paper/current_paths.patch',
          'k27ac_contact_scatter.py':'reviews/audit_contacts/anchors.py',
          'run_loops_fast.R':'reviews/paper_versions/run.sh'}
traces=read(folder/'versions.tsv')
details=[]
counts=collections.defaultdict(set)
for r in traces:
    original=r['inferred_path']
    h=r['sha256']
    detected=r['status']
    where=r['located']
    matched=detected!='hash only'
    live=''
    if matched:
        source=where if where in ledger else original
    else:
        source=original
    if original=='verification/tables.py':source=r['first_log']
    if detected=='hash only' and original.startswith('/'):
        source=external[Path(original).name]
        if original.startswith(places):
            p=Path(original)
            assert '..' not in p.parts
            if p.is_file():
                live=hashlib.sha256(p.read_bytes()).hexdigest()
                detected='verified lab input' if h==live else 'different lab revision'
                matched=h==live
                where=original
    if not matched and h in known:
        where=known[h]
        detected='verified reconstruction'
        matched=True
    if source not in ledger and original in ledger:source=original
    if source not in ledger:
        # Bulk logs include generated launch files and vendor wrappers.
        # Preserve the first observable context for readers.
        source=where if where in ledger else ''
    linked=ledger.get(source,[])
    ids=','.join(str(z[0]) for z in linked)
    section=' | '.join(dict.fromkeys(r['section'] for _,r in linked))
    counts[detected].add(h)
    details.append([original,h,r['receipts'],r['first_log'],r['first_line'],
                    detected,matched,where,live,source,ids,section])
header='trace_name sha256 occurrences sample_log line resolved identity_checked place current_external_digest responsibility_source ledger_rows sections'
write('locations.tsv',header,details)
write('unavailable_versions.tsv',header,[row for row in details if not row[6]])
print('Distinct digests by evidence. A digest may occur under several names.')
for k,d in counts.items():print(k,len(d))
print('Missing exact identity',len(set(v[1] for v in details if not v[6])))
print('Without a current source link',len([x for x in details if not x[9]]))
for x in [x for x in details if not x[9]][:16]:print(x[0],x[3])
print('Different lab revisions',sum(r[5]=='different lab revision' for r in details))

# The historical version record has one row per earlier program blob
# whose byte stream is absent from the present source tree. These are
# static comparisons unless the cited result records a separate run.
sources=read(folder/'program_history.tsv')
early={r['object']:r for r in sources if not r['same_bytes_now']}
merged={}
for name in ['core','rna','contacts','chromatin']:
    for r in read(Path('verification',name,'history_review.tsv')):
        obj=r['object']
        assert obj in early and obj not in merged,obj
        assert early[obj]['example_path']==r['source']
        assert Path(r['section']).exists() and Path(r['evidence']).exists(),r
        t=early[obj]
        merged[obj]=[r['source'],obj,t['sha256'],t['logs'],r['difference'],
                     r['section'],r['evidence'],r['status']]
write('reviewed_versions.tsv','source object sha256 n_logs difference section evidence status',sorted(merged.values()))
print(len(merged),'of',len(early),'earlier program objects separately reviewed')
if set(merged)!=set(early): print('Still to review',len(set(early)-set(merged)))
