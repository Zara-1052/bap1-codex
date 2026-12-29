# From research/R in astra run python -B verification/rna/check_flags.py
# Find explicit negative flags even when the study also has a successful
# follow-up. Never replace the failed comparison with the new result.
from pathlib import Path
from collections import Counter
import csv

root = Path('verification/rna')
with (root/'coverage.tsv').open() as handle:
    evidence = sorted({row['evidence'] for row in csv.DictReader(handle,delimiter='\t')})

# Separate numerical comparisons, deliberate tests of a rejected claim,
# and the optimizer's own status. These are different units of evidence.
known = {
    '29r_native.tsv': ('numerical sign at zero','29_within.md','29r_historical.tsv'),
    '65gg18e.tsv': ('optimizer status','65_gene_checks.md','65gg18e.tsv'),
    '65p14_nonconverged.tsv': ('nonconvergent spline','65_panels.md','65p14b_16_inputs.tsv'),
    '67_connected.tsv': ('field quoting','67.md','67_connected_fields.tsv'),
    '67p_rounding.tsv': ('rounded inputs','67.md','67p_records.tsv.gz'),
    '94c22_report.tsv': ('intermediate rounding','94_chipseeker.md','94c21b.tsv'),
    'history_introns.tsv': ('rejected equality test','history.md','history_introns.tsv')
}
for label,guide,record in known.values():
    assert (root/guide).is_file() and (root/record).is_file()

flag_names = ('pass','passed','pass_all','same_bits','ok','success')
counts = Counter()
files = Counter()
disagreements = []
for filename in evidence:
    source = Path(filename)
    assert source.exists() and source.stat().st_size > 0, filename
    if source.suffix != '.tsv':
        continue
    with source.open() as handle:
        data = csv.DictReader(handle,delimiter='\t')
        fields = [x for x in data.fieldnames if x.lower() in flag_names]
        if not fields:
            continue
        for row in data:
            for field in fields:
                value = row[field].lower()
                assert value in ('true','false','1','0','pass','fail'), (source,field,value)
                files[filename] += 1
                counts[field,value] += 1
                if value in ('true','1','pass'):
                    continue
                if source.name not in known:
                    raise ValueError('Review additional nonpassing flag',filename,data.line_num,row)
                label,guide,record = known[source.name]
                detail = ' / '.join(row[key] for key in ('table','field','component','model','derivative',
                         'input','relative','comparison','source','line','entry') if key in row)
                disagreements.append(dict(evidence=filename,line=data.line_num,field=field,observation=detail,
                    interpretation=label,guide=str(root/guide),followup=str(root/record)))
output = root/'flag_review.tsv'
with output.open('w') as handle:
    writer = csv.DictWriter(handle,fieldnames=list(disagreements[0]),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(disagreements)
print(len(evidence),'distinct evidence paths,',len(files),'TSVs with inspected flags.')
print('Flag values',dict(counts))
print('Nonpassing rows by interpretation',dict(Counter(row['interpretation'] for row in disagreements)))
print('Saved',len(disagreements),'records in',output)
