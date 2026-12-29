"""From research/R with astra -B. Explain negative fields in top-level
comparison tables in the five named branches. RNA also has a study-specific
flag_review.tsv. Intermediate attempts remain in their original locations.
"""
import csv,collections
from pathlib import Path
root=Path("verification")
# Each interpretation concerns the predicate named by its column, not
# a pass/fail grade for a whole program or biological conclusion.
known={
"core/regions.tsv":("Decimal decoder. No direction, threshold or rank changes.","core/region_precision.tsv"),
"dna/wald.tsv":("Numerical zero. The source solver restores the sign counts.","dna/solver.tsv"),
"dna/annotations.tsv":("Printed small probabilities read with different precision.","dna/annotation_tails.tsv"),
"external/44c.tsv":("Two decimal readers. Same cutoffs and memberships.","external/44c_replay.tsv"),
"external/46q_input_trace.tsv":("Same non-success status in both historical and fresh fits. Inspect the recorded gradient.","external/46q.tsv"),
"external/48fgh_decimal_comma.tsv":("Two integer IDs separated by a comma were interpreted as a decimal. Read as text.","external/48fgh.tsv"),
"external/70c.tsv":("Last-digit differences from archived values. Original local R repeat agrees.","external/70c_local.tsv"),
"external/97cf0106.tsv":("Fifteen values exceed the original relative bound. No decision changes. Reader version unresolved.","external/97cf_q_diagnostic.tsv"),
"chromatin/28_historical_failures_attempt1.tsv":("The first attempt lost the original exception type. Full text recovered separately.","chromatin/28_historical_failures.tsv"),
"chromatin/28_mapping_receipts.tsv":("Remapping selected reads can change alignment identity. The retained positives cannot test missing candidates.","../28_spike/README.md"),
"contacts/31_recheck_94.tsv":("Versions of the lab inputs differ at the two observation dates.","contacts/94.md"),
"contacts/31i_prefix_streams.tsv":("Candidate random streams. Use the separately recovered rounded moments.","contacts/31i3_prefix_replay.tsv"),
"contacts/31q2_restage.tsv":("Recomputed PCA coordinates are numerically close. The two CSVs differ as byte strings.","contacts/31q.md"),
"contacts/31q8_notebooks.tsv":("Panel 2E was revised after the prior notebook extract.","contacts/31q.md"),
"contacts/33_panel_inputs.tsv":("Updated lab files compared with their prior digests.","contacts/33.md"),
"contacts/33a_sources.tsv":("Reference versions changed. Inspect the two source lists.","contacts/33.md"),
"contacts/34u3_changes.tsv":("The single-precision reduction missed six comparisons. The updated calculation is checked separately.","contacts/34u3.tsv"),
"contacts/34z_rounding.tsv":("The initial printed predictor rounded across a decision boundary. The round-trip reader reproduces the value.","contacts/34.md"),
"contacts/93e1_failures.tsv":("Historical equality checks deliberately reproduced on different support masks.","contacts/93e1.tsv"),
"contacts/94q12_sources.tsv":("A statement or earlier value differs from tabulated results. Use the claim-specific revision.","contacts/94.md"),
"contacts/94q18_paths.tsv":("The earlier conversion directory is absent. Both sets of retained products remain.","contacts/94.md"),
"contacts/probe_chd4.tsv":("Candidate library identities. Only wtRep1 gives the printed count at the specified address.","contacts/36.md")}
positive={"pass","passed","pass_all","same_bits","verified","agree","ok","valid","success","same","equal","exact","matches","matched"}
negative={"failed","mismatches","mismatch","mismatch_n","failure","fail","n_failed","n_fail","wrong"}
results=[]
scanned=0
for folder in ("core","dna","external","contacts","chromatin"):
    for path in sorted((root/folder).glob("*.tsv")):
        short=path.relative_to(root).as_posix()
        if path.name=="flag_review.tsv":continue
        with path.open() as stream:
            reader=csv.reader(stream,delimiter="\t")
            labels=next(reader,[])
            selected=[(i,x) for i,x in enumerate(labels) if x in positive|negative]
            if not selected:continue
            scanned+=1
            for n,row in enumerate(reader,2):
                if len(row)!=len(labels):raise ValueError((short,"row length",n))
                for j,label in selected:
                    value=row[j].lower()
                    if label in positive: bad=value in ("false","no","f")
                    else: bad=value in ("true","yes","t") or value.isdigit() and int(value)>0
                    if not bad:continue
                    if short not in known:raise ValueError((short,n,label,value))
                    reason,follow=known[short]
                    assert (root/follow).exists(),follow
                    results.append([str(path),n,label,row[j],reason,str(root/follow)])
with (root/"core/flag_review.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow("file row field observed interpretation follow_up".split())
    w.writerows(results)
print(scanned,"tables with candidate columns,",len(results),"negative fields")
print(collections.Counter(r[0] for r in results))
assert set(known)=={Path(r[0]).relative_to(root).as_posix() for r in results}
