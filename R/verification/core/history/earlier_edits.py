"""Read-only checks on named historical edits with CPython -B from research/R.
A traceback often quotes the failing line. Restore only the documented edit,
then check the whole file against its original receipt. No restored text is
executed. When the file is different, keep just the operation evidence.
"""
from pathlib import Path
import csv, hashlib
from collections import Counter
directory=Path("verification/core/history")
archive=Path("..")
rows=[]
def check(program,log,description,edits):
    now=(archive/program).read_text()
    earlier=now
    for new,old in edits:
        assert new in earlier,(program,new)
        earlier=earlier.replace(new,old)
    name=Path(program).name.replace("_initial.py",".py")
    receipts=[l.split()[0] for l in (archive/log).read_text().splitlines()
        if l.rstrip().endswith(name) and len(l.split()[0])==64]
    assert len(receipts)==1,(log,receipts)
    digest=hashlib.sha256(earlier.encode()).hexdigest()
    verified=receipts[0]==digest
    rows.append((program,log,description,receipts[0],digest,verified))
    print("Exact" if verified else "Operation only",log,description)
def run_log(log):return "logs/"+log+".log"
def recorded(log,needle):
    lines=[l.strip() for l in (archive/run_log(log)).read_text().splitlines() if needle in l]
    assert len(lines)==1
    return lines[0]

check("code/core/build_cg.py",run_log("cg_first"),"Process worker queue before the switch to threads",
      [("ThreadPoolExecutor","ProcessPoolExecutor")])
check("investigations/evoc_support/impact_initial.py",run_log("coverage_impact"),"Before renaming and labelling the old join",
      [("impact_initial.py","impact.py"),("Superseded. Incorrectly expected identical section and gene labels across the two ledgers. ","")])
check("investigations/lineage/figure.py",run_log("lineage_figure"),"Marker count label before n1 was specified",
      [("zip(LABELS,h.n1)","zip(LABELS,h.n)")])
check("investigations/acquisition/annotations_source.py",run_log("acq_annotations"),"Prior certificate settings",
      [("gzip,certifi","gzip"),("'--cacert',certifi.where(),","")])
check("investigations/acquisition/cage.py",run_log("acq_cage"),"One-base thick block requirement",
      [("assert strand in DIRECTION and p>=start and p<end and p<int(b)<=end,(start,end,a,b,strand)",
        recorded("acq_cage","assert strand in DIRECTION"))])
check("investigations/acquisition/midpoints.py",run_log("acquisition_fragments_part1"),"Attribute lookup for the genotype column",
      [("x['gt'].isin","x.gt.isin")])
check("investigations/acquisition/plot_age.py",run_log("acq_age_plot"),"Old pool genotype abbreviation test before the later palette revision",
      [('assert sample.stage==stage and sample.condition=={"ctrl":"control","mut":"mutant"}[genotype]',
        recorded("acq_age_plot","assert sample.stage"))])
check("investigations/acquisition/summits.py",run_log("acq_summits"),"No distinction between DNA in site labels and DNA in the held pools",
      [("    z=z.rename(columns={'DNA':'DNA_repeat'})\n",""),("    assert out.columns.is_unique\n","")])
check("investigations/four_dna/effects.py","investigations/four_dna/logs/effects.log","Before importing the ordered DNA column names",
      [("ARMS,B,COLS,I","ARMS,B,I")])
check("investigations/em_strands/reproduce.R",run_log("em_reconstruct"),"Unparsed title-case truth values",
      [('stopifnot(all(as.character(d$wide) %in% c("True","False","TRUE","FALSE")))\n'
        'd$wide <- toupper(as.character(d$wide))=="TRUE"\n'
        'stopifnot(is.logical(d$wide),!anyNA(d$wide))\n',"")])
check("investigations/masking/dictionary.py",run_log("mask_dictionary"),"Compare the order of names instead of joining by name",
      [("chrom in seq.references","chrom==seq.references[len(rows)]"),
       ("dictionary_order=len(rows),lab_order=seq.references.index(chrom),","")])
check("investigations/ring_dna/mm9.py",run_log("mm9_ranges"),"Earlier one-byte range request",
      [("0-4095","0-0"),("    print('probe',probe.status_code,probe.headers.get('Content-Range'),flush=True)\n","")])
check("verification/regions.py",run_log("verify_regions"),"Reject positions with different integer widths",
      [('    # Parquet stores these as int32 and the TSV reader chooses int64. Compare integer coordinates.\n'
        '    assert cp.pos0.dtype.kind in "iu" and source.pos0.dtype.kind in "iu"\n'
        '    np.testing.assert_array_equal(cp.pos0.to_numpy(), source.pos0.to_numpy())\n'
        '    assert cp.chrom.equals(source.chrom)',"    "+recorded("verify_regions","assert cp.pos0.equals"))])
with (directory/"edit_receipts.tsv").open("w") as stream:
    w=csv.writer(stream,delimiter="\t",lineterminator="\n")
    w.writerow("source log difference logged restored same".split())
    w.writerows(rows)
print(Counter(row[-1] for row in rows))
