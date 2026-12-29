# verification/chromatin/replay_54b.py
# Isolated, offline source checks. Run with the project astra Python from
# research/R, PYTHONDONTWRITEBYTECODE=1 and project-private TMPDIR.
import contextlib, hashlib, os, platform, sys, tempfile, traceback
from pathlib import Path
root = Path.cwd()
work = Path(os.environ.get("BAP1_WORK", "/data2/codex/work"))
src = root.parent / "reviews/strand_biology"
data = work / "retained/strand_biology"
inputs = root / "verification/external/iterations/54enzyme/controls"
scores = root.parent / "investigations/nanopore/results/biochemical_scores.tsv.gz"
output = root / "verification/chromatin/54b_reference" / os.getenv("BAP1_BIOCHECK", "second")
output.mkdir(parents=True, exist_ok=False)
os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="bio_mpl_")
os.environ["MPLBACKEND"] = "Agg"
sys.path.insert(0, str(src))
import numpy as np, pandas as pd, scipy, openpyxl, matplotlib, pysam
print("Versions", platform.python_version(), np.__version__, pd.__version__,
      scipy.__version__, openpyxl.__version__, matplotlib.__version__, pysam.__version__)
print("Results in", output)
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# All original writes target the newly created output. Save the data
# frames at full precision beside the archived .10g exports.
save = pd.DataFrame.to_csv
def capture(frame, path, *args, **kwargs):
    dest = Path(path).resolve()
    assert output in dest.parents
    save(frame, path, *args, **kwargs)
    settings = dict(kwargs)
    settings.update(float_format="%.17g")
    save(frame, dest.with_suffix(".full.tsv"), *args, **settings)
    old = src / dest.relative_to(output)
    print(dest.name, len(frame), "archived match", sha(dest)==sha(old), sha(dest))
    assert sha(dest) == sha(old)
pd.DataFrame.to_csv = capture

def replay(module, args, changes=(), stop=None, tag=None):
    path = src / (module+".py")
    print("Replaying",module,sha(path),*args,flush=True)
    script = path.read_text()
    for original, edited in changes:
        assert script.count(original)==1
        script = script.replace(original,edited)
    # Compile the edited text at a new private path so traceback source
    # lines refer to the reconstructed statement, even after line insertions.
    scratch = Path(tempfile.mkdtemp(prefix="bio_source_")) / path.name
    scratch.write_text(script)
    sys.argv = [str(scratch),*map(str,args)]
    log = output / ((tag or module)+".log")
    env = {"__name__":"__main__", "__file__":str(scratch), "output":output}
    with log.open("x") as writer, contextlib.redirect_stdout(writer):
        try:
            exec(compile(script,str(scratch),"exec"),env)
        except Exception as exc:
            if stop is None or type(exc) is not stop:
                raise
            traceback.print_exc(file=writer)
        else:
            if stop:
                raise AssertionError("Expected failed condition")
    print(log.name,"saved",flush=True)
    return log

# 1. Preserve every mismatched coordinate with its physical row in the
# compressed file. Capturing these rows leaves the printed counter unchanged.
mismatch = replay("mismatch",[data/"geo",work/"reference_data/mm10_full/mm10.fa"],[
    ('store = Path(sys.argv[1])',
     'store = Path(sys.argv[1])\nexcluded = ["gsm\\tfile_row\\tposition\\twindow\\tcall"]'),
    ('for name, sign, chrom, p, x in csv.reader(data,delimiter="\\t"):',
     'for i,(name, sign, chrom, p, x) in enumerate(csv.reader(data,delimiter="\\t"),2):'),
    ('labels[x,seq[start]]+=1',
     'labels[x,seq[start]]+=1\n            excluded.append(f"{gsm}\\t{i}\\t{p}\\t{seq[start-4:start+5]}\\t{x}")'),
    ('    print(gsm,coords,labels,miss.most_common(15))',
     '    print(gsm,coords,labels,miss.most_common(15))\n(output/"excluded.tsv").write_text("\\n".join(excluded)+"\\n")')])
assert mismatch.read_bytes()==(src/"mismatch.log").read_bytes()

# 2. Recreate only the failed assertion shown by the initial log.
# This is a reconstruction, not the absent full version.
source_args=[data/"tet",inputs/"rates"]
failed=replay("tet_source_check",source_args,
    [('if len(seq)!=8:', 'assert len(seq)==8 and seq[3]=="C"\n        if len(seq)!=8:')],
    AssertionError,"workbook_initial")
assert 'assert len(seq)==8 and seq[3]=="C"' in failed.read_text()
pd.DataFrame.to_csv_before_capture = save
workbook = replay("tet_source_check",source_args,[
    ('    series=[]','    series=[]\n    columns=[]'),
    ('        series.append(', '        columns.append(col+1)\n        series.append('),
    ('    print("mTET3 assay table entries",',
     '    obs.assign(column=columns).reset_index().to_csv_before_capture(output/"assay.tsv",index=False,sep="\\t",float_format="%.17g")\n    print("mTET3 assay table entries",')
])
assert workbook.read_text().splitlines()[1:-1] == (src/"tet_source_check.log").read_text().splitlines()[1:-1]

# 3. Supply fresh endpoint counts and released precision from the previous
# control replay. Capture every per-strand 256-word profile before pooling.
contrast = replay("tet_compare",[inputs/"rates",inputs/"counts/counts.tsv",scores,output/"compare"],[
    ('            arr.append(data)',
     '            arr.append(data)\n            data.reset_index().to_csv_before_capture(output/(scope+strand+".tsv"), index=False,sep="\\t",float_format="%.17g")')])
assert contrast.read_text().splitlines()[1:14]==(src/"tet_compare.log").read_text().splitlines()[1:14]
replay("plot_tet",[inputs/"rates",output])
for name in ("tet.pdf","tet.png"):
    print(name,"archived hash match",sha(output/name)==sha(src/name),sha(output/name))
    assert sha(output/name)==sha(src/name)

# 4. All 20 estimates for each pair and all 24 possible margins.
em = root.parent / "investigations/em_strands/results"
evoc = root.parent / "investigations/evoc_strands/results"
replay("affine",[em,output/"affine.tsv"],[
    ('    data = []','    data = []\n    omitted = {}'),
    ('            half = t.ppf', '            omitted[rule+"|"+key] = values\n            half = t.ppf'),
    ('    table = pd.DataFrame(data)',
     '    table = pd.DataFrame(data)\n    np.savez(output/"affine_all.npz", **omitted)')])
bad=replay("feasibility",[evoc,output],[("joints[0,1:]=","joints[0,1]=")], ValueError,"feasibility_initial")
assert "ValueError: setting an array element with a sequence." in bad.read_text()
replay("feasibility",[evoc,output])
print("All isolated replays completed.")
