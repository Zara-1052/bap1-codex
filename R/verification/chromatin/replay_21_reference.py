"""Isolated comparator for the retired intermediate files in chapter 21.

Called by R from research/R. Supply an unused private BAP1_ARM_REPLAY.
The original scientific expressions are unchanged. The two largest
intermediate releases are serialized to memory one chromosome at a time.
Their digests can be checked before passing each complete frame to R.
"""
from pathlib import Path
import hashlib
import importlib
import io
import os
import sys
import tempfile

sys.dont_write_bytecode = True
project = Path.cwd()
reference = Path(os.environ.get("BAP1_REFERENCE", str(project.parent))).resolve()
scratch = Path(os.environ["BAP1_ARM_REPLAY"]).resolve()
if not scratch.is_relative_to("/data2/bap1-r"):
    raise ValueError("Use a private BAP1_ARM_REPLAY below /data2/bap1-r")
scratch.mkdir(exist_ok=True, parents=True)
private = Path(tempfile.mkdtemp(dir=scratch, prefix="comparison_"))
store = scratch/"products"
sigs = Path(os.environ["BAP1_BINS"]).resolve()
assert sigs.is_dir()
os.environ.update(RESEARCH=str(reference), WORK=os.getenv("BAP1_WORK", "/data2/codex/work"),
                  REPOS=os.getenv("BAP1_REPOS", "/data2/codex/repos"))
origin = reference/"investigations/asymmetry"
programs = {"common":reference/"code/core","measure":reference/"code/core",
            "track_catalog":reference/"code/core"}
programs.update({s:origin for s in ("extract","effects","paired_grid","direction","balance")})
program_versions = {}

def replace_once(body, pattern, change):
    if body.count(pattern) != 1:
        raise ValueError("Source changed at "+pattern)
    return body.replace(pattern, change)

def replace_writer(body, start, end, change):
    # Retain everything before the output serialization.
    segment = body[body.index(start):body.index(end,body.index(start))]
    return replace_once(body,segment,change+"\n\n")

for name, directory in programs.items():
    src = directory/(name+".py")
    body = src.read_text()
    program_versions[str(src.relative_to(reference))] = hashlib.sha256(src.read_bytes()).hexdigest()
    if name == "common":
        body = replace_once(body,'S = W / "retained/signal"','S = Path('+repr(str(sigs))+')')
    if name == "extract":
        body = replace_once(body,'STORE=W/"retained/asymmetry"','STORE=Path('+repr(str(store))+')')
        # Centers are supplied to the comparator only. Section 21b
        # obtains them from the R atlas and the two R peak tables.
        body = replace_once(body,"read(TAB/'centers.tsv.gz')",
                           "read(R/'investigations/asymmetry/results/centers.tsv.gz')")
        body = replace_writer(body,"    dest=STORE/(chrom+'.parquet')","def run(chrom,resume):","    return out")
    if name == "effects":
        body = "from pathlib import Path\n"+body
        body = replace_once(body,"VARIANT=TAB.parents[1]/'variant/results'",
                            "VARIANT=Path("+repr(str(reference/"investigations/variant/results"))+")")
        body = replace_once(body,"def summarize(chrom):","def summarize(chrom, data):")
        body = replace_once(body,"x=pd.read_parquet(STORE/(chrom+'.parquet'),columns=ALLCOL,use_threads=False)",
                            "x=pd.read_parquet(data,columns=ALLCOL,use_threads=False)")
        body = replace_once(body,"n=read(TAB/'support.tsv')",
                            "n=read(Path("+repr(str(origin/"results/support.tsv"))+"))")
    if name == "paired_grid":
        body = replace_writer(body,"    panel.to_parquet(path,compression='zstd',index=False)",
                               "def frames(","    return panel")
    (private/src.name).write_text(body)

sys.path.insert(0,str(private))
for name in ("common","measure","track_catalog","extract","effects","paired_grid","direction","balance"):
    if name in sys.modules:
        raise RuntimeError("Use a fresh interpreter: "+name+" already imported")
paired_grid = importlib.import_module("paired_grid")
extract = sys.modules["extract"]
effects = sys.modules["effects"]
assert extract.STORE == store and effects.DEST == store/"effects"
assert extract.TAB.parent == private and sys.modules["measure"].S == sigs
assert all(Path(sys.modules[name].__file__).parent == private
           for name in ("common","track_catalog","measure","extract","effects","paired_grid"))
effects.DEST.mkdir(exist_ok=True)
for name in ("manifest","contrasts_manifest","grid_sources"):
    assert (origin/"results"/(name+".tsv")).is_file()

def receipt(chrom, stage, size, digest):
    name = {"arms":"manifest","effects":"contrasts_manifest","grid":"grid_sources"}[stage]
    old = extract.read(origin/"results"/(name+".tsv"))
    entry = old.loc[old.chrom==chrom]
    assert len(entry)==1
    return dict(chrom=chrom,stage=stage,bytes=size,sha256=digest,
                expected_bytes=int(entry["size"].item()), expected_sha256=entry.sha256.item())

def replay(chrom, stage):
    assert chrom in extract.AUTO and stage in ("arms","grid")
    if stage=="arms":
        frame = extract.collect(chrom)
    else:
        frame = paired_grid.genome(chrom,None)
    binary = io.BytesIO()
    frame.to_parquet(binary,index=False,compression="zstd")
    buffer = binary.getbuffer()
    trace = [receipt(chrom,stage,len(buffer),hashlib.sha256(buffer).hexdigest())]
    del buffer
    if stage=="arms":
        path=effects.DEST/(chrom+".parquet")
        if path.exists():
            raise FileExistsError("Prior comparison present at "+str(path))
        binary.seek(0)
        record = effects.summarize(chrom,binary)
        trace.append(receipt(chrom,"effects",record["size"],record["sha256"]))
    binary.seek(0)
    return (extract.pd.read_parquet(binary,use_threads=False),extract.pd.DataFrame(trace))

def balance_replay():
    module = importlib.import_module("balance")
    assert module.DEST == store/"effects" and module.TAB.parent == private
    for chrom in extract.AUTO:
        assert (module.DEST/(chrom+".parquet")).is_file()
    assert not (module.DEST/"weights").exists()
    module.main()
    return str(module.TAB)
