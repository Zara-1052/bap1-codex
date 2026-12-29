# From research/R with astra, private TMPDIR and a new BAP1_NETWORK_REFERENCE.
# The laboratory 25 kb path runs once per library via regenerate_37_lab.R.
# With no map argument, replay the public maps and the 100 kb laboratory
# maps. The 37e R calculations enter only after this reference replay.
from pathlib import Path
from itertools import product
import csv
import hashlib
import json
import os
import shutil
import sys

import bioframe as bf
import h5py
import numpy as np
import pandas as pd
import pyarrow as pa
from scipy.sparse import csr_matrix

R = Path("..").resolve()
source = R/"investigations/nuclear"
scratch = Path(os.environ["TMPDIR"]).resolve(strict=True)
private = Path(os.environ.get("BAP1_NETWORK_REFERENCE",scratch/"network_reference")).resolve()
assert private.is_relative_to(scratch)
private.mkdir(exist_ok=True)
reports = private/"metadata"
reports.mkdir(exist_ok=True)
written = Path("verification/contacts/rebuilt")
written.mkdir(exist_ok=True)
assert shutil.disk_usage(scratch).free > 50 * 1024**3
print("Private network reference",private,sys.version,np.__version__,pd.__version__,pa.__version__)
print("Reference comparator SHA256",hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
lab = Path("/data2/rs_256")
original = Path("/data2/codex/work")
genome = original/"reference_data/mm10.fa.fai"
TAB = source/"results"
versions = {
    R/"code/core/common.py":"acce928f60894d96d9657ebca2033b836560a5ed5ac7531df27de2d22f060464",
    R/"code/core/regions.py":"6635ec1165ad1e32e128d4f584fed95306e8bba25463163bca534c912888debd",
    source/"maps.py":"ab5aa9f2a39a60be9727233e5246bdd2cd0a5ae4a428bbae2430f8b68207f1f1",
    source/"lab25.py":"cefaaf3bbaebe8a090f9748124b8ab49e2d8c953271ac089de4ee036051e48bc",
    source/"network.py":"5b8d65a8d80655c0cbf0632112c3578e441076029d0a4f7c4cc93b0a78cad030",
    source/"extra_network.py":"1ed6787090ebd731cd0e9d1a91c836d427062d97ba109c8956dacaf9886d5db1"
}
def lines(file,first,last):
    data = file.read_text()
    assert hashlib.sha256(data.encode()).hexdigest()==versions[file], file
    print(file,versions[file],first,last)
    i=data.index(first)
    j=data.index(last,i)
    return data[i:j]

# Omit all network acquisition, launch and setup code. TAB is an input
# only. Redirect every write in the historical programs to private paths.
def save_table(data,file,**kwargs):
    assert file.parent==TAB
    data.to_csv(reports/file.name,sep="\t",index=False,na_rep="NA",**kwargs)

common = R/"code/core/common.py"
regions = R/"code/core/regions.py"
network = source/"network.py"
code = "\n".join([
    lines(common,"def hash_file(","def write("),lines(common,"def read(","def qc_samples("),
    lines(regions,"def clean(","def peaks("),
    lines(source/"maps.py","IDS=[","def run("),
    lines(source/"lab25.py","COOL=","LAB25="),
    lines(source/"lab25.py","SAMP=","def get_one("),
    lines(network,"pa.set_cpu_count","TM=CACHE/"),
    lines(network,"BASIC=","if __name__"),
    lines(source/"extra_network.py","def prepare(","if __name__")])
assert "requests." not in code and "subprocess" not in code and ".unlink" not in code
copy = private/"network_functions.py"
if copy.exists():
    assert copy.read_text()==code
else:
    copy.write_text(code)
lengths=pd.read_csv(genome,sep="\t",header=None,index_col=0)[1].to_dict()
scope = dict(R=R,L=lab,TM=private,DATA=original/"retained/nuclear/hic",LAB25=private,
             M=Path("/data2/codex/repos/mariner_hi-c"),TAB=TAB,write=save_table,Path=Path,
             AUTO=["chr"+str(i) for i in range(1,20)],LENGTHS=lengths,
             COLUMNS=["chrom","start","end"],np=np,pd=pd,pa=pa,h5py=h5py,bf=bf,
             csr_matrix=csr_matrix,product=product,hashlib=hashlib,json=json,__file__=str(copy))
exec(compile(copy.read_text(),str(copy),"exec"),scope)
print("Redirected source",scope["hash_file"](copy))
sha=scope["hash_file"]

# Verify zoomify's full upper triangle independently. Map every 5 kb
# bin to its containing 25 kb bin using the per-chromosome offsets.
# Integer accumulation includes fine off-diagonal pairs collapsed onto
# the new diagonal. Check omitted zeros via strictly ordered pixel IDs.
def check_pixels(fine,coarse):
    with h5py.File(fine,"r") as f,h5py.File(coarse,"r") as g:
        assert f.attrs["bin-size"]==5000 and g.attrs["bin-size"]==25000
        ck = g["indexes/chrom_offset"][:]
        assert np.array_equal(f["chroms/name"][:],g["chroms/name"][:])
        assert np.array_equal(f["chroms/length"][:],g["chroms/length"][:])
        code=f["bins/chrom"][:]
        group=ck[code]+f["bins/start"][:]//25000
        n=int(g.attrs["nbins"])
        assert np.array_equal(np.unique(group),np.arange(n))
        assert np.array_equal(g["bins/chrom"][:][group],code)
        assert (g["bins/start"][:][group]<=f["bins/start"][:]).all()
        assert (g["bins/end"][:][group]>=f["bins/end"][:]).all()
        a=f["indexes/bin1_offset"][:]
        b=g["indexes/bin1_offset"][:]
        total=pixels=0
        for start in range(0,n,120):
            stop=min(n,start+120)
            lo,hi=np.searchsorted(group,[start,stop])
            section=slice(a[lo],a[hi])
            x=group[f["pixels/bin1_id"][section]]
            y=group[f["pixels/bin2_id"][section]]
            z=f["pixels/count"][section]
            # Sort only the measured pairs. Supplying every absent
            # cross-chromosome pixel as zero would allocate 13 million
            # cells per group. Ordered keys check every implicit zero.
            codes=(x-start)*n+y
            ordered=np.argsort(codes,kind="stable")
            sorted_codes=codes[ordered]
            if len(sorted_codes):
                index=np.r_[0,np.flatnonzero(np.diff(sorted_codes))+1]
                expected=sorted_codes[index]
                counts=np.add.reduceat(z[ordered],index,dtype=np.int64)
            else:
                expected=counts=np.empty(0,dtype=np.int64)
            other=slice(b[start],b[stop])
            key=(g["pixels/bin1_id"][other]-start)*n+g["pixels/bin2_id"][other]
            val=g["pixels/count"][other]
            assert np.array_equal(expected,key), (start,"keys")
            assert np.array_equal(counts,val), (start,"values")
            total+=int(val.sum())
            pixels+=len(val)
        assert total==f.attrs["sum"]==g.attrs["sum"]
        assert pixels==g.attrs["nnz"]
        print("Every coarsened tuple verified",fine,pixels,total)
        return pixels,total

def lab25(name,path,mask_file):
    # The common mask was supplied for this single-library replay.
    # Verify it independently across all twelve masks in check_37c.R.
    age,s=name.split("_",1)
    expected=pd.read_csv(TAB/"lab25.tsv",sep="\t")
    row=expected[(expected.age==age)&(expected["sample"]==s)].iloc[0]
    assert path.is_relative_to(scratch) and path.name==name+".cool"
    assert Path(row.source)==scope["raw_file"](age,s)
    pixels,total=check_pixels(Path(row.source),path)
    assert total==row.total
    extra=scope["compare"](path,s) if age=="adult" else {}
    with h5py.File(path,"r") as h:
        base,w,div=scope["load_bins"](h,25000,"GW_ICE")
        assert not div
    clean=scope["clean"](base).clean.to_numpy()
    individual=(np.isfinite(w)&base.chrom.isin(scope["AUTO"]).to_numpy()&
                (w>=.2)&(w<=5)&clean&((base.end-base.start)==25000).to_numpy())
    supplied=np.fromfile(mask_file,dtype=np.uint8).astype(bool)
    assert len(supplied)==len(base) and (individual[supplied]).all()
    data=scope["annotation"](base,scope["getsets"](),25000)
    assert not (private/"lab25"/(name+".json")).exists()
    details=scope["collect"]("lab25",name,path,"GW_ICE",25000,base,data,supplied)
    assert details["total"]==total and details["pixels"]==pixels
    info=dict(id=name,age=age,sample=s,total=total,pixels=pixels,source=row.source,
              source_bytes=Path(row.source).stat().st_size,sha256=sha(path),**extra)
    np.savez_compressed(reports/(name+".npz"),weight=w,eligible=individual,chosen=supplied)
    (reports/(name+".json")).write_text(json.dumps(info,indent=2)+"\n")
    print("Saved",info)

if len(sys.argv)==4:
    lab25(sys.argv[1],Path(sys.argv[2]).resolve(strict=True),Path(sys.argv[3]))
else:
    assert len(sys.argv)==1
    for study in ("lab100","public_unmasked","public_extended","public_common"):
        print("Independent archived implementation",study)
        if study in ("public_extended","public_common"):
            scope["run_extra"](study)
        else:
            scope["main"](study,None)
        print(study,"complete")
    print("Finished 26 maps outside the 25 kb lab panel.")
