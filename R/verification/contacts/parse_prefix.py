# verification/contacts/parse_prefix.py
# Reference-only replay of the original, read-only parse.c on complete
# rows in the local partial byte stream. No network access.
import ctypes as ct
from pathlib import Path
import subprocess
import tempfile
import io
import tarfile
import zlib
import numpy as np
import pandas as pd


def run(source, work):
    source = Path(source)
    work = Path(work)
    initial = work / 'scratch/architecture/part'
    libpath = Path(tempfile.mkdtemp()) / 'parse.so'
    subprocess.run(['gcc', '-O3', '-shared', '-fPIC', '-o', str(libpath), str(source/'parse.c')], check=True)
    library = ct.CDLL(str(libpath))
    cols = [np.ctypeslib.ndpointer(t, flags='C_CONTIGUOUS') for t in ['i','i','d','i','d','i','I']]
    library.count.argtypes = [ct.c_char_p, ct.c_int, *cols]
    chromosomes = ['chr'+str(i) for i in range(1,20)]+['chrX','chrY']
    length = pd.read_csv(work/'reference_data/mm10.fa.fai', sep='\t', header=None, index_col=0).loc[chromosomes,1]
    bins = pd.DataFrame([(c,k*1000000) for c in chromosomes for k in range((length[c]+500000)//1000000 + 1)],
                        columns=['chrom','center'])
    reference = pd.read_csv(work/'retained/architecture/mm10.cpg.1m.txt', sep='\t', names=['chrom','center','cpg'])
    cpg = bins.merge(reference, how='left', validate='1:1').cpg.to_numpy()
    offsets = np.r_[0, np.cumsum(bins.groupby('chrom').size().loc[chromosomes])].astype('i')
    n = len(cpg)
    data = io.BytesIO(zlib.decompressobj(31).decompress(initial.read_bytes()))
    answer = {}
    with tarfile.open(fileobj=data, mode='r:') as archive:
        for item in archive:
            if not item.isfile():
                continue
            name = Path(item.name).name.removesuffix('.contacts_unisex.pairs.gz')
            data.seek(item.offset_data)
            content = data.read(item.size)
            complete = len(content) == item.size
            blocks = []
            while content:
                decoder = zlib.decompressobj(31)
                blocks.append(decoder.decompress(content))
                content = decoder.unused_data
            text = b''.join(blocks)
            complete = complete and decoder.eof
            text = text[:text.rindex(b'\n')+1]
            body = text.split(b'#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n',1)[1]
            counts = np.zeros(n,'i')
            sums = np.zeros(n,'d')
            total = np.zeros(5,'i')
            packed = np.zeros(n*(n+1)//2,'I')
            status = library.count(body,len(body),offsets,length.to_numpy().astype('i'),cpg,counts,sums,total,packed)
            assert not status
            answer[name] = dict(count=counts,sum=sums,packed=packed,depth=total,complete=complete)
            if not complete:
                break
    return answer
