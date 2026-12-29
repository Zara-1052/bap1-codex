"""Recover retired discordance arrays from surviving original inputs.
From research/R with astra -B, set BAP1_DISCORD_REF to a private directory
in TMPDIR. Uses per-chromosome RAM HDF5 streams. No control program,
shared writes, downloads, cached outputs or transfers. Verification only.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys,os,csv,hashlib,shutil,subprocess
repo=Path('..').resolve()
source=repo/'investigations/discordance'
dest=Path(os.environ['BAP1_DISCORD_REF']).resolve()
assert Path(os.environ['TMPDIR']).resolve() in dest.parents
work=Path(os.getenv('BAP1_WORK','/data2/codex/work'))
inputs=Path(os.getenv('BAP1_REPOS','/data2/codex/repos'))
code=dest/'measure_code'
root=Path('verification/external')
def records(f):
    with f.open() as stream:return list(csv.DictReader(stream,delimiter='\t'))
def file_hash(f):
    with f.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def replace(text,old,new):
    assert text.count(old)==1,old
    return text.replace(old,new)

# Rebuild one chromosome in an independent interpreter. All paths used
# for binary output point to the new private directory. Specifically, the
# HDF5 writer and two readers share one in-memory stream in this process.
def one(chrom):
    import io
    sys.path.insert(0,str(code))
    import measure,extract_ch,pilot_ch,regional_data,regions,h5py
    assert regions.BIG==dest and regions.TAB==dest/'results'
    assert measure.DEST==dest/'profile' and pilot_ch.DEST==dest/'pilot'
    assert regional_data.CACHE==dest/'regional'
    image=io.BytesIO()
    for module in (measure,pilot_ch,extract_ch):module.image=image
    reference=source/'results'
    def ref_row(f):
        return next(x for x in records(reference/(f+'.tsv')) if x['chrom']==chrom)
    em=ref_row('em_counts')
    pilot=ref_row('pilot_files')
    profile=ref_row('profile_files')
    assert file_hash(pilot_ch.PILOT/(chrom+'.h5'))==pilot['input']
    extract_ch.extract(chrom)
    size=len(image.getbuffer())
    sha=hashlib.sha256(image.getbuffer()).hexdigest()
    if sha!=em['sha256']:print('HDF5 bytes differ',chrom,sha,size,'earlier',em['sha256'],em['bytes'])
    supplied=records(Path('81_joint_sites/tables/CH_files.tsv'))
    comparisons=[]
    with h5py.File(image,'r') as data:
        assert data.attrs['chrom']==chrom
        for ctx in extract_ch.KEYS:
            for key in ['p','ctrl','mut']:
                got=next(r for r in supplied if (r['chrom'],r['context'],r['field'])==(chrom,ctx,key))
                x=data[ctx][key]
                h=hashlib.sha256()
                for i in range(0,len(x),1_000_000): h.update(x[i:i+1_000_000].tobytes())
                comparisons.append([chrom,ctx,key,len(x),h.hexdigest(),got['sha256']])
                assert len(x)==int(got['n'])==int(em[ctx]) and h.hexdigest()==got['sha256']
    with (dest/'vectors'/(chrom+'.tsv')).open('w') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerows(comparisons)
    measure.chromosome(chrom)
    measured=[]
    def keep(label,context,method,pair,positions):
        measured.append([chrom,context,method,''.join(map(str,pair)),len(positions),
                         hashlib.sha256(positions.astype('<i4').tobytes()).hexdigest()])
    pilot_ch.keep=keep
    pilot_ch.matched(chrom)
    with (dest/'vectors'/(chrom+'.pilot')).open('w') as f:
        csv.writer(f,delimiter='\t',lineterminator='\n').writerows(measured)
    image.close()
    regional_data.dna(chrom)
    ph=file_hash(dest/'profile'/(chrom+'.parquet'))
    pi=file_hash(dest/'pilot'/(chrom+'.parquet'))
    print(chrom,'HDF5',sha==em['sha256'],'profile',ph==profile['sha256'],'pilot',pi==pilot['sha256'],flush=True)
    with (dest/'vectors'/(chrom+'.hash')).open('w') as f:
        f.write('\t'.join([chrom,str(size),sha,em['sha256'],ph,profile['sha256'],pi,pilot['sha256']])+'\n')
    assert ph==profile['sha256'] and pi==pilot['sha256']

def launch(chrom):
    subprocess.run([sys.executable,'-B','-u',str(Path(__file__).resolve()),chrom],check=True,env=dict(
        os.environ,RESEARCH=str(repo),WORK=str(work),REPOS=str(inputs),PYTHONPATH=str(code),
        OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',
        PYTHONDONTWRITEBYTECODE='1'))

if len(sys.argv)>1:
    assert sys.argv[1] in ['chr'+str(i) for i in range(1,20)]
    one(sys.argv[1])
else:
    assert shutil.disk_usage(dest.parent).free>49*1024**3
    for name in ['measure_code','regional','profile','pilot','vectors']:
        (dest/name).mkdir(exist_ok=False,parents=True)
    (dest/'results').mkdir(exist_ok=True)
    for filename in ['panel.parquet','regions.parquet']:
        p=source/'results'/filename
        other=dest/'results'/filename
        if not other.exists():shutil.copyfile(p,other)
        assert file_hash(p)==file_hash(other)
    programs={r['source']:r['sha256'] for r in records(Path('verification/source_inventory.tsv'))}
    for file in ['common','regions','measure','extract_ch','panels','describe','profiles','regional_data','pilot_ch']:
        p=(repo/'code/core' if file=='common' else source/'code')/(file+'.py')
        assert file_hash(p)==programs[str(p.relative_to(repo))]
        text=p.read_text()
        if file=='regions':
            text=replace(text,"BIG=W/'retained/discordance'","BIG=HERE")
        if file=='extract_ch':
            text=replace(text,"tmp=SCR/f'{chrom}.h5'","tmp=image")
            text=replace(text,"tmp.replace(dest)","tmp.seek(0)")
        if file in ('measure','pilot_ch'):
            text=replace(text,"h5py.File(BIG/f'{chrom}.h5','r')","h5py.File(image,'r')")
        if file=='pilot_ch':
            text=replace(text,'                    ix,n=array_index',
                         '                    keep(chrom,context,method,pair,pp[mask])\n                    ix,n=array_index')
        (code/p.name).write_text(text)
    first='chr19'
    launch(first)
    with ThreadPoolExecutor(max_workers=2) as group:
        list(group.map(launch,['chr'+str(n) for n in range(1,19)]))
    for ext,name,header in [('pilot','81_restored_positions','chrom context method pair n sha256'),
                            ('hash','81_restored_files','chrom em_size em_sha em_logged profile_sha profile_logged pilot_sha pilot_logged'),
                            ('tsv','81_restored_vectors','chrom context field n recovered R_digest')]:
        with (root/(name+'.tsv')).open('w') as f:
            f.write('\t'.join(header.split())+'\n')
            for i in range(1,20):
                f.write((dest/'vectors'/('chr'+str(i)+'.'+ext)).read_text())
    print('19 chromosomes, 228 vectors, 19 pilot tables and 19 full profiles')
