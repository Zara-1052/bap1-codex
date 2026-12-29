"""Check the historic reader release by streaming its exact local archive.

Only files used in a test need a second copy on disk. Check link
existence against the complete set of streamed paths. The chapter
computations and comparisons are independent of this historical test.
"""
import hashlib,os,sys,tempfile,subprocess as sp,tarfile,csv,json
from pathlib import Path
root=Path('..').resolve()
dest=Path("verification/core/revision")
dest.mkdir(parents=True,exist_ok=True)
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
scratch=Path(tempfile.mkdtemp(prefix="check_release_",dir=os.environ['TMPDIR']))
print('Private replay',scratch)
git=['git','-C',str(root),'--no-optional-locks','-c','gc.auto=0']
commit='31e0af662ba32747b1d74fbb9b73b2102fbfedf1'
assert sp.check_output(git+['rev-parse','--verify',commit+'^{commit}'],text=True).strip()==commit
tracked=sp.check_output(git+['ls-tree','-r','--name-only','-z',commit]).decode().split('\0')[:-1]
assert not any(f.startswith("preflight/") for f in tracked)
assert len(tracked)==13011
def sha(file):
    with file.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
log=(root/'logs/revision_export.log').read_text().splitlines()
expected={r.split(' ')[1]:r.split(' ')[0] for r in log if len(r.split(' ')[0])==64 and len(r.split(' '))==2}
current={q['source']:q['sha256'] for q in csv.DictReader(open("verification/reference_files.tsv"),delimiter="\t")}
wanted={name.split('  ',1)[1] for name in (root/'verification/inputs.sha256').read_text().splitlines()}
wanted.update(['verification/check.py','verification/report_tables.py','verification/inputs.sha256',
   'code/review/local_links.py','code/review/reader.py','code/review/reader_frame.html.in',
   'investigations/assay_model/results/P12_samples.tsv','investigations/counts/results/adult_samples.tsv',
   'investigations/architecture/results/development_ratios.tsv','reviews/final/rna/equal_n.tsv',
   'reviews/final/panel_recount.tsv','reviews/audit_contacts/replacement/membership.tsv.gz',
   'reviews/audit_contacts/loops/calls.tsv','investigations/long_genes/results/relative_effects.tsv.gz'])
for name in ['counts.tsv.gz','tests.tsv.gz','paired.tsv.gz','libraries.tsv']:
    wanted.add('reviews/final/histone/'+name)
for name in ['raw_adult_site_map30.tsv.gz','endpoint_mask_sites.tsv.gz','residue_genes_initial_locations.tsv']:
    wanted.add('investigations/polycomb/results/'+name)
for name in ['adult_genes','salmon_adult_adjusted_genes','salmon_p12_adjusted_genes',
             'salmon_joint_adjusted_adult_genotype','salmon_joint_adjusted_early_genotype',
             'salmon_joint_adjusted_genotype_age_interaction']:
    wanted.add('investigations/rna/tables/'+name+'.tsv')
for n in (3,6):wanted.add(f'investigations/masking/results/rematch_ub_{n}_windows.parquet')
wanted.update([f for f in tracked if f.endswith(('.png','.md')) or f.startswith('reviews/final/coordinates/')])
wanted.update(['Review.html','Review.pdf'])
assert wanted<=set(tracked),wanted-set(tracked)
sizes=sp.check_output(git+['ls-tree','-rl','-z',commit]).decode().split('\0')[:-1]
bytes_by_name={line.split('\t',1)[1]:int(line.split('\t',1)[0].split()[-1]) for line in sizes}
print(len(wanted),'copied members, bytes',sum(bytes_by_name[f] for f in wanted))
seen={}
with sp.Popen(git+['archive','--format=tar',commit],stdout=sp.PIPE) as stream:
    with tarfile.open(mode='r|',fileobj=stream.stdout,bufsize=2**20) as archive:
        for member in archive:
            if member.isdir():continue
            name=member.name
            assert member.isfile() and name in bytes_by_name and name not in seen and bytes_by_name[name]==member.size
            key=hashlib.sha256()
            f=archive.extractfile(member)
            out=None
            if name in wanted:
                local=scratch/name
                assert local.resolve().is_relative_to(scratch)
                local.parent.mkdir(parents=True,exist_ok=True)
                out=local.open('xb')
            for block in iter(lambda:f.read(2**20),b''):
                key.update(block)
                if out:out.write(block)
            if out:out.close()
            digest=key.hexdigest()
            seen[name]=digest
            if name in expected:assert digest==expected[name],name
            if name in wanted:assert sha(scratch/name)==digest
    stream.stdout.read()
    assert stream.wait()==0
assert set(seen)==set(tracked) and sum(bytes_by_name.values())==4622082610
print('Read and hashed all',len(seen),'tracked paths.',sum(bytes_by_name.values()),'bytes')
catalog=set(seen)
for name in seen:catalog.update(str(p) for p in Path(name).parents)
(scratch/'catalog.json').write_text(json.dumps(sorted(catalog)))
with (dest/'inventory.tsv').open('w') as out:
    w=csv.writer(out,delimiter='\t',lineterminator='\n')
    w.writerow(['source','bytes','sha256','replayed_file','matches_later_release'])
    for f in sorted(seen):w.writerow([f,bytes_by_name[f],seen[f],int(f in wanted),int(seen[f]==current.get(f))])
# Read-only science scripts must be the actual inspected versions.
for name in ('verification/check.py','verification/report_tables.py','code/review/local_links.py'):
    assert seen[name]==sha(root/name)
env=dict(TMPDIR=str(scratch),HOME=str(scratch),LANG='C.UTF-8',PATH=str(Path(sys.executable).parent),
         OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
def run(python,program,output):
    result=sp.run([str(python),'-I','-B',program],env=env,cwd=scratch,stdout=sp.PIPE,stderr=sp.STDOUT)
    (dest/output).write_bytes(result.stdout)
    print(program,result.returncode,result.stdout.decode()[-240:])
    result.check_returncode()
run(sys.executable,'verification/check.py','check.log')
run(sys.executable,'verification/report_tables.py','reports.log')
# Both exact numerical programs run unchanged. For the two display tests
# direct existence checks to the complete archive catalog. Every file
# opened, including every PNG, is the original unmodified byte stream.
for name,before,after in [
 ('local_links.py','not dest.exists()','dest.relative_to(BASE).as_posix() not in CATALOG'),
 ('reader.py','target.exists()','target.relative_to(ROOT).as_posix() in CATALOG')]:
    path=scratch/'code/review'/name
    source=path.read_text()
    assert source.count(before)==1
    source="import json\nCATALOG=set(json.load(open('catalog.json')))\n"+source.replace(before,after)
    if name=='reader.py':
        assert source.count('OUT.write_text(output)')==1
        source=source.replace('OUT.write_text(output)',"OUT=ROOT/'recreated.html'\n    OUT.write_text(output)")
    isolated=path.with_name('test_'+name)
    isolated.write_text(source)
    python=sys.executable if name=='local_links.py' else work/'environments/mariner_env/bin/python'
    run(python,isolated.relative_to(scratch).as_posix(),name+'.log')
assert sha(scratch/'recreated.html')==seen['Review.html']
print('Byte-identical HTML',seen['Review.html'])
