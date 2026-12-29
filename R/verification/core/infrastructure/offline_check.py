# Run from research/R with the existing astra Python and -B. Read metadata,
# never launch, modify or install the historical programs or environments.
from pathlib import Path
from collections import Counter
from importlib import metadata
from zipfile import ZipFile
from hashlib import sha256, md5
import csv, json, re, base64, sys, subprocess

folder=Path('verification/core/infrastructure')
repo=Path('..')
env=repo/'environments'
work=Path('/data2/codex/work')
archive=repo/'astra-bap1'
def read_tsv(path):
    with path.open(encoding='utf-8') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def save(name,fields,rows):
    with (folder/(name+'.tsv')).open('w',encoding='utf-8') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)
def hashfile(file):
    return sha256(file.read_bytes()).hexdigest()

# 1. The second preparation tree is a duplicate even for the two early
# lab talks. Ignore Finder layout files, which contain no program text.
old=read_tsv(Path('verification/reference_files.tsv'))
candidates=[x['source'] for x in old if x['source'].startswith('astra-bap1/')
            and Path(x['source']).name!='.DS_Store']
paired=[]
for name in candidates:
    original=hashfile(repo/name)
    other=hashfile(repo/'codex'/name)
    paired.append([name,'codex/'+name,original,other,original==other])
save('preparation',['source','second','sha256','second_sha256','same'],paired)
print('Copies of the preparation record',len(paired),Counter(p[-1] for p in paired))
assert all(p[-1] for p in paired)

# The research source collection had an explicit content manifest.
# Check packaged paths instead of looking for the author's original Mac.
attachments=[]
pkg=archive/'astra-sources'
links=re.findall(r'^\| \[([^\]]+)\]\(<[^>]+>\) .*?`([a-f0-9]{64})` \|$',
                 (pkg/'INDEX.md').read_text(),re.M)
for name,expected in links:
    path=pkg/name
    assert path.is_relative_to(pkg) and '..' not in Path(name).parts
    actual=hashfile(path)
    attachments.append([name,expected,actual,actual==expected])
assert set(p.relative_to(pkg).as_posix() for p in pkg.rglob('*') if p.is_file()
           and p.name not in ('INDEX.md','.DS_Store'))==set(row[0] for row in attachments)
save('source_bundle',['name','expected','actual','same'],attachments)
print('Attachments',len(links),Counter(p[-1] for p in attachments))
assert all(p[-1] for p in attachments)
for name in ['GOAL.md','STYLE.md','PROCESS.md','EQUIVALENCE.md','AGENTS.source.md']:
    assert hashfile(Path('documentation/assignment')/name)==hashfile(repo/'discussion/r-translation'/name),name

# 2. The vendored modules in the installation test belong to a wheel.
# Establish that identity independently of the duplicate paths and names.
base=next((archive/'preflight-test').glob('integration-*/wheel-source'))
record=next(base.glob('*.dist-info/RECORD'))
with record.open() as f: index={r[0]:r[1:] for r in csv.reader(f)}
wheel=next((base.parent/'wheels').glob('packaging-*.whl'))
rows=[]
with ZipFile(wheel) as z:
    assert z.testzip() is None
    for path in sorted((base/'packaging').rglob('*.py')):
        relative=path.relative_to(base).as_posix()
        checksum,size=index[relative]
        data=path.read_bytes()
        expected=base64.urlsafe_b64decode(checksum.split('=',1)[1]+'==').hex()
        rows.append([path.relative_to(repo),relative,expected,sha256(data).hexdigest(),
                     int(size)==len(data),data==z.read(relative)])
save('packaging',['source','module','record','observed','length_ok','wheel_ok'],rows)
print('Offline packaging modules',len(rows))
assert len(rows)==22 and all(t[2]==t[3] and t[-1] and t[-2] for t in rows)

# 3. The two consultation wrappers differ in their tests for output.
# Compare hashes without reprinting prompts, response text or user data.
rows=[]
for answer in sorted((repo/'reviews').glob('*/answer.json')):
    x=json.loads(answer.read_bytes())
    group=answer.parent.name
    used=x['modelUsage']
    providers=sorted(k for k,v in used.items() if v.get('outputTokens',0)>0)
    requested='claude-opus-5-5'
    ok=x.get('subtype')=='success' and not x.get('is_error') and bool(x.get('result'))
    expected=('<!-- reviews/'+group+'/response.md -->\n\n'+x['result']+'\n').encode()
    digest=sha256(expected).hexdigest()
    result=hashfile(answer.with_name('response.md'))
    rows.append([group,ok and requested in used,ok and bool(providers),requested in providers,
        ','.join(providers),digest,result,result==digest])
save('consultations',['review','passes_first_key_test','passes_later_output_test','requested_supplied_output',
    'models_with_output','computed_response','recorded_response','same'],rows)
print('Review receipts',len(rows),'model output attribution',Counter(r[4] for r in rows))
assert all(t[2] and t[-1] for t in rows)

# 4. Environment reads are restricted to local inventory fields.
# Never print installation channels or external credentials. A missing
# item in the earlier inventory is kept separate from a version change.
def canonical(name):
    return re.sub('[-_.]+','-',name).lower()
def pip_manifest(file):
    return {canonical(name):version for name,version in (
        s.split('==',1) for s in file.read_text().splitlines() if '==' in s)}
versions=[]
imports=[]
all_records=[]
def compare(label,kind,original,later):
    for name in sorted(set(original)|set(later)):
        a,b=original.get(name,''),later.get(name,'')
        status='same' if a==b else 'later addition' if not a else 'absent' if not b else 'changed'
        versions.append([label,kind,name,a,b,status])
    print(label,kind,Counter(r[-1] for r in versions if r[:2]==[label,kind]))
for label in ['astra','evoc_strands','mariner_env','paper-docs']:
    prefix=work/'environments'/label
    folders=[prefix] if label=='paper-docs' else sorted((prefix/'lib').glob('python3.??/site-packages'))
    assert len(folders)==1,folders
    packages=metadata.distributions(path=list(map(str,folders)))
    # importlib reports the first distribution found. Keep all
    # distribution records to expose duplicate metadata as well.
    current={}
    for dist in packages:
        name=canonical(dist.metadata['Name'])
        current.setdefault(name,dist.version)
        all_records.append([label,name,dist.version])
    if label!='paper-docs':
        interpreter=prefix/'bin/python'
        info=json.loads(subprocess.check_output([interpreter,'-I','-B','-c',
             'import sys,importlib.metadata as m,numpy as n,json; print(json.dumps([sys.version.split()[0],m.version("numpy"),n.__version__,n.__file__]))'],text=True))
        assert Path(info[-1]).is_relative_to(prefix)
        observed=[v for k,n,v in all_records if k==label and n=='numpy']
        imports.append([label,info[0],','.join(sorted(observed)),*info[1:]])
        current['numpy']=info[1]
    if label=='paper-docs':
        old={'python-docx':'1.2.0','lxml':'6.2.1','typing-extensions':'4.16.0'}
    else:
        old=pip_manifest(env/'verified'/(label+'.txt'))
    compare(label,'Python',old,current)
    if label=='astra':
        compare(label,'Initial to archived',pip_manifest(env/'astra-initial.txt'),old)
    if label not in ('astra','mariner_env'): continue
    def version(r): return '/'.join(r[k] for k in ('version','build','subdir'))
    current={}
    for src in sorted((prefix/'conda-meta').glob('*.json')):
        r=json.loads(src.read_bytes())
        assert r['name'] not in current
        current[r['name']]=version(r)
    old={r['name']:version(r) for r in read_tsv(env/'verified'/(label+'_conda.tsv'))}
    compare(label,'Conda',old,current)
save('numpy_runtime',['environment','python','all_distributions','selected_metadata','imported_version','origin'],imports)
save('distributions',['environment','distribution','version'],sorted(all_records))
for row in imports: print('NumPy',row[:-1])
save('python_versions',['environment','inventory','name','earlier','later','status'],versions)
for row in versions:
    if row[-1]!='same' and row[1]!='Initial to archived': print(row)
packed=env/'mariner_env-packed'
checks=[]
for line in (packed/'SHA256SUMS').read_text().splitlines():
    expected,name=line.split()
    checks.append([name,expected,hashfile(packed/name)])
for r in read_tsv(env/'segmentation.tsv'):
    package=r['name']+'_'+r['version']+'.tar.gz'
    path=work/'downloads/segmentation-R'/package
    assert md5(path.read_bytes()).hexdigest()==r['publication_md5']
    checks.append([package,r['publication_md5'],md5(path.read_bytes()).hexdigest()])
save('software_files',['record','expected','observed'],checks)
print('Environment and segmentation receipts',len(checks))
assert all(t[1]==t[2] for t in checks)

for label,source in [('analysis_versions','first_inventory.sh.txt'),('analysis_versions_all','current.sh')]:
    log=(repo/'logs'/(label+'.log')).read_text()
    assert hashfile(env/source)+'  research/environments/current.sh' in log
    print('Inventory program',source,'hash confirmed;',log.splitlines()[-1])
assert all(row[-1]=='same' or row[1]=='Initial to archived' for row in versions)
