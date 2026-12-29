"""Run from research/R with astra -B. Cross-reference the marked lines.
No original commands in these documents or source fragments are executed.
"""
from pathlib import Path
from collections import Counter,defaultdict
import csv,hashlib,re,html
base=Path('verification')
def read(stem):
    with (base/(stem+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def save(stem,columns,entries):
    with (base/(stem+'.tsv')).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(entries)
reviews=defaultdict(list)
for group in ('core','rna','contacts','chromatin'):
    for row in read(group+'/embedded_review'):
        assert Path(row['section']).exists(),row
        reviews[row['source']].append(row)
copies={(x['source'],int(x['line'])):(x['original'],int(x['original_line']))
        for x in read('core/catalog/copied_markers') if x['same']=='TRUE'}
earlier={r['second']:r['source'] for r in read('core/infrastructure/preparation') if r['same']=='True'}
marks=read('embedded_code')
all_keys={(t['source'],int(t['line'])) for t in marks}
assert len(all_keys)==len(marks)
seen={}
detail=[]
for item in marks:
    source=item['source']
    pos=int(item['line'])
    if (source,pos) in copies:
        original,line=copies[source,pos]
        how='notebook copy'
    elif source in earlier:
        original,line=earlier[source],pos
        how='preparation duplicate'
    else:
        original,line=source,pos
        how='direct'
    assert (original,line) in all_keys and original in reviews,(original,line)
    if original not in seen:seen[original]=(Path('..')/original).read_bytes().splitlines()
    value=seen[original][line-1]
    if how!='direct':
        assert (Path('..')/source).read_bytes().splitlines()[pos-1]==value,(source,pos)
    roles=reviews[original]
    fields=['classification','rationale','section']
    detail.append([source,pos,item['indicator'],how,original,line,hashlib.sha256(value).hexdigest(),
                   *[' | '.join(dict.fromkeys(x[k] for x in roles)) for k in fields]])
assert set(seen)==set(reviews)
save('embedded_review','source line indicator resolution original original_line line_sha256 classification rationale section',detail)
print('Marked locations',len(detail),'files',len({r[0] for r in detail}),'by use',Counter(r[3] for r in detail))
print('Direct locations',len({(r[4],r[5]) for r in detail}),'in',len(reviews),'records',
      'including',sum(len(v)>1 for v in reviews.values()),'with joint reviews')
print('Distinct roles',Counter(r['classification'] for ls in reviews.values() for r in ls))

# Independently identify all preformatted excerpts in the two reports.
# The old reports store each Markdown source in a named template. Tag
# the source of the excerpt, without duplicating the private body text.
blocks=[]
for name in ('Review','Synthesis'):
    path=Path('..')/(name+'.html')
    text=path.read_text()
    templates=re.findall(r'<template\b[^>]*>(.*?)</template>',text,re.S)
    total=len(re.findall('<pre>',text))
    count=0
    for t in templates:
        if '<pre>' not in t:continue
        target=re.search(r'<a class="path"[^>]*href="([^"]+)"',t)
        assert target
        from urllib.parse import unquote
        source=unquote(target[1])
        origin=(Path('..')/source)
        assert origin.is_file(),source
        markdown=origin.read_text()
        for n,b in enumerate(re.findall(r'<pre>(.*?)</pre>',t,re.S),1):
            language=re.search(r'class="language-([^"]+)"',b)
            raw=html.unescape(re.sub(r'</?code\b[^>]*>','',b))
            search=raw.strip()
            # Markdown rendering may drop indentation or an empty line.
            at=markdown.find(search)
            direct=at>=0
            normalized=' '.join(search.split()) in ' '.join(markdown.split())
            first=markdown.count('\n',0,at)+1 if direct else ''
            blocks.append([name+'.html',source,n,language[1] if language else 'plain',
                           len(raw.splitlines()),hashlib.sha256(raw.encode()).hexdigest(),
                           direct,normalized,first])
            count+=1
    assert count==total
save('core/reader_blocks','reader source block language lines decoded_sha256 literal equal_words first_line',blocks)
print('HTML excerpts',len(blocks),'agreement',Counter((r[6],r[7]) for r in blocks))
for r in blocks:
    if not r[7]:print('Inspect',r[:5])
