"""From research/R run python3 -B verification/inventory.py.
Read-only inventory and source navigation. No scientific calculation is done here.
Paths beginning R/ and Git storage are deliberately outside the reference.
"""
from pathlib import Path
import os, ast, csv, re, hashlib, collections
root = Path.cwd().parent
assert Path("documentation/assignment/GOAL.md").exists() and root.name == "research"
paths = []
for base, dirs, files in os.walk(root, followlinks=False):
    dirs[:] = sorted(d for d in dirs if d != ".git" and (Path(base)/d != root/"R"))
    paths.extend(Path(base)/f for f in files)
paths.sort(key=lambda f:(0 if f.is_relative_to(root/"investigations") else 1, str(f)))
def table(name, cols):
    f = open("verification/"+name+".tsv","w",newline="")
    w = csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(cols.split())
    return w
files = table("reference_files","source bytes kind sha256 identical_to")
sources = table("source_inventory","source sha256 lines kind identical_to")
sections = table("source_sections","source line end name")
links = table("source_dependencies","source line imports")
snips = table("embedded_code","source line indicator")
counts = collections.Counter()
unique = {}
code = set("r py cpp sh bash h hpp Rmd rmd mjs js c pl awk ipynb pyx java patch diff cmd rnw".lower().split())
documents = set("md log txt out err html source preaudit halfpair old org rst".split())
pattern = re.compile(r"^\s*((?:~~~|```)(?:[Rr]|python|sh|bash|cpp)\b|(?:[Rr]script|R)\s+.*?-e\b|.*?\bpython[0-9.]*(?:\s+-\w+)*\s+(?:-c\b|.*?<<)|(?:library|source)\(|(?:from\s+\S+\s+)?import\s+(?:numpy|pandas|scipy|statsmodels|matplotlib|polars)|.*?\bawk\s+['\"])")
for p in paths:
    rel = str(p.relative_to(root))
    if p.is_symlink():
        files.writerow([rel,0,'symlink','',''])
        continue
    size = p.stat().st_size
    suffix = p.suffix[1:].lower()
    extra = p.name.split('.')[-2].lower() if p.name.count('.')>=2 else ''
    is_code = suffix in code or extra in code or p.name in ('Makefile','Snakefile')
    is_doc = suffix in documents
    if not suffix and size:
        with p.open("rb") as handle:
            prefix = handle.read(100)
        is_code |= prefix.startswith(b"#!")
    if is_code: kind = 'program'
    elif is_doc: kind = 'record'
    else: kind = 'artifact'
    counts[kind]+=1
    digest = hashlib.sha256()
    with p.open('rb') as handle:
        for chunk in iter(lambda:handle.read(2**20), b''):
            digest.update(chunk)
    key = digest.hexdigest()
    same = unique.get(key,"")
    unique.setdefault(key,rel)
    files.writerow([rel,size,kind,key,same])
    if not (is_code or is_doc): continue
    if not is_code and size > 25000000: continue
    s = p.read_text(errors="replace")
    if is_doc and not is_code:
        for line,x in enumerate(s.splitlines(),1):
            m = pattern.match(x[:700])
            if m: snips.writerow([rel,line,m.group().strip().split(' ')[0][:24]])
        continue
    sources.writerow([rel,key,len(s.splitlines()),suffix,same])
    if suffix=='py':
        try: script = ast.parse(s)
        except (SyntaxError, ValueError):
            sections.writerow([rel,0,0,"inspect manually"])
            continue
        for node in ast.walk(script):
            if isinstance(node,(ast.FunctionDef,ast.ClassDef,ast.AsyncFunctionDef)):
                sections.writerow([rel,node.lineno,node.end_lineno,node.name])
            if isinstance(node,ast.ImportFrom) and node.module:
                links.writerow([rel,node.lineno,node.module])
            if isinstance(node,ast.Import):
                for imp in node.names: links.writerow([rel,node.lineno,imp.name])
    else:
        for line,x in enumerate(s.splitlines(),1):
            m = re.match(r"\s*([.a-zA-Z_][.a-zA-Z_0-9]*)\s*(?:<-|=)\s*function\s*\(",x)
            if m: sections.writerow([rel,line,"",m.group(1)])
            m = re.match(r"\s*source\s*\([\x22\x27]([^\x22\x27]+)",x)
            if m: links.writerow([rel,line,m.group(1)])
            if re.search(r"<<-?\s*['\x22]?(?:PY|R\b|EOF)",x[:200]):
                snips.writerow([rel,line,"here document"])
print(counts, "distinct files by hash",len(unique))
