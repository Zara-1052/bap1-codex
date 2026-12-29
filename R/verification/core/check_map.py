"""Offline rendering and interaction checks, from research/R with astra -B.
No browser profiles are reused and no database or server is needed.
"""
from pathlib import Path
import csv,json,os,tempfile,subprocess,hashlib
from PIL import Image
file=Path('verification/map.html').resolve()
src=file.read_text()
records=json.loads(src.split('<script type="application/json" id="data">')[1].split('</script>')[0])
with Path('verification/coverage.tsv').open() as f:
    original=list(csv.DictReader(f,delimiter='\t'))
assert len(original)==len(records)>0
links=set()
for n,(row,x) in enumerate(zip(original,records),2):
    assert n==x['entry'] and row=={k:x[k] for k in row},n
    for key in ('section','source','guide','output','evidence'):
        path=Path('..' if key=='source' else '.')/x[key].split('#')[0]
        assert path.exists() and path.resolve().is_relative_to(Path('..').resolve()),(key,path)
        links.add(path)
for k in ['limits','historical','tools','differences','sensitivity']:
    with Path('verification',k+'.tsv').open() as f:
        t=list(csv.DictReader(f,delimiter='\t'))
    assert [int(r['entry']) for r in t]==[r['entry'] for r in records if k in r['filters'].split()]
print(len(records),'roles checked against the TSV,',len(links),'distinct path targets')
print('Page SHA-256',hashlib.sha256(file.read_bytes()).hexdigest())
home=Path(tempfile.mkdtemp(dir=os.environ['TMPDIR'],prefix='map_test_'))
prefs={"app.update.enabled":False,"browser.shell.checkDefaultBrowser":False,
 "browser.startup.homepage":"about:blank","browser.startup.page":0,"browser.newtabpage.enabled":False,
 "browser.safebrowsing.downloads.enabled":False,"browser.safebrowsing.phishing.enabled":False,
 "browser.safebrowsing.malware.enabled":False,"browser.discovery.enabled":False,
 "captivedetect.canonicalURL":"","datareporting.healthreport.uploadEnabled":False,
 "datareporting.policy.dataSubmissionEnabled":False,"network.captive-portal-service.enabled":False,
 "network.connectivity-service.enabled":False,"network.dns.disablePrefetch":True,
 "network.prefetch-next":False,"network.proxy.type":1,"network.proxy.http":"127.0.0.1",
 "network.proxy.http_port":9,"network.proxy.ssl":"127.0.0.1","network.proxy.ssl_port":9,
 "network.proxy.no_proxies_on":"","network.trr.mode":5,"toolkit.telemetry.enabled":False,
 "toolkit.telemetry.server":"data:,"}
# Instrument the local test copy only. Mark exact assertion success
# with a small teal square at the top left of the viewport.
checks=r"""
<script>
(function(){
 let phase="start";
 try {
  const check=(x,key)=>{if(!x)throw Error(key);phase=key};
  const first=()=>el("rows").querySelector("article");
  check(found.length===data.length&&el("rows").childElementCount===25,"initial count");
  check(el("back").disabled&&!el("forward").disabled,"navigation");
  check(first().querySelector(".source").getAttribute("href")==="../../"+encodeURI(data[0].source),"source");
  el("forward").click();check(first().querySelector(".number").textContent==="Row 27","advance");
  el("prev").click();check(start===0,"return");
  scope.value="differences";scope.dispatchEvent(new Event("change"));
  check(found.length>0&&found.every(r=>r.filters.includes("differences")),"scope");
  q.value="not_a_word_qst789z";q.dispatchEvent(new Event("input"));
  check(found.length===0&&el("forward").disabled,"empty result");
  el("clear").click();
  chapter.value="14_perturbations";chapter.dispatchEvent(new Event("change"));
  check(found.length>0&&found.every(r=>r.chapter==="14_perturbations"),"chapter");
  for(const item of document.querySelectorAll(".examples a")){
    item.click();check(found.length>0,"example "+item.textContent);
  }
  document.querySelector(".examples a").click();
  check(found.some(r=>r.section.endsWith("14c_directions.R")),"Brd4 crosswalk");
  check(first().querySelector("summary")&&first().querySelector("code").textContent.length===64,"source hash");
  el("clear").click();
  check(found.length===data.length&&start===0,"reset");
  check(document.documentElement.scrollWidth<=innerWidth+1,"width");
  window.scrollTo(0,0);
  const box=document.createElement("div");
  box.style="position:fixed;left:0;top:0;width:10px;height:10px;background:rgb(15,137,111);z-index:100";
  document.body.appendChild(box);
 }catch(e){
  let msg=document.createElement("div");msg.textContent=phase+" / "+String(e);
  msg.style="position:fixed;left:0;top:0;background:#aa0000;color:white;z-index:200;padding:30px";
  document.body.append(msg);
 }
})();
</script>
"""
test=home/'map.html'
test.write_text(src.replace('</main></body>',checks+'</main></body>'))
print('Private QA directory',home,flush=True)
for width,height in [(1360,980),(900,1060),(390,1080)]:
    profile=home/('profile'+str(width))
    profile.mkdir()
    (profile/'user.js').write_text('\n'.join(f'user_pref({json.dumps(k)},{json.dumps(v)});' for k,v in prefs.items()))
    png=home/(str(width)+'.png')
    env=dict(os.environ,HOME=str(home),XDG_RUNTIME_DIR=str(home),MOZ_HEADLESS="1")
    subprocess.run(["firefox","--headless","--profile",str(profile),"--window-size",f"{width},{height}",
                   "--screenshot",str(png),test.as_uri()],env=env,check=True,timeout=65)
    with Image.open(png) as x:
        assert x.getpixel((4,4))[:3]==(15,137,111),png
    print("PASS local navigation, filters, examples, path labels and width",width,flush=True)
