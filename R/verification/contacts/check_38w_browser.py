"""Run the archived viewer assertions, plus whole-gene export checks, on
the R-generated HTML in a fresh offline Firefox profile. Run from research/R
with astra Python, a local Firefox binary and a private scratch TMPDIR.
"""
from pathlib import Path
import json, tempfile, os, sys, hashlib, subprocess
from PIL import Image
import pandas as pd

root = Path.cwd()
doc = root/"38_gene_contacts/genes.html"
source = (root/"../synthesis/code/explore_test.py").resolve()
assert hashlib.sha256(source.read_bytes()).hexdigest()=="b8d8877579b657ea378f995307879556b070435f7e500715efeb497372393f1b"
unit=dict(__file__=str(source),__name__="viewer_assertions")
exec(compile(source.read_text(),str(source),"exec"),unit)
page=doc.read_text()
print(sys.version,doc,hashlib.sha256(doc.read_bytes()).hexdigest(),flush=True)
example=unit["check_values"](page)
table=pd.read_table(root/"38_gene_contacts/examples/viewer/Ank3_P12_F/Ank3_5kb.tsv")
assert table.shape==(124,77)
# The original reader checked one interval. Cover all 124 rows of the
# independently produced R export and every column, in the same browser.
extra=r"""
  const expected=@@TABLE@@;
  test(out[0].every((v,k)=>v===expected.columns[k]),"all 77 headers");
  for(let j=0;j<expected.data.length;j++){
    if(!out[j+1].every((v,k)=>{
      const z=expected.data[j][k];
      return typeof z==="string"?v===z:Math.abs(+v-z)<1e-10;
    })) throw Error("export differs in row "+(j+1));
  }
  test(expected.data.length===124,"all 124 rows of Ank3");
"""
extra=extra.replace("@@TABLE@@",json.dumps(dict(columns=list(table),data=table.values.tolist()),allow_nan=False))
message=unit["MESSAGE"].replace("@@EXPECTED@@",json.dumps(example))
anchor='  el("zoom").click();'
assert anchor in message
message=message.replace(anchor,extra+anchor,1)
assert "@@" not in message and page.count("</body>")==1
scratch=Path(tempfile.mkdtemp(prefix="38w_browser_",dir=os.environ["TMPDIR"]))
test=scratch/"examine.html"
test.write_text(page.replace("</body>",message+"</body>"))
profile=scratch/"profile"
profile.mkdir()
prefs={
 "app.update.enabled":False,
 "browser.shell.checkDefaultBrowser":False,
 "browser.startup.homepage":"about:blank",
 "browser.startup.page":0,
 "browser.newtabpage.enabled":False,
 "browser.safebrowsing.downloads.enabled":False,
 "browser.safebrowsing.phishing.enabled":False,
 "browser.safebrowsing.malware.enabled":False,
 "browser.discovery.enabled":False,
 "captivedetect.canonicalURL":"",
 "datareporting.healthreport.uploadEnabled":False,
 "datareporting.policy.dataSubmissionEnabled":False,
 "network.captive-portal-service.enabled":False,
 "network.connectivity-service.enabled":False,
 "network.dns.disablePrefetch":True,
 "network.prefetch-next":False,
 "network.proxy.type":1,
 "network.proxy.http":"127.0.0.1",
 "network.proxy.http_port":9,
 "network.proxy.ssl":"127.0.0.1",
 "network.proxy.ssl_port":9,
 "network.proxy.no_proxies_on":"",
 "network.trr.mode":5,
 "toolkit.telemetry.enabled":False,
 "toolkit.telemetry.server":"data:,",
}
(profile/"user.js").write_text("\n".join(f"user_pref({json.dumps(k)},{json.dumps(v)});" for k,v in prefs.items()))
env=os.environ.copy()
env.update(HOME=str(scratch),XDG_RUNTIME_DIR=str(scratch),XDG_CACHE_HOME=str(scratch),
           MOZ_HEADLESS="1",MOZ_CRASHREPORTER_DISABLE="1")
print("Private profile",profile,flush=True)
print(subprocess.check_output(["firefox","--version"],env=env,text=True),flush=True)
directory=root/"verification/contacts"
for width in (1320,390):
    for view in ("test","visual"):
        h=950 if view=="test" else 1260 if width==1320 else 1930
        target=test if view=="test" else doc
        output=directory/f"38w_{view}_{width}.png"
        if output.exists(): raise FileExistsError(output.name)
        gene="Ank3/P12/F" if view=="visual" and width==390 else "Kirrel3/Adult/H"
        args=["firefox","--headless","--profile",str(profile),"--window-size",f"{width},{h}","--screenshot",
              str(output),target.as_uri()+"#"+gene]
        print(args,flush=True)
        run=subprocess.run(args,env=env,timeout=75,capture_output=True,text=True)
        if run.returncode or not output.is_file():
            print(run.stdout,run.stderr)
            raise RuntimeError((width,view,run.returncode))
        with Image.open(output) as image:
            print("Saved",output.name,image.size,hashlib.sha256(output.read_bytes()).hexdigest(),flush=True)
            assert image.size==(width,h)
            if view=="test": assert image.getpixel((5,5))[:3]==(19,107,67)
print("PASS browser navigation, plot size, both cohorts, all four DNA quantities and 9548 exported entries")
