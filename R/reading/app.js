"use strict";
(function(){
const $=id=>document.getElementById(id), root=$("content"), tools=$("tools"), nav=$("navitems"), foot=$("foot"), main=$("main");
const library=window.book, files=window.files, names=Object.keys(files), dirSet=new Set(["."]);
const parts=p=>p.split("/"), base=p=>parts(p).pop(), parent=p=>p.includes("/")?p.slice(0,p.lastIndexOf("/")):".";
const encoded=p=>parts(p).map(encodeURIComponent).join("/");
const exists=(o,k)=>Object.prototype.hasOwnProperty.call(o,k);
const number=n=>Number(n).toLocaleString("en-US");
const units=n=>n<1000?n+" B":n<1e6?(n/1000).toFixed(1)+" kB":n<1e9?(n/1e6).toFixed(2)+" MB":(n/1e9).toFixed(2)+" GB";
function el(tag,value,cls){
 const x=document.createElement(tag);if(cls)x.className=cls;
 if(value!==null&&value!==undefined)x.textContent=String(value);return x;
}
function link(h,t,c){const a=el("a",t,c);a.setAttribute("href",h);return a}
function button(t,fn,c){const b=el("button",t,c);b.type="button";b.addEventListener("click",fn);return b}
function router(p,a=""){
 if(p==="index.html")return "#read/README.md";
 if(exists(library,p))return "#read/"+encoded(p)+(a?"::"+encodeURIComponent(a):"");
 if(dirSet.has(p))return "#dir/"+encoded(p);
 if(files[p]&&files[p][2]==="open")return encoded(p);
 return "#file/"+encoded(p)+(a?"::"+encodeURIComponent(a):"")
}
const dirs=new Map();
function addDir(d,item){if(!dirs.has(d))dirs.set(d,[]);dirs.get(d).push(item)}
for(const p of names){
 addDir(parent(p),p);
 let d=parent(p);
 while(!dirSet.has(d)){dirSet.add(d);addDir(parent(d),d);d=parent(d)}
}
const pageName=p=>{
 if(!exists(library,p))return base(p);
 const h=library[p][0];
 return h===p?base(p).replace(/\.md$/,"").replaceAll("_"," "):h
};
const home="README.md",how="MAC.md",takeaways="documentation/results-and-limits.md",change="documentation/changes.md";
const chapterOf=p=>{const g=parts(p)[0]+"/README.md";return exists(library,g)?g:home};
const groups=[
 [1,9,"DNA measurements"],[10,19,"RNA and gene identity"],[20,28,"Chromatin and calibration"],
 [29,29,"Polycomb and other marks"],[30,39,"Contacts and nuclear structure"],
 [40,49,"Development and gene bodies"],[50,59,"CpGs and strand chemistry"],
 [60,69,"Cell identity and assays"],[70,79,"Tet studies and shared sites"],
 [80,89,"Prediction and mechanisms"],[90,97,"Rechecks and lab figures"]
];
const chapters=Object.keys(library).filter(k=>/^[0-9]{2}_[^/]+\/README\.md$/.test(k)).sort();
function range(n){return String(n).padStart(2,"0")}
function splitTitle(p){
 const t=pageName(p).replace(/^Section\s+/i,"");
 const m=t.match(/^(\d{1,2}[A-Za-z]{0,4}(?:–[a-z]+)?)\s*(?:[·•.:—\-]\s*|\s+)(.*)$/);
 return m&&m[2]?[m[1],m[2]]:[p.slice(0,2),t];
}
const chaptersByFolder=Object.fromEntries(chapters.map(p=>[p.split("/")[0],p]));
const pages=Object.keys(library);
const fold=s=>s.toLowerCase().normalize("NFKC").replace(/[_\/.·–—:,\-]+/g," ").replace(/\s+/g," ").trim();
const searchable=pages.map(p=>fold(p+" "+pageName(p)+" "+library[p][2].replace(/<[^>]*>/g," ")));
const fileNames=names.map(p=>fold(p));
let active="",lastActive="", currentGroup=null;
function addNav(target,name,where=nav){
 const a=link(target,name);where.append(a);return a
}
function selected(a,p){if(active===p)a.setAttribute("aria-current","page")}
function makeNav(){
 nav.replaceChildren();
 const usual=[[home,"Reading path"],[takeaways,"Results and limits"],[change,"Change a decision"],[how,"What's on this Mac"]];
 for(const [p,name] of usual)selected(addNav(router(p),name),p);
 nav.append(el("div","Chapters by question","label"));
 for(const [first,last,title] of groups){
   const details=el("details"),label=el("summary");
   label.append(el("b",first===last?range(first):range(first)+"–"+range(last)),el("span",title));
   details.append(label);
   for(const p of chapters) {
     const n=parseInt(p.slice(0,2));
     if(n<first||n>last)continue;
     const [id,titleText]=splitTitle(p), a=addNav(router(p),null,details);
     a.append(el("small",id),el("span",titleText));a.title=p;
     if(chapterOf(active)===p){details.open=true;currentGroup=first;a.setAttribute("aria-current","page")}
   }
   if(active===home&&first===1)details.open=true;
   nav.append(details);
 }
 nav.append(el("div","Look up a result","label"));
 for(const [href,label] of [["verification/map.html","Source and evidence map"],["38_gene_contacts/genes.html","Interactive gene viewer"],[router("verification/README.md"),"How to verify"],["#dir/.","Files and data locations"],[router("documentation/execution.md"),"EC2 instructions"]])addNav(href,label);
 if(active!==lastActive){
   const a=nav.querySelector("[aria-current]");
   if(a&&a.getClientRects().length)nav.scrollTop=Math.max(0,a.getBoundingClientRect().top-nav.getBoundingClientRect().top+nav.scrollTop-105);
   else nav.scrollTop=0;
 }
 lastActive=active;
}
function labelFor(row){
 if(!row)return "Folder";
 if(row[1]===0)return row[2]?"Preview · EC2":"EC2 only";
 if(row[1]!==1&&row[2]==="table")return "Plain TSV";
 return "On this Mac";
}
function search(){
 const value=$("search").value.trim();
 if(!value){makeNav();return}
 const terms=fold(value).split(" ").filter(Boolean);
 const match=s=>terms.every(t=>s.includes(t));
 const matches=pages.filter((p,i)=>match(searchable[i]));
 matches.sort((a,b)=>Number(!match(fold(pageName(a)+" "+a)))-Number(!match(fold(pageName(b)+" "+b))));
 const fileHits=names.filter((p,i)=>!exists(library,p)&&match(fileNames[i]));
 if(!value.trim()){makeNav();return}
 nav.replaceChildren();nav.scrollTop=0;
 nav.append(el("div",number(matches.length)+" guides","label"));
 function show(paths,start,count,holder,view){
   for(const p of paths.slice(start,start+count)){
    const a=addNav(router(p),view?pageName(p):base(p),holder);
    a.append(el("small",view?p:parent(p)+" · "+labelFor(files[p])));
    selected(a,p)
   }
   if(paths.length>start+count){
     const b=button("More results",()=>{b.remove();show(paths,start+count,count,holder,view)});
     holder.append(b);
   }
 }
 const a=el("div"),b=el("div");nav.append(a);
 show(matches,0,14,a,true);
 nav.append(el("div",number(fileHits.length)+" files","label"),b);show(fileHits,0,25,b,false);
 const guide=addNav("verification/map.html#q="+encodeURIComponent(value),"Search the evidence map");
 guide.className="boundary";
}
function drawer(show){document.body.classList.toggle("drawer",show);$("menu").setAttribute("aria-expanded",String(show))}
$("menu").onclick=()=>drawer(!document.body.classList.contains("drawer"));
$("skip").onclick=e=>{e.preventDefault();main.focus()};
let timer;
$("search").oninput=()=>{clearTimeout(timer);timer=setTimeout(search,100)};
$("search").onkeydown=e=>{if(e.key==="Enter"){clearTimeout(timer);search();nav.querySelector("a")?.click()}};
document.addEventListener("keydown",e=>{
 if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==="k"){
   e.preventDefault();if(innerWidth<=820)drawer(true);$("search").focus();$("search").select()
 }
 if(e.key==="Escape"){drawer(false);$("search").blur()}
});
nav.addEventListener("click",e=>{if(e.target.closest("a"))drawer(false)});
function crumbs(p,where){
 const section=chaptersByFolder[parts(p)[0]];
 const line=el("div",null,"context");
 line.append(link(router(home),"BAP1"));
 if(section&&section!==p)line.append(el("span","/"),link(router(section),parts(p)[0].replaceAll("_"," ")));
 if(p!==home)line.append(el("span","/"),el("span",where));
 else line.append(el("span","/"),el("span","Reading path"));
 tools.append(line)
}
function footer(p){
 const i=chapters.indexOf(p);
 if(i>=0&&i>0)foot.append(link(router(chapters[i-1]),"← "+parts(chapters[i-1])[0].replaceAll("_"," ")));
 else foot.append(link(router(home),"Reading path"));
 foot.append(link("#dir/"+encoded(parent(p)),"Browse this folder"));
 if(i>=0&&i+1<chapters.length)foot.append(link(router(chapters[i+1]),parts(chapters[i+1])[0].replaceAll("_"," ")+" →"));
 else foot.append(link(router(how),"Mac edition guide"))
}
function scrollToAnchor(key){
 if(!key){window.scrollTo(0,0);return}
 const node=document.getElementById(key);
 if(node){node.scrollIntoView({block:"start"});if(key.startsWith("L"))node.classList.add("focus")}
 else window.scrollTo(0,0);
}
function readPage(p,anchor){
 if(!exists(library,p))return unknown(p);
 const [title,menu,markup]=library[p];crumbs(p,p===how?"Mac edition":p===parent(p)+"/README.md"?parent(p).replaceAll("_"," "):base(p).replace(/\.md$/,"").replaceAll("_"," "));
 root.className="prose"+(p===home?" homepage":"");
 root.innerHTML=markup;
 showExamples(p);
 if(!root.querySelector("h1"))root.prepend(el("h1",pageName(p)));
 for(const t of root.querySelectorAll("table")){
   const w=el("div",null,"sheet");w.tabIndex=0;t.before(w);w.append(t)
 }
 if(menu.length){
   const sel=el("select");sel.setAttribute("aria-label","Jump to heading");
   sel.add(new Option("On this page",""));
   for(const [id,text,tag] of menu)sel.add(new Option((tag==="h3"?"    · ":"")+text,id));
   sel.onchange=()=>{if(sel.value)goto(p,sel.value);else goto(p)};
   if(menu.some(m=>m[0]===anchor))sel.value=anchor;
   tools.append(sel)
 }
 if(["HANDOFF.md","documentation/execution.md","verification/core/reading/README.md"].includes(p)){
   const box=el("div","This record describes the complete EC2 project. ","boundary caution");box.append(link(router(how),"What is in this copy?"));root.querySelector("h1").after(box)
 }else if(p.startsWith("documentation/history/")||p.endsWith("STATUS.md")||p.includes("/iterations/")){
   root.querySelector("h1").after(el("div","Archived record. Job states and file locations refer to the time of the original analysis.","boundary caution"))
 }else if(p!==how && p!==home && /\b(laptop|Mac)\b/.test(root.textContent)){
   const note=el("div","Laptop instructions assume the complete files. Rerun these sections on EC2. ","loc");
   note.append(link(router(how),"What is on this Mac?"));
   root.querySelector("h1").after(note);
 }else if(root.querySelector("pre code")){
   const block=root.querySelector("pre");
   if(block)block.before(el("div","Code uses the full project on EC2. The Mac copy provides reading views of the saved results.","mini"));
 }
 document.title=pageName(p)+" · BAP1";
 footer(p);scrollToAnchor(anchor)
}
function tableView(head,rows,allowSearch){
 const box=el("div");
 if(!head.length){box.append(el("p","No header was present in this file."));return box}
 const sheet=el("div",null,"sheet"), table=el("table"), top=el("thead"), hr=el("tr"), body=el("tbody");
 if(head.length>4&&String(head[0]).length<22&&rows.every(r=>String(r[0]).length<=22))sheet.classList.add("pin");
 sheet.tabIndex=0;
 const status=el("span",null,"mini");
 const inp=el("input");inp.type="search";inp.placeholder="Filter displayed rows";inp.setAttribute("aria-label","Filter displayed rows");
 if(allowSearch&&rows.length>4){
    const toolbar=el("div",null,"filefilter");toolbar.append(inp,status);box.append(toolbar)
 }
 let sort=-1,reverse=1;
 function refresh(){
   const terms=inp.value.toLowerCase().trim().split(/\s+/).filter(Boolean);
   const seen=rows.filter(r=>terms.every(word=>r.some(x=>String(x).toLowerCase().includes(word))));
   const numeric=x=>x!==null&&String(x).trim()!==""&&Number.isFinite(Number(x));
   if(sort>=0)seen.sort((l,r)=>{
     const a=l[sort],b=r[sort];
     return reverse*(numeric(a)&&numeric(b)?Number(a)-Number(b):String(a).localeCompare(String(b),undefined,{numeric:true}))
   });
   body.replaceChildren();
   for(const r of seen){
     const row=el("tr");
     for(let k=0;k<head.length;k++){
       const value=String(r[k]??"");
       row.append(el("td",value,value.length>44?"long":numeric(value)?"num":""));
     }
     body.append(row)
   }
   status.textContent=number(seen.length)+" / "+number(rows.length)+" displayed rows";
   Array.from(hr.children).forEach((th,i)=>{
     th.setAttribute("aria-sort",i===sort?(reverse===1?"ascending":"descending"):"none");
     th.firstChild.textContent=(head[i]||"Field "+(i+1))+(sort===i?(reverse===1?" ↑":" ↓"):"")
   })
 }
 head.forEach((field,i)=>{
   const th=el("th");th.scope="col";
   th.append(button(field,()=>{reverse=sort===i?-reverse:1;sort=i;refresh()}));
   hr.append(th)
 });
 inp.oninput=refresh;top.append(hr);table.append(top,body);sheet.append(table);box.append(sheet);refresh();return box
}
function copyButton(text,caption){
 return button(caption,async e=>{
   const b=e.currentTarget;
   try{await navigator.clipboard.writeText(text);b.textContent="Copied";setTimeout(()=>b.textContent=caption,1400)}
   catch{const z=el("textarea");z.value=text;z.rows=2;z.setAttribute("aria-label","Select and copy");b.after(z);z.select();z.onblur=()=>z.remove()}
 })
}
function sourceView(p,text,anchor,code){
 const pre=el("pre",null,"rendercode"+(code?"":" wrap"));
 const wrap=button(code?"Wrap lines":"Keep line breaks",()=>{
    const on=pre.classList.toggle("wrap");wrap.textContent=on?"Keep line breaks":"Wrap lines"
 });
 const controls=el("div",null,"filefilter");controls.append(wrap,copyButton(text,"Copy text"));
 root.append(controls,pre);
 const lines=text.split("\n");
 if(lines[lines.length-1]==="")lines.pop();
 const init=anchor&&/^L[0-9]+$/.test(anchor)?Math.max(0,Number(anchor.substring(1))-1):0;
 const jump=el("select"), titles=[];
 jump.setAttribute("aria-label","Jump to code section");jump.add(new Option("In this file",""));
 for(let i=0;i<lines.length;i++){
   const ln="L"+(i+1),s=lines[i],isHeading=/^\s*#\s*(?:\d+[A-Za-z0-9._-]*\s+|[a-zA-Z]\d+\s+)/.test(s);
   if(isHeading&&s.length>7)titles.push([ln,s.replace(/^\s*#\s*/,"").replace(/[-=]{3,}$/,"").slice(0,90)]);
 }
 if(titles.length){titles.forEach(x=>jump.add(new Option(x[1],x[0])));jump.onchange=()=>goto(p,jump.value);tools.append(jump)}
 let end=0;
 const more=button("Show next lines",()=>show(end+1600));
 function show(upTo){
   const last=Math.min(upTo,lines.length),frag=document.createDocumentFragment();
   for(let i=end;i<last;i++){
     const ln="L"+(i+1),s=lines[i],a=link(router(p,ln),i+1,"ln");
     a.setAttribute("aria-label","Line "+(i+1));
     const line=el("span",null,"line"+(/^\s*#/.test(s)?" note":"")+(/^\s*#\s*\d+/.test(s)?" section":""));
     line.id=ln;line.append(a,document.createTextNode(s));frag.append(line)
   }
   end=last;pre.append(frag);more.hidden=end===lines.length;
 }
 root.append(more);
 show(Math.max(1600,init+80));
 if(!text)pre.textContent="Empty file."
}
function objectView(blocks){
 root.append(el("div","Structure and example values in stored order. Rows and fields may be abbreviated. Higher-dimensional arrays fix later axes at their first index. Numeric examples are for inspection only.","boundary"));
 blocks.forEach((item,i)=>{
   const panel=el("details");panel.open=i===0;
   panel.append(el("summary",item.name+"   ·   "+item.type+"   ·   "+item.shape));
   if(item.elements?.length)panel.append(tableView(["Component","Class","Shape"],item.elements.map(x=>[x.key,x.type,x.shape]),false));
   if(item.header?.length)panel.append(tableView(item.header,item.rows||[],false));
   if(item.fields?.length&&(!item.header||item.fields.length>item.header.length)){
     const fields=el("details");fields.append(el("summary","Field names · up to "+item.fields.length),el("p",item.fields.join("   ·   "),"path"));panel.append(fields)
   }
   if(item.axes?.length)item.axes.forEach((ax,k)=>{if(ax?.length)panel.append(el("p","Axis "+(k+1)+" examples — "+ax.join(" · "),"path"))});
   root.append(panel)
 })
}
const cache=new Map(),callbacks=new Map();
window.readLocal=function(tag,content){
 cache.set(tag,content);
 if(cache.size>6)cache.delete(cache.keys().next().value);
 if(callbacks.has(tag))callbacks.get(tag).resolve(content);
 callbacks.delete(tag)
};
function getPack(tag){
 if(cache.has(tag))return Promise.resolve(cache.get(tag));
 if(callbacks.has(tag))return callbacks.get(tag).promise;
 const script=el("script");
 const obj={};
 obj.promise=new Promise((resolve,reject)=>{obj.resolve=resolve;obj.reject=reject});
 callbacks.set(tag,obj);script.src="reading/data/"+tag+".js";
 script.onload=()=>script.remove();
 script.onerror=()=>{obj.reject(Error("Check the local reading/data folder."));callbacks.delete(tag);script.remove()};
 document.head.append(script);return obj.promise
}
function showExamples(p){
 const examples=window.science.example[p];if(!examples)return;
 const blocks=root.querySelectorAll('pre > code.language-r,pre > code.language-R');
 if(blocks.length!==examples.length)return;
 blocks.forEach((code,i)=>{
    const [log,text]=examples[i];
    const box=el("details",null,"output-example");
    box.append(el("summary","Show saved output · example "+(i+1)),el("pre",text),link(router(log),"Open the full EC2 run log"));
    code.parentElement.after(box)
 })
}
function related(p){
 const work=window.science.work[p], recs=window.science.related[p];
 if(work){
    const [guide,log,status,items,helpers]=work;
    const box=el("div",null,"assoc");
    if(guide||log||status){
       const quick=el("div",null,"assoc-links");
       if(guide)quick.append(link(router(guide),"Study guide"));
       if(log)quick.append(link(router(log),"Recorded output"));
       if(status)quick.append(el("span",status,"mini"));
       box.append(quick)
    }
    const ref=k=>{
       const [f,a]=k.split("#");
       if(f.startsWith("../"))return encoded(f)+(a?"#"+encodeURIComponent(a):"");
       return router(f,a)
    };
    if(items.length){
       const d=el("details"),links=el("div");
       d.append(el("summary","Saved results and checks · "+items.length));
       for(const [entry,description,answer,evidence,status,limitation] of items){
          const r=el("div",null,"study");
          r.append(el("div",description,"strong"),el("div","Row "+entry+" · "+status.replaceAll("_"," "),"mini"));
          for (const [kind,path] of [["Result",answer],["Evidence",evidence]]){
             const label=kind+" · "+(base(path)||path)+(files[path]?.[1]===0?" (EC2 preview)":"");
             const a=link(ref(path),label);
             a.title=path;r.append(a)
          }
          if(limitation)r.append(el("div",limitation,"loc"));
          links.append(r)
       }
       d.append(links);box.append(d)
    }
    if(helpers.length){
       const d=el("details"),list=el("div",null,"imports");
       d.append(el("summary","Included R files · "+helpers.length));
       for(const f of helpers)list.append(link(router(f),f));
       d.append(list);box.append(d)
    }
    root.append(box)
 }
 if(recs?.length){
    const d=el("details");
    d.className="related";
    d.append(el("summary","Calculations linked to this result · "+recs.length));
    const list=el("div",null,"imports");
    for(const k of recs)list.append(link(router(k),k));
    d.append(list);root.append(d)
 }
}

function fileIntro(p,r){
 const [bytes,local,kind,pack,alt]=r;
 const status=labelFor(r);
 const name=el("h1",base(p),"filehead");
 const box=el("div",null,"location");
 const filePath=local===1?p:local;
 const address="/data2/codex/research/R/"+p;
 box.append(el("div",status+" · "+units(alt||bytes),"label"),name);
 if(filePath)box.append(el("div","Mac   R/"+filePath,"path"));
 box.append(el("div","EC2   "+address,"path"));
 const links=el("div",null,"tools");
 if(filePath)links.append(link(encoded(filePath),"Open local file"),copyButton(filePath,"Copy relative path"));
 links.append(copyButton(address,"Copy EC2 path"),link(router(parent(p)),"Show folder"));
 if(p.includes("section_")||kind==="table"||kind==="structure")links.append(link("verification/map.html#q="+encodeURIComponent(base(p)),"Find in evidence"));
 box.append(links);root.append(box)
}
let version=0;
async function filePage(p,a,stamp){
 if(!exists(files,p))return unknown(p);
 const r=files[p];crumbs(p,"Files");
 fileIntro(p,r);related(p);
 document.title=base(p)+" · BAP1";
 if(r[1]===0)root.append(el("div",r[3]?"Preview on this Mac. The complete file stays on EC2.":"The complete file stays on EC2. The browser lists its location and size only.","boundary caution"));
 if(!r[3]){
   if(r[1])root.append(link(encoded(r[1]===1?p:r[1]),"Open "+base(p)));
   footer(p);return
 }
 const loading=el("p","Loading local view…","mini");root.append(loading);
 try{
  const pack=await getPack(r[3]);
  if(stamp!==version)return;
  loading.remove();
  const [type,content]=pack[p];
  if(type==="table"){
    const t=content, parts=[number(t.lines)+" data lines",number(t.columns)+" fields"];
    if(!t.complete)parts.push("Preview of "+number(t.rows.length)+" rows × "+number(t.header.length)+" fields");
    root.append(el("div",parts.join("   ·   "),"over"));
    if(!t.complete&&r[1])root.append(el("p","Open the local file in VS Code for the complete table. Sorting and filtering below apply to the displayed rows.","mini"));
    if(t.fields?.length){const d=el("details");d.append(el("summary","Field names · first "+t.fields.length),el("p",t.fields.join(" · "),"path"));root.append(d)}
    root.append(tableView(t.header,t.rows,true));
  }else if(type==="structure")objectView(content);
  else{
   if(type==="excerpt")root.append(el("div","Excerpt. Open the complete local text at the path above.","boundary"));
   sourceView(p,content,a,type==="code")
  }
 }catch(error){loading.textContent="Cannot open the local view. "+error.message;console.error(error)}
 footer(p);scrollToAnchor(a)
}
function folder(p){
 if(!dirSet.has(p))return unknown(p);
 crumbs(p,"Files");
 const items=(dirs.get(p)||[]).slice().sort((a,b)=>Number(dirSet.has(b))-Number(dirSet.has(a))||a.localeCompare(b));
 const holder=el("div",null,"dir"), form=el("div",null,"filefilter"), query=el("input"),count=el("div",null,"mini");
 root.append(el("h1",p==="."?"Project files":"R/"+p,"filehead"));
 const explain=el("div","File sizes refer to the full project on EC2. A preview shows the first rows or components. ","boundary");
 explain.append(link(router(how),"About this edition"));root.append(explain);
 query.type="search";query.placeholder="Filter this folder";query.setAttribute("aria-label","Filter this folder");
 form.append(query,count);root.append(form);
 if(p!==".")root.append(link(router(parent(p)),"↑ Parent folder"));
 else root.append(link("reading/files.tsv","EC2 inventory")," · ",link("reading/transfer.tsv","Mac file sizes"));
 root.append(holder);
 function filter(){
   const words=fold(query.value).split(" ").filter(Boolean);
   const found=items.filter(k=>words.every(x=>fold(base(k)).includes(x)));
   count.textContent=number(found.length)+" items";
   holder.replaceChildren();
   let pos=0;
   const more=button("Show more",display);
   function display(){
     const frag=document.createDocumentFragment();
     for (const child of found.slice(pos,pos+200)){
       const row=files[child], a=link(router(child),null,"item"),ec=row&&row[1]===0;
       a.append(el("span",base(child)+(row?"":"/")),el("span",labelFor(row),"scope"+(ec?" ec":"")),el("span",row?units(row[0]):"","bytes"));
       frag.append(a)
     }
     pos+=200;holder.append(frag);more.remove();if(pos<found.length)holder.append(more)
   }
   display()
 }
 query.oninput=filter;filter();document.title=(p==="."?"Files":p)+" · BAP1";footer(p)
}
function unknown(p){
 root.append(el("h1","Check this location"),el("p",p,"path"),link(router(home),"Back to the reading guide"))
}
function goto(p,a){const h=router(p,a);if(location.hash===h)render();else location.hash=h}
function render(){
 const stamp=++version;
 drawer(false);
 const path=location.hash.slice(1)||"read/README.md";
 const type=path.split("/",1)[0];
 let p,anchor;
 try{[p,anchor]=path.slice(type.length+1).split("::").map(decodeURIComponent)}
 catch{p=home}
 tools.replaceChildren();foot.replaceChildren();root.replaceChildren();
 root.className="";main.classList.toggle("wide",type!=="read");active=p;window.scrollTo(0,0);
 if(!$("search").value)makeNav();
 if(type==="read")readPage(p,anchor);
 else if(type==="file")filePage(p,anchor,stamp);
 else if(type==="dir")folder(p);
 else readPage(home);
}
window.addEventListener("hashchange",render);
render();
})();
