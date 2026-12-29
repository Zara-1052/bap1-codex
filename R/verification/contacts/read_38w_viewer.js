/* Run the existing viewer's pure display and export functions under Node.
   No network or browser is used here. The two interactive Firefox runs
   are independent checks of the event handlers and responsive layout.
   node verification/contacts/read_38w_viewer.js from research/R */
"use strict";
const fs=require("fs"), vm=require("vm"), zlib=require("zlib"), assert=require("assert");
const path="38_gene_contacts/genes.html";
const page=fs.readFileSync(path,"utf8");
const source=fs.readFileSync("../synthesis/code/explore.html.in","utf8");
const executable=s=>s.split("<script>\n")[1].split("</script>")[0];
const program=executable(page);
assert.strictEqual(program,executable(source));
const library=page.split('id="library">')[1].split("</script>")[0];
const payload=page.split('id="records">')[1].split("</script>")[0];
const directory="verification/contacts/";
const compressed=zlib.createGzip();
const file=fs.createWriteStream(directory+"38w_exports.tsv.gz",{flags:"wx"});
compressed.pipe(file);
const rows=["symbol\tage\tmark\tregion\tcontrol\tmutant\tchange"];
const ranges=["symbol\tage\tmark\tacetylation\tpercent\tchange\tinitial"];
let all=0;
const context={
  document:{getElementById:id=>({textContent:id==="library"?library:payload})},
  atob:x=>Buffer.from(x,"base64").toString("binary"),
  writeTable:(body,first)=>{compressed.write(first?body:body.slice(body.indexOf("\n")+1));all++;},
  results:(g,age,metric,group,z)=>rows.push([g,age,metric,group,z.c,z.m,z.d].join("\t")),
  axes:(g,age,metric,a,b,c,i)=>ranges.push([g,age,metric,a,b,c,i].join("\t"))
};
function block(first,after) {
  const i=program.indexOf(first);
  const j=program.indexOf(after,i);
  assert(i>=0&&j>i);
  return program.slice(i,j);
}
const pieces=[
 "if(!Array.prototype.flatMap) Array.prototype.flatMap=function(f){return [].concat.apply([],this.map(f));};",
 block('"use strict";',"function tr("),
 block("function tabContent()","function download()"),
 'for (const item of names){gene=item; rows=loadRecords(gene); writeTable(tabContent(),gene.row===0);',
 'for(age of ["P12","Adult"])for(metric of ["M","H","T","F"]){',
 block(" for(const x of rows){"," const gapText="),
 block(" const maxRef="," let out="),
 'for (let key of ["all","high","low","gap"]){',
 ' results(gene.symbol,age,metric,key,({all:terms(rows),high:high,low:low,gap:gap})[key]);}',
 'axes(gene.symbol,age,metric,maxRef,maxY,step,rows.findIndex(row=>row.P20===maxRef)+1);',
 '}}'
];
console.log(process.version,"retained JavaScript computations, syntax and field order unchanged");
vm.runInNewContext(pieces.join("\n"),context,{timeout:180000});
compressed.end();
fs.writeFileSync(directory+"38w_terms.tsv.gz",zlib.gzipSync(rows.join("\n")+"\n"),{flag:"wx"});
fs.writeFileSync(directory+"38w_axes.tsv.gz",zlib.gzipSync(ranges.join("\n")+"\n"),{flag:"wx"});
console.log("Read",all,"gene exports,",rows.length-1,"summary rows and",ranges.length-1,"axis definitions");
