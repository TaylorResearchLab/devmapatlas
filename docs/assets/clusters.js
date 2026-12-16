"use strict";
const $=id=>document.getElementById(id), d=JSON.parse($("cluster").textContent);
const el=(tag,text)=>Object.assign(document.createElement(tag),text===undefined?{}:{textContent:text});
const option=(k,label)=>Object.assign(el("option",label),{value:k});
const labels={"h.all":"Hallmark","c2.cp":"C2.CP","c5.go.bp":"C5 GO BP","devmap.ncc":"DevMap-NCC"};
$("title").textContent=d.name;$("method").textContent=d.method;$("niches").href=d.dataset;
for(const [k,g] of Object.entries(d.groups))$("group").append(option(k,"C"+k+(g.name?" · "+g.name:"")+" ("+g.symbols.length+" genes)"));
const defaultGroup=d.study.startsWith("Cranley")?"3":Object.keys(d.groups)[0], requested=new URLSearchParams(location.hash.slice(1)).get("cluster");
$("group").value=Object.hasOwn(d.groups,requested)?requested:defaultGroup;
const c=$("plot"),ctx=c.getContext("2d");
const xs=d.points.map(p=>p[1]),ys=d.points.map(p=>p[2]),mx=(Math.min(...xs)+Math.max(...xs))/2,my=(Math.min(...ys)+Math.max(...ys))/2;
const scale=Math.min(635/(Math.max(...xs)-Math.min(...xs)||1),373/(Math.max(...ys)-Math.min(...ys)||1));
const plot=d.points.map(([g,x,y,k])=>[340+(x-mx)*scale,210+(y-my)*scale,String(k),g]);
function map(k){
 ctx.clearRect(0,0,c.width,c.height);
 for(const active of [false,true]){
  ctx.fillStyle=active?"#086765":"#b8c5ce";ctx.globalAlpha=active?.94:.64;
  for(const [x,y,g] of plot)if((g===k)===active){ctx.beginPath();ctx.arc(x,y,active?3.1:1.8,0,Math.PI*2);ctx.fill()}
 }
 ctx.globalAlpha=1;c.setAttribute("aria-label","Gene UMAP, C"+k+" highlighted");
}
function near(e){const r=c.getBoundingClientRect(),x=(e.clientX-r.left)*c.width/r.width,y=(e.clientY-r.top)*c.height/r.height;
 let distance=12*12,best=null;for(const p of plot){const z=(x-p[0])**2+(y-p[1])**2;if(z<distance){best=p;distance=z}}return best}
c.onclick=e=>{const p=near(e);if(p){$("group").value=p[2];select()}};
c.onpointermove=e=>{const p=near(e);c.title=p?p[3]+" · C"+p[2]:""};
const copyBtn=el("button","Copy gene list"), copyStatus=el("span");
copyBtn.type="button";
copyBtn.id="copy-genes";
copyStatus.setAttribute("role","status");
copyStatus.className="muted";
$("n").after(copyBtn,document.createTextNode(" "),copyStatus);
let visibleGenes=[];
copyBtn.onclick=async()=>{
 const value=visibleGenes.join("\n");if(!value)return;
 try{
  if(!navigator.clipboard?.writeText)throw new Error("Clipboard API unavailable");
  await navigator.clipboard.writeText(value);
  copyStatus.textContent="Copied "+visibleGenes.length.toLocaleString()+" gene symbols.";
 }catch{
  const field=el("textarea");field.value=value;field.readOnly=true;field.rows=8;
  field.setAttribute("aria-label","Gene symbols, one per line");
  copyStatus.replaceChildren(document.createTextNode("Copy the selected symbols below."),field);
  field.focus();field.select();
 }
};
function genes(){
 const all=d.groups[$("group").value].symbols,q=$("symbol").value.toUpperCase().trim(),v=all.filter(s=>s.includes(q));
 $("n").textContent=v.length.toLocaleString()+" of "+all.length.toLocaleString()+" member genes";
 $("genes").textContent=v.join(", ");
 visibleGenes=v;copyBtn.disabled=v.length===0;copyStatus.textContent="";
}
const isCranley=d.study.startsWith("Cranley");
let nccResults=null, chdResults=null, chdSources=null;
const requestedCollection=new URLSearchParams(location.search).get("collection");
function showRelease(k, results, label){
 const data=results.groups[k], wrap=el("div"), explanation=el("p",
  label+" · one-sided hypergeometric tests against the "+results.n.toLocaleString()+
  " genes in the Cranley Leiden graph. Benjamini–Hochberg across "+results.tests.toLocaleString()+
  " community × gene-set tests within this collection, separate from MSigDB. Zero overlaps are shown.");
 explanation.className="muted";wrap.append(explanation);
 if(results===chdSources){const note=el("p","Griffin 99 combines the final syndromic and isolated lists. Sierant’s dominant set and Dong’s two recessive sets are separate rows. GenCC and ClinGen rows cover the genes represented in this registry release.");note.className="muted";wrap.append(note);}
 const table=el("table");table.className="terms";const header=table.createTHead().insertRow();
 for(const label of ["Gene set","Hits / testable","Expected","Fold","p","q","Overlapping genes"]){const h=el("th",label);h.scope="col";header.append(h)}
 const body=table.createTBody();
 for(const t of [...data].sort((a,b)=>(a.q??2)-(b.q??2)||(a.p??2)-(b.p??2)||a.name.localeCompare(b.name))){
  const row=body.insertRow();for(const v of [t.name,t.hits.length+" / "+t.covered+" ("+t.source+" source)",t.expected.toFixed(2),
     t.fold===null?"Not tested":t.fold.toFixed(2),t.p===null?"Not tested":t.p.toPrecision(3),
     t.q===null?"Not tested":t.q.toPrecision(3),t.hits.join(", ")||"None"])row.insertCell().textContent=v;
 }
 const clip=el("div");clip.className="clip";clip.append(table);wrap.append(clip);$("terms").replaceChildren(wrap);
}
function enrich(){
 if($("collection").value==="chd-sources"&&chdSources){showRelease($("group").value,chdSources,"CHD study and source sets · DevMap-CHD 2026.09.08");return}
 if($("collection").value==="cranley-ncc"&&nccResults){showRelease($("group").value,nccResults,"DevMap-NCC v1");return}
 if($("collection").value==="cranley-chd"&&chdResults){showRelease($("group").value,chdResults,"DevMap-CHD registry");return}

 if(isCranley && window.renderCranleyMSigdb){const g=$("group").value;window.renderCranleyMSigdb($("terms"),g,d.groups[g].symbols.length,$("collection").value);return;}
 const k=$("collection").value,t=d.groups[$("group").value].terms.filter(x=>!k||x[1]===k).sort((a,b)=>a[5]-b[5]);
 if(!t.length){$("terms").replaceChildren(el("p",k?"No results in this collection.":"No MSigDB results for this community."));return}
 const tab=el("table");tab.className="terms";const head=tab.createTHead().insertRow();
 for(const v of ["Term","Collection","Hits","Fold","q"]){const h=el("th",v);h.scope="col";head.append(h)}
 const body=tab.createTBody();
 for(const [term,col,hits,exp,fold,q] of t){const r=body.insertRow();
  for(const v of [term,labels[col]||col,hits,Number(fold).toFixed(2),Number(q).toPrecision(3)])r.insertCell().textContent=v;
 }
 const clip=el("div");clip.className="clip";clip.append(tab);$("terms").replaceChildren(clip);
}
function select(){
 const k=$("group").value;
 const spatialLink=$("community-spatial");if(spatialLink)spatialLink.href="./cranley-community-spatial.html#cluster="+encodeURIComponent(k);
 history.replaceState(null,"","#cluster="+encodeURIComponent(k));map(k);genes();
 const cols=isCranley && window.renderCranleyMSigdb ? ["Hallmark","C2_CP","C5_GO_BP"] : [...new Set(d.groups[k].terms.map(x=>x[1]))];
 const chosen=$("collection").value, hasNcc=!!nccResults?.groups[k], hasChd=!!chdResults?.groups[k];
 $("collection").replaceChildren(option("","MSigDB (all collections)"),...cols.map(s=>option(s,({C2_CP:"Canonical pathways",C5_GO_BP:"GO Biological Process"})[s]||labels[s]||s)));
 if(hasNcc)$("collection").append(option("cranley-ncc","DevMap-NCC"));
 if(hasChd)$("collection").append(option("cranley-chd","DevMap-CHD"));
 if(chdSources)$("collection").append(option("chd-sources","CHD study and source sets"));
 if(chdSources&&chosen==="chd-sources")$("collection").value="chd-sources";
 else if(hasChd&&chosen==="cranley-chd")$("collection").value="cranley-chd";
 else if(hasNcc&&chosen==="cranley-ncc")$("collection").value="cranley-ncc";
 else if(cols.includes(chosen))$("collection").value=chosen;
 enrich()
}
$("group").onchange=select;$("symbol").oninput=genes;$("collection").onchange=enrich;select();

if(isCranley){
 const collections=[
  ["chd-sources","./assets/cranley-chd-sources.js?v=1",()=>{chdSources=window.DEVMAP_CRANLEY_CHD_SOURCES}],
  ["cranley-ncc","./assets/cranley-ncc.js?v=1",()=>{nccResults=window.DEVMAP_CRANLEY_NCC}],
  ["cranley-chd","./assets/cranley-chd.js?v=1",()=>{chdResults=window.DEVMAP_CRANLEY_CHD}]
 ];
 for(const [key,src,assign] of collections){
  const script=el("script");script.src=src;
  script.onload=()=>{assign();select();if(requestedCollection===key){$("collection").value=key;enrich()}};
  document.head.append(script);
 }
}
