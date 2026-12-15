"use strict";
const $=id=>document.getElementById(id), d=JSON.parse($("dataset").textContent);
function el(tag,value){const e=document.createElement(tag);if(value!==undefined)e.textContent=value;return e}
function note(s){const e=el("p",s);e.className="muted";return e}
function table(headers,rows){
 const t=el("table");t.className="terms";let row=t.createTHead().insertRow();
 for(const name of headers){const h=el("th",name);h.scope="col";row.append(h)}
 const body=t.createTBody();for(const values of rows){row=body.insertRow();for(const x of values)row.insertCell().textContent=x}
 const wrap=el("div");wrap.className="clip";wrap.append(t);return wrap
}
const initial=new URLSearchParams(location.hash.slice(1));
const requestedGene=initial.get("gene");
const focusGene=requestedGene && /^[A-Za-z0-9][A-Za-z0-9._@-]{0,44}$/.test(requestedGene) ? requestedGene : null;
const unique=a=>[...new Set(a)];
const ages=unique(d.niches.map(n=>n.age)).sort((a,b)=>parseFloat(a)-parseFloat(b));
const defaultAge=d.id==="cranley"&&ages.includes("5 PCW")?"5 PCW":ages[0];
let age=ages.includes(initial.get("age"))?initial.get("age"):defaultAge;
let name=initial.get("niche")||(d.id==="cranley"?"Great vessel":""), section=initial.get("section");
const mode=d.mode==="weights"?"Niche weights":d.mode==="annotation"?"Spatial annotations":"Anatomical niches";
$("crumb").textContent="DevMap / Datasets / "+d.organ+" / "+d.study;
$("title").textContent=d.name;$("summary").textContent=d.note;$("tabs").replaceWith(Object.assign(el("h2",mode),{id:"view-title"}));
function picker(label, values, selected, action){
 const box=el("label",label), control=el("select");control.setAttribute("aria-label",label);for(const value of values)control.append(Object.assign(el("option",value),{value}));
 control.value=selected;control.onchange=()=>action(control.value);box.append(control);$("controls").append(box);
 return control
}
function map(rows,myLabel){
 const cv=el("canvas");cv.width=680;cv.height=420;cv.className="chart";cv.setAttribute("role","img");cv.setAttribute("aria-label",myLabel);
 const x=rows.map(p=>p[0]),y=rows.map(p=>p[1]),loX=Math.min(...x),hiX=Math.max(...x),loY=Math.min(...y),hiY=Math.max(...y);
 const ctx=cv.getContext("2d"),s=Math.min(630/(hiX-loX||1),370/(hiY-loY||1)),r=Math.max(2,Math.min(5,80/Math.sqrt(rows.length)));
 const loc=(p)=>[340+(p[0]-(loX+hiX)/2)*s,210+(p[1]-(loY+hiY)/2)*s];
 for(const p of [...rows].sort((a,b)=>a[2]-b[2])){
  const [px,py]=loc(p),w=Math.min(1,Math.max(0,p[2]));ctx.fillStyle=w===0?"#dce4ea":"rgb("+[220,228,234].map((v,i)=>Math.round(v+([7,102,100][i]-v)*w)).join(",")+")";
  ctx.beginPath();ctx.arc(px,py,r,0,Math.PI*2);ctx.fill();
 }
 return cv
}
let tissueRenderer;
function loadTissueRenderer(){
 if(!tissueRenderer)tissueRenderer=new Promise((resolve,reject)=>{
  const style=el("link"); style.rel="stylesheet";style.href="./assets/tissue-expression.css";document.head.append(style);
  const script=el("script");script.onload=resolve;script.onerror=reject;script.src="./assets/tissue-expression.js";document.head.append(script);
 });
 return tissueRenderer;
}
function render(restoreFocus=null){
 $("controls").replaceChildren();const dest=$("view");dest.replaceChildren();
 const scopes=d.niches.filter(n=>n.age===age);
 const names=unique(scopes.map(n=>n.name)).sort((a,b)=>a.localeCompare(b));
 const target=scopes.find(n=>n.name===name)||scopes.find(n=>n.name===names[0]);name=target.name;
 if(!target.sections.includes(section))section=target.sections[0];
 const fragment=new URLSearchParams({age,niche:name,section});
 if(focusGene)fragment.set("gene",focusGene);
 history.replaceState(null,"","#"+fragment.toString());
 if(focusGene){
  const context=note("Opened from the gene profile for ");
  const a=el("a",focusGene);a.href="./gene.html?"+new URLSearchParams({gene:focusGene});
  context.append(a,document.createTextNode("."));
  dest.append(context);
  if(["JAG1","ELN","LGR5"].includes(focusGene)){
   const maps=el("section");dest.append(maps);
   loadTissueRenderer().then(()=>window.renderDevMapTissueExpression(maps,focusGene,{study:location.pathname.split("/").pop().replace(/\.html$/,""),sections:target.sections,section}))
    .catch(()=>maps.textContent="Tissue expression map is unavailable.");
  } else {
   context.append(document.createTextNode(" No gene-expression map is indexed for this gene here."));
  }
 }
 const picks={};
 picks.age=picker("Developmental age",ages,age,v=>{age=v;section=null;render("age")});
 picks.niche=picker(d.mode==="annotation"?"Spatial annotation":"Niche",names,name,v=>{name=v;section=null;render("niche")});
 if(!d.resultsOnly)picks.section=picker("Section",target.sections,section,v=>{section=v;render("section")});
 if(restoreFocus)picks[restoreFocus].focus({preventScroll:true});
 const grid=el("div");grid.className="grid";const a=el("section"),b=el("section");
 if(d.resultsOnly){
  const rows=target.sections.map(s=>[s,...target.summaries[s]]);
  a.append(el("h3","Section summary"),table(["Section","Tissue spots","Measure","Value"],rows),
      note("This public view shows aggregate results, not individual spot values or tissue overlays."));
 }else{
 const raw=d.sections[section].points,isWeight=d.mode==="weights";
 const tissue=raw.map(p=>isWeight?[p[2],p[3]*Math.sqrt(3),p[5+target.factor]]:[p[0],p[1],Number(p[2]===name)]);
 a.append(el("h3","Tissue map"),map(tissue,name+" in "+section),
  note(isWeight?"Darker teal means a higher author-provided niche weight. This weight is not a hard label.":tissue.filter(p=>p[2]===1).length+" assigned spots in teal of "+tissue.length+" tissue spots. Gray marks other spots."));
 if(isWeight){a.append(el("h3","Spot UMAP"),map(raw.map(p=>[p[0],-p[1],p[5+target.factor]]),"Spot UMAP colored by "+name),note("Each dot is a tissue spot, not a gene."))}
 }
 b.append(el("h3",d.mode==="annotation"?"Enrichment":"Niche enrichment"),note(target.note));
 if(target.terms.length){
  const wrap=el("label","Gene-set collection "), sel=el("select"), results=el("div");
  const names={ "h.all":"Hallmark","c2.cp":"C2.CP","c5.go.bp":"C5 GO BP","devmap.ncc":"DevMap-NCC" };
  const groups=["All",...unique(target.terms.map(t=>t[1]))];
  for(const c of groups)sel.append(Object.assign(el("option",names[c]||c),{value:c}));
  const draw=()=>results.replaceChildren(table(["Term","Hits","Fold","q"],target.terms.filter(t=>sel.value==="All"||sel.value===t[1]).sort((x,y)=>x[5]-y[5]).map(([t,c,k,m,f,q])=>[t, m?k+" / "+m:k,Number(f).toFixed(2),Number(q).toPrecision(3)])));
  wrap.append(sel);b.append(wrap,results);sel.onchange=draw;draw();
 }
 const bulk=d.sections[section].bulk?.[name];
 if(bulk){b.append(el("h3","Pseudobulk expression"),table(["Gene","Raw count","CPM"],bulk[1].map(([g,c,p])=>[g,c,Number(p).toFixed(2)])))}
 if(target.genes.length){const g=el("details");g.append(el("summary","Genes with this peak niche ("+target.genes.length.toLocaleString()+")"),table(["Gene","Specificity score"],target.genes.slice(0,50).map(([id,s])=>[id,s.toFixed(3)])),note("Top 50 by specificity."));b.append(g)}
 grid.append(a,b);dest.append(grid);
}
render();
