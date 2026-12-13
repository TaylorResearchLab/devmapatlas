"use strict";
const form=document.getElementById("gene-search"), input=document.getElementById("gene"), answer=document.getElementById("answer");
const data=window.DEVMAP_RELEASES||{};
const fromHgnc=new Map(Object.entries(data).filter(([,r])=>r.hgnc).map(([symbol,r])=>[r.hgnc,symbol]));
const sources={chd:"https://doi.org/10.5281/zenodo.22934496",ncc:"https://doi.org/10.5281/zenodo.24971577"};
function el(tag,text){const node=document.createElement(tag);node.textContent=text;return node}
function link(text,href){const node=el("a",text);node.href=href;return node}
function search(raw=input.value,{example=false,reveal=false}={}){
 const query=raw.trim().toUpperCase();if(!query)return;
 function revealAnswer(){
   if(!reveal)return;
   const box=answer.getBoundingClientRect();
   if(box.top<0||box.bottom>window.innerHeight)answer.scrollIntoView({block:"nearest"});
 }
 const symbol=fromHgnc.get(query)||query;
 const r=Object.hasOwn(data,symbol)?data[symbol]:null;
 answer.dataset.state=example?"example":r?"match":"unmatched";
 const heading=el("p",example?"Example result":r?"Search result":"No match");
 heading.className="panel-kicker";
 answer.replaceChildren(heading);
 if(!r){answer.append(el("p","No exact match in these two releases. Try an approved gene symbol or an HGNC ID from DevMap-CHD."));revealAnswer();return}
 answer.append(el("strong",symbol+(r.hgnc?" · "+r.hgnc:"")));
 const list=el("ul","");
 if(r.hgnc){const li=el("li","");li.append(link("DevMap-CHD",sources.chd),document.createTextNode(" · listed in the registry"));list.append(li)}
 if(r.ncc?.length){const li=el("li","");li.append(link("DevMap-NCC",sources.ncc),document.createTextNode(" · "+r.ncc.join("; ")));list.append(li)}
 answer.append(list);
 if(r.hgnc)answer.append(el("p","Registry membership does not establish that a gene causes CHD."));
 revealAnswer();
}
form.addEventListener("submit",e=>{e.preventDefault();search(input.value,{reveal:true})});
document.querySelectorAll("[data-example]").forEach(button=>button.addEventListener("click",()=>{
 input.value=button.dataset.example;
 search(input.value,{reveal:true});
}));

// Show an actual result from the release index without requiring a first click.
search("JAG1",{example:true});

// Functional browse uses release membership, not expression-based assignment.
const modulePicker=document.getElementById("function-module");
if(modulePicker){
 const modules=new Map();
 for(const [symbol,record] of Object.entries(data)){
   for(const module of record.ncc??[]){
     if(!modules.has(module))modules.set(module,[]);
     modules.get(module).push(symbol);
   }
 }
 const moduleLabels={
  "CARDIAC NCC":"Cardiac neural crest","CRANIAL NCC":"Cranial neural crest",
  "NCC CILIA SIGNALING":"Neural crest cilia signaling","NCC EMT DELAMINATING":"EMT and delamination",
  "NCC MIGRATION SYSTEMS":"Migration systems","NCC MIGRATORY":"Migratory neural crest",
  "NCC PREMIGRATORY":"Premigratory neural crest","NPB WNT":"Neural plate border and WNT"
 };
 const count=document.getElementById("module-count"), members=document.getElementById("module-members");
 for(const module of Array.from(modules.keys()).sort((a,b)=>moduleLabels[a].localeCompare(moduleLabels[b]))){
   const opt=el("option",moduleLabels[module]);opt.value=module;modulePicker.append(opt)
 }
 function showModule(){
   const genes=(modules.get(modulePicker.value)??[]).slice().sort();
   count.textContent=genes.length+" genes in this published module";
   members.replaceChildren(...genes.map(symbol=>{
    const button=el("button",symbol);button.className="pill";button.type="button";
    button.addEventListener("click",()=>{input.value=symbol;input.focus({preventScroll:true});search(symbol,{reveal:true})});
    return button
   }));
 }
 modulePicker.value="NCC MIGRATION SYSTEMS";
 modulePicker.addEventListener("change",showModule);
 showModule();
}
