"use strict";
const data=window.DEVMAP_RELEASES||{};
function el(tag,text){const node=document.createElement(tag);node.textContent=text;return node}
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
    const link=el("a",symbol);link.className="pill";
    link.href="./gene.html?"+new URLSearchParams({gene:symbol});link.target="_blank";link.rel="noopener";
    return link
   }));
 }
 modulePicker.value="NCC MIGRATION SYSTEMS";
 modulePicker.addEventListener("change",showModule);
 showModule();
}
