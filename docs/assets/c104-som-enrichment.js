"use strict";
(() => {
  const host=document.getElementById("som-enrichment"), controls=document.getElementById("som-enrichment-controls"), result=document.getElementById("som-enrichment-results");
  const cache=new Map();let generation=0;
  const el=(p,tag,value)=>{const n=document.createElement(tag);if(value!==undefined)n.textContent=value;p.append(n);return n;};
  const names={node0_vs_other_GV:"Node 0 vs other great-vessel spots",node1_vs_other_GV:"Node 1 vs other great-vessel spots",node2_vs_other_GV:"Node 2 vs other great-vessel spots",node0_vs_nodes1and2:"Node 0 vs nodes 1 and 2"};
  function pick(parent,label,options) {
    const control=el(el(parent,"label",label+" "),"select");control.setAttribute("aria-label",label);
    for(const [value,text] of options)el(control,"option",text).value=value;
    return control;
  }
  async function update(node) {
    const token=++generation;controls.replaceChildren();result.replaceChildren();
    if(node>2){el(result,"p","Reactome GSEA is available for great-vessel nodes 0, 1 and 2.");return;}
    el(result,"p","Loading archived results…");
    try {
      if(!cache.has(node))cache.set(node,fetch("./assets/c104-som-reactome-"+node+".txt").then(async r=>{
        if(!r.ok)throw new Error("Could not read enrichment archive");
        const bytes=Uint8Array.from(atob(await r.text()), c=>c.charCodeAt(0));
        return new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"))).json();
      }).catch(err=>{cache.delete(node);throw err;}));
      const data=await cache.get(node);if(token!==generation)return;
      const contrast=pick(controls,"Contrast",Object.keys(data.support).map(key=>[key,names[key]]));
      const variant=pick(controls,"Spots included",[["common_support","Comparable spots"],["full","Full adjusted comparison"]]);
      const filter=el(el(controls,"label","Filter pathways "),"input");filter.type="search";filter.setAttribute("aria-label","Filter pathways");
      let limit=15;
      function draw() {
        result.replaceChildren();
        const support=data.support[contrast.value], prefix=variant.value==="full"?"full":"common";
        el(result,"p",support[prefix+"_pos"]+" spots in the selected node vs "+support[prefix+"_neg"]+" comparison spots, within C104.");
        const all=data.groups[contrast.value+"__"+variant.value], query=filter.value.trim().toLowerCase();
        const rows=all.filter(r=>r[0].replaceAll("_"," ").toLowerCase().includes(query));
        el(result,"p",rows.length+" matching pathways · "+rows.filter(r=>r[2]<.05).length+" with FDR q < 0.05");
        const key=el(result,"p","The leading-edge fraction is the number of genes driving the enrichment score out of the pathway genes in the ranked list. All contrasts compare spots within one heart section.");
        key.className="muted";
        const scroller=el(result,"div");scroller.className="profile-scroll";
        const table=el(scroller,"table");table.className="terms";
        const headers=el(el(table,"thead"),"tr");for(const label of ["Reactome pathway","NES","FDR q","Leading-edge fraction"])el(headers,"th",label).scope="col";
        const body=el(table,"tbody");
        for(const [term,nes,qval,tag] of rows.slice(0,limit)){
          const row=el(body,"tr");
          el(row,"td",term.replace(/^REACTOME_/,"").replaceAll("_"," "));
          el(row,"td",nes.toFixed(2));
          const td=el(row,"td");el(td,qval<.05?"strong":"span",qval===0?"0 (reported)":qval.toPrecision(3));el(row,"td",tag);
        }
        if(rows.length>limit)el(result,"button","Show more pathways").addEventListener("click",()=>{limit+=25;draw();});
      }
      for(const control of [contrast,variant,filter])control.addEventListener(control===filter?"input":"change",()=>{limit=15;draw();});
      draw();
    } catch{if(token===generation)result.textContent="The enrichment archive could not load. Select the node again to retry.";}
  }
  if(!host)return;
  document.addEventListener("som-archive-selection",event=>update(event.detail));
  for(const button of document.querySelectorAll("button[data-node]"))button.addEventListener("click",()=>update(Number(button.dataset.node)));
  document.querySelector('button[data-node="0"]')?.click();
})();
