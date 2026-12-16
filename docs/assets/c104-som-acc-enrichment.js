"use strict";
(() => {
  const host=document.querySelector("#som-group-enrichment");
  if(!host)return;
  const title=host.querySelector("h2"), tools=host.querySelector(".tools"), result=host.querySelector("[aria-live]");
  const cache=new Map();
  let generation=0, collection="canonical", variant="common_support";
  const libs=[["canonical","MSigDB Canonical Pathways"],["hallmark","MSigDB Hallmark"],["go-bp","MSigDB GO Biological Process"],["devmap-chd","DevMap-CHD"],["devmap-ncc","DevMap-NCC"]];
  const variants=[["common_support","Comparable spots"],["full","Full adjusted comparison"]];
  const add=(p,tag,value)=>{const n=document.createElement(tag);if(value!==undefined)n.textContent=value;p.append(n);return n;};
  const choose=(label,opts,value)=>{
    const select=add(add(tools,"label",label+" "),"select");
    for(const [key,text] of opts)add(select,"option",text).value=key;
    select.value=value;return select;
  };
  const score=(n,digits,permutation=false)=>n===null?"—":n===0&&permutation?"Below resolution":n.toPrecision(digits);
  function rowLabel(term){return term.replaceAll("_"," ");}
  async function render(group){
    const token=++generation;
    tools.replaceChildren();result.replaceChildren();
    host.hidden=!group;
    if(!group)return;
    const single=group.tiles.length===1;
    const unit=single?"tile":"pair";
    title.textContent="Grouped SOM enrichment · "+group.id+(single?" · Tile "+group.tiles[0]:"");
    add(result,"p","Loading enrichment…");
    try{
      if(!cache.has(group.id))cache.set(group.id,fetch("./assets/c104-acc-gsea-"+group.id+".txt?v=jenner1").then(async r=>{
        if(!r.ok)throw Error("Unable to read grouped enrichment");
        const bytes=Uint8Array.from(atob(await r.text()),c=>c.charCodeAt(0));
        return new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"))).json();
      }).catch(err=>{cache.delete(group.id);throw err;}));
      const data=await cache.get(group.id);
      if(token!==generation)return;
      if(data.id!==group.id||data.tiles.join(",")!==group.tiles.join(","))throw Error("Group mismatch");
      result.replaceChildren();
      if(data.state==="INSUFFICIENT_COMMON_SUPPORT"){
        if(data.support){
          const {common_pos,common_neg,common_strata}=data.support;
          add(result,"p","Not tested: "+common_pos+" tile spots and "+common_neg+" comparison spots across "+common_strata+
            " shared strata. The test requires at least five spots per arm and two shared strata.");
        }else add(result,"p","Not tested: too few comparable spots for this tile pair.");
        return;
      }
      if(data.state!=="SUPPORTED")throw Error("Unrecognized analysis status");
      const l=choose("Collection",libs,collection), v=choose("Comparison",variants,variant);
      const filter=add(add(tools,"label","Find a pathway "),"input");filter.type="search";
      const retained=add(add(tools,"label"),"input");retained.type="checkbox";
      retained.parentNode.append(" Same-direction hits in both comparisons");
      let limit=20;
      const hit=r=>r&&r[3]!==null&&r[3]<.05;
      function draw(){
        result.replaceChildren();
        collection=l.value;variant=v.value;
        const pair=data.libraries[collection], selected=pair[variant];
        const other=new Map(pair[variant==="full"?"common_support":"full"].rows.map(r=>[r[0],r]));
        const holds=r=>{const b=other.get(r[0]);return hit(r)&&hit(b)&&r[1]*b[1]>0;};
        const q=filter.value.trim().toLowerCase();
        const rows=selected.rows.filter(r=>rowLabel(r[0]).toLowerCase().includes(q)&&(!retained.checked||holds(r)));
        add(result,"p",selected.pos+" "+unit+" spots vs "+selected.neg+" comparison spots · "+selected.ranked.toLocaleString()+" ranked genes.");
        const note=add(result,"p","Comparison spots come from the same anatomy and spatial strata in C104. Positive NES favors the "+unit+"; negative NES favors comparison spots.");
        note.className="muted";
        if(selected.ties/selected.ranked>=.05)add(result,"p", (100*selected.ties/selected.ranked).toFixed(1)+
          "% of rank scores are tied in this comparison. Pathway ranks can change with the order of tied genes.").className="muted";
        add(result,"p",rows.length.toLocaleString()+" matching terms · "+rows.filter(hit).length+" with GSEA FDR < 0.05 · "+rows.filter(holds).length+" in the same direction below 0.05 in both comparisons.");
        if(selected.tested!==selected.rows.length)add(result,"p","Showing "+selected.rows.length.toLocaleString()+" of "+selected.tested.toLocaleString()+" tested terms. KEGG and BioCarta rows are retained in the analysis archive; FDR is from the original full collection.").className="muted";
        if(!rows.length){add(result,"p","No terms match these filters.");return;}
        const table=add(add(result,"div"),"table");table.parentNode.className="profile-scroll";table.className="terms";
        const head=add(add(table,"thead"),"tr");
        for(const name of ["Pathway or gene set","NES","Nominal p","GSEA FDR","Leading-edge fraction","Both comparisons"])add(head,"th",name).scope="col";
        const body=add(table,"tbody");
        for(const r of rows.slice(0,limit)){
          const tr=add(body,"tr");add(tr,"td",rowLabel(r[0]));add(tr,"td",r[1]===null?"—":r[1].toFixed(2));add(tr,"td",score(r[2],3,true));
          add(add(tr,"td"),hit(r)?"strong":"span",score(r[3],3,true));
          add(tr,"td",r[4]);add(tr,"td",holds(r)?"Same direction":"—");
        }
        if(rows.length>limit)add(result,"button","Show more terms").addEventListener("click",()=>{limit+=30;draw();});
      }
      for(const control of [l,v,filter,retained])control.addEventListener(control===filter?"input":"change",()=>{limit=20;draw();});
      draw();
    }catch{if(token===generation)result.textContent="Couldn’t load this group’s results. Select the tile to try again.";}
  }
  document.addEventListener("som-acc-selection",event=>render(event.detail));
})();
