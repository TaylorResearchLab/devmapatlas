"use strict";
(() => {
  const picker=document.querySelector("#som-view");
  if(!picker)return;
  const tiles=[...document.querySelectorAll("button[data-node]")];
  const dots=[...document.querySelectorAll("circle[data-node]")];
  const detail=document.querySelector("#detail");
  const enrichment=document.querySelector("#som-enrichment");
  const archivedTitle=enrichment.querySelector("h2");
  const originalTitle=archivedTitle.textContent;
  const jump=document.querySelector('#som-enrichment-jump');
  const hint=document.querySelector('#som-group-note');
  const groups=new Map();
  const colors=["#d7eee8","#efe0f2","#fae9c0","#dae6fb","#f5ddd1","#e6e9cc"];
  let ready=null;
  function resetTile(tile){
    tile.classList.remove("som-merged-tile");
    tile.style.removeProperty("--group-color");
    tile.querySelector(".som-group-id")?.remove();
    tile.setAttribute("aria-label",tile.dataset.originalAria);
  }
  function mark(group){
    const selected=new Set(group.tiles.map(String));
    for(const tile of tiles)tile.setAttribute("aria-pressed",String(selected.has(tile.dataset.node)));
    for(const dot of dots){
      const active=selected.has(dot.dataset.node);
      dot.classList.toggle("active",active);
      if(active)dot.parentNode.append(dot);
    }
    detail.textContent=group.id+" · Original "+(group.tiles.length===1?"node ":"nodes ")+group.tiles.join(" + ")+" · "+group.spots+" spots · "+Object.entries(group.anatomy).map(([key,n])=>key+": "+n).join("; ");
    const tile=group.tiles[0];
    const showArchive=group.tiles.length===1 && tile<3;
    enrichment.hidden=!showArchive;
    const link=jump.querySelector("a");
    link.href=showArchive?"#som-enrichment":"#som-group-enrichment";
    link.textContent=showArchive?"View archived Reactome results for tile "+tile:"Scroll down for enrichment results";
    document.dispatchEvent(new CustomEvent("som-acc-selection",{detail:showArchive?null:group}));
    if(showArchive){
      archivedTitle.textContent="Archived Reactome enrichment · Tile "+tile;
      document.dispatchEvent(new CustomEvent("som-archive-selection",{detail:tile}));
    }
  }
  function restore(){
    hint.hidden=true;hint.textContent="";
    document.dispatchEvent(new CustomEvent("som-acc-selection",{detail:null}));
    archivedTitle.textContent=originalTitle;
    jump.querySelector("a").href="#som-enrichment";
    jump.querySelector("a").textContent="Scroll down for enrichment results";
    enrichment.hidden=false;jump.hidden=false;
    for(const tile of tiles)resetTile(tile);
    const tile=tiles.find(t=>t.getAttribute("aria-pressed")==="true")??tiles[0];
    tile.click();
  }
  for(const tile of tiles){
    tile.dataset.originalAria=tile.getAttribute("aria-label");
    tile.addEventListener("click",event=>{
      if(picker.value!=="grouped")return;
      event.stopImmediatePropagation();
      const group=groups.get(Number(tile.dataset.node));
      if(group)mark(group);
    },true);
  }
  async function change(){
    if(picker.value!=="grouped"){restore();return;}
    hint.hidden=false;hint.textContent="Loading grouped nodes…";
    try{
      ready=ready??fetch("./assets/c104-som-acc.json?v=q80").then(r=>{
        if(!r.ok)throw Error("Missing ACC grouping");
        return r.json();
      }).catch(err=>{ready=null;throw err;});
      const data=await ready;
      if(picker.value!=="grouped")return;
      const assigned=data.groups.flatMap(g=>g.tiles).sort((a,b)=>a-b);
      if(data.grid!==8||data.original_assignments_reproduced!==dots.length||
         assigned.length!==tiles.length||assigned.some((id,i)=>id!==i))throw Error("ACC grouping does not match the map");
      groups.clear();
      const merged=data.groups.filter(g=>g.tiles.length>1);
      for(const g of data.groups)for(const tile of g.tiles)groups.set(tile,g);
      for(const tile of tiles){
        const g=groups.get(Number(tile.dataset.node));
        resetTile(tile);
        if(g.tiles.length>1){
          tile.classList.add("som-merged-tile");
          tile.style.setProperty("--group-color",colors[merged.indexOf(g)%colors.length]);
          const label=document.createElement("span");
          label.className="som-group-id";label.textContent=g.id;
          tile.append(label);
          tile.setAttribute("aria-label",tile.dataset.originalAria+", "+g.id+", original nodes "+g.tiles.join(" and "));
        }
      }
      enrichment.hidden=true;jump.hidden=false;jump.querySelector("a").href="#som-group-enrichment";
      hint.textContent=merged.length+" groups combine neighboring SOM tiles (80th-percentile distance cutoff). Select either tile to highlight the combined spots, which can lie in separate parts of the section. Tiles 0–2 have archived Reactome results. Other tiles show their enrichment scores or why they could not be tested.";
      const selected=groups.get(Number(tiles.find(t=>t.getAttribute("aria-pressed")==="true")?.dataset.node));
      mark(selected?.tiles.length>1?selected:merged[0]??data.groups[0]);
    }catch{
      if(picker.value!=="grouped")return;
      picker.value="original";restore();
      hint.hidden=false;hint.textContent="The grouped view could not load. The original SOM is shown.";
    }
  }
  picker.addEventListener("change",change);
})();