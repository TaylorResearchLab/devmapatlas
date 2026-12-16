"use strict";
(() => {
 const base="./assets/cranley-community-spatial/", picker=document.getElementById("spatial-community");
 const results=document.getElementById("spatial-results"), status=document.getElementById("spatial-status");
 const back=document.getElementById("back-community"), pending=new Map();
 let index, serial=0;
 function add(parent,tag,text){const node=document.createElement(tag);if(text!==undefined)node.textContent=text;parent.append(node);return node;}
 async function get(name){const res=await fetch(base+name+".json");if(!res.ok)throw Error("Could not load spatial results");return res.json();}
 function selected(){const c=new URLSearchParams(location.hash.slice(1)).get("cluster");return Object.hasOwn(index.communities,c)?c:"3";}
 function title(c){const row=index.communities[c];return "C"+c+(row.label?" · "+row.label:"");}
 function drawMap(c,row,map,parent){
   const box=add(parent,"section");box.className="spatial-section";add(box,"h2","Tissue maps");
   const figure=add(box,"figure");figure.className="spatial-map";
   const ages=add(figure,"div");ages.className="spatial-ages";
   for(const a of index.ages) add(ages,"span",a+" PCW"+(index.sections[a].ffpe?" (FFPE)":""));
   const img=add(figure,"img");
   img.alt="Composite expression maps for community "+c+" at "+index.ages.join(", ")+" PCW";
   img.width=1276; img.height=139;img.src="data:image/webp;base64,"+map;
   const cap=add(figure,"figcaption","Mean centered within-section expression rank. All maps use the same color scale.");
   cap.className="muted";
   const legend=add(figure,"div");legend.setAttribute("aria-label","Color scale from −0.692 to +0.692");
   const swatch=add(legend,"div");swatch.className="spatial-legend";
   const lab=add(legend,"div");lab.className="spatial-legend-labels";
   ["−0.692","0","+0.692"].forEach(x=>add(lab,"small",x));
   const meta=add(box,"details");meta.className="spatial-meta";add(meta,"summary","Section IDs and spot counts");
   for(const age of index.ages){
     const {id,spots}=index.sections[age];add(meta,"div",age+" PCW · "+id+" · "+spots.toLocaleString()+" spots");
   }
 }
 function drawTable(c,values,parent){
   const box=add(parent,"section");box.className="spatial-section";add(box,"h2","Niche-by-age summary");
   add(box,"p","Mean composite score inside a niche minus the mean in the rest of the same section. A positive value means higher scores inside the niche. Parentheses show the number of spots in the niche. Comparisons require at least 10 spots inside and 10 outside.");
   const wrap=add(box,"div");wrap.className="clip";wrap.tabIndex=0;wrap.setAttribute("aria-label","Scrollable table of niche scores by age");
   const table=add(wrap,"table");table.className="terms spatial-table";
   const head=table.createTHead().insertRow();add(head,"th","Niche").scope="col";
   index.ages.forEach(age=>{add(head,"th",age+" PCW").scope="col";});
   const body=table.createTBody();
   index.niches.forEach((niche,i)=>{
     const tr=body.insertRow();add(tr,"th",niche==="Endocardial cusion"?"Endocardial cushion":niche).scope="row";
     values[i].forEach((cell,j)=>{
       const td=add(tr,"td");
       if(cell===null){add(td,"small","Not sampled");return;}
       const [spots,score]=cell;
       if(score===null){add(td,"small","Not scored ("+spots+")");return;}
       const x=Number(score.toFixed(3));
       add(td,"span",(x>0?"+":"")+x.toFixed(3)+" ");add(td,"small","("+spots+")");
       td.setAttribute("aria-label",index.ages[j]+" PCW: score "+x.toFixed(3)+", "+spots+" spots");
     });
   });
   add(box,"p","The 20 PCW left-ventricle section is shown in the individual-gene series; the community composites use the five sections shown here.").className="muted";
 }
 async function draw(){
   const c=selected(), token=++serial, row=index.communities[c];
   picker.value=c;back.href="./cranley-communities.html#cluster="+c;
   document.getElementById("spatial-chd-enrichment").href="./cranley-communities.html?collection=chd-sources#cluster="+c;
   document.title=title(c)+" on tissue | DevMap";
   results.replaceChildren();status.textContent="Loading "+title(c)+"…";
   const bucket=Math.floor(Number(c)/index.chunk);
   try{
     if(!pending.has(bucket))pending.set(bucket,get(bucket).catch(err=>{pending.delete(bucket);throw err;}));
     const [map,table]=(await pending.get(bucket))[c];
     if(token!==serial)return;
     if(!map||table.length!==index.niches.length)throw Error("Incomplete panel");
     status.textContent=title(c)+" · "+row.contributors+" of "+row.n+" member genes contribute to each composite.";
     drawMap(c,row,map,results);drawTable(c,table,results);
   }catch{
     if(token===serial){status.textContent="This community's spatial results could not load.";const b=add(results,"button","Retry");b.type="button";b.onclick=draw;}
   }
 }
 get("index").then(data=>{
   index=data; for(const c of Object.keys(index.communities)){add(picker,"option",title(c)).value=c;}
   picker.onchange=()=>{location.hash="cluster="+picker.value;};
   window.addEventListener("hashchange",draw);draw();
 }).catch(()=>{status.textContent="The spatial community index could not load. Reload to retry.";});
})();
