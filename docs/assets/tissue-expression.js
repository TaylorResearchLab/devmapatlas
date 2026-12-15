"use strict";

(() => {
  const assets = {JAG1:"jag1",ELN:"eln",LGR5:"lgr5"};
  const studyNames = {
    cranley:"Cranley · Developing heart", leshem:"Leshem · Outflow tract and valves",
    "gopee-face":"Gopee · Face skin","gopee-abdomen":"Gopee · Abdomen skin",
    zhang:"Zhang · Limb skin subset"
  };
  const load = new Map();
  const el = (parent,tag,value) => {
    const node=document.createElement(tag);
    if(value!==undefined) node.textContent=value;
    parent.append(node);
    return node;
  };
  function mapData(gene) {
    if(!load.has(gene)){
      const p = new Promise((resolve,reject) => {
        const script=el(document.head,"script");
        script.onload=() => {
          const data=window.devmapTissueMaps;
          delete window.devmapTissueMaps;
          Array.isArray(data) ? resolve(data) : reject(new Error("Missing map collection"));
        };
        script.onerror=reject;
        script.src="./assets/tissue-map-"+assets[gene]+".js";
      }).catch(e => {load.delete(gene);throw e});
      load.set(gene,p);
    }
    return load.get(gene);
  }

  window.renderDevMapTissueExpression = async (host,gene,options={}) => {
    if(!Object.hasOwn(assets,gene))return false;
    host.hidden=false;
    host.classList.add("tissue-expression-panel");
    el(host,"h2",gene+" expression on tissue");
    const status=el(host,"p","Loading tissue maps…");
    status.setAttribute("role","status");
    try {
      const collection=await mapData(gene);
      const entries=collection.filter(p=>(!options.study || options.study===p.study) &&
          (!options.sections || options.sections.includes(p.section)));
      if(!entries.length){
        status.textContent="No tissue expression map is indexed for "+gene+" in this atlas selection.";
        return false;
      }
      status.remove();
      const captionLabel=el(host,"label","Tissue section ");
      const select=el(captionLabel,"select");
      select.setAttribute("aria-label","Tissue expression section");
      for(const [study,title] of Object.entries(studyNames)){
        const group=entries.filter(p=>p.study===study);
        if(!group.length)continue;
        const optgroup=el(select,"optgroup");
        optgroup.label=title;
        for(const p of group){
          el(optgroup,"option",p.age+" · "+p.section).value=p.section;
        }
      }
      const figure=el(host,"figure");
      const img=el(figure,"img");
      img.width=680;
      img.height=405;
      const caption=el(figure,"figcaption");
      caption.setAttribute("aria-live","polite");
      const key=el(host,"div");
      key.className="tissue-expression-key";
      el(el(key,"span"),"i").className="zero";
      key.firstChild.append(" measured, not detected");
      const scale=el(key,"span");
      el(scale,"i").className="ramp";
      scale.append(" lower → higher expression");
      const note=el(host,"p","Color shows log(1 + counts per 10,000 total counts per spot), capped at 5. This is a descriptive spatial view; differences across assays are not calibrated.");
      note.className="muted";
      const initial=entries.find(p=>p.section===options.section) ??
          (!options.study ? entries.find(p=>p.histology) : null) ?? entries[0];
      select.value=initial.section;
      function draw(){
        const p=entries.find(m=>m.section===select.value);
        img.alt=gene+" spatial expression map, "+studyNames[p.study]+", "+p.age+", section "+p.section;
        img.src=p.src;
        caption.textContent=studyNames[p.study]+" · "+p.age+" · "+p.section+" · "+
            p.detected.toLocaleString()+" of "+p.total.toLocaleString()+" plotted spots detected. "+
            (p.histology?"Spots over registered histology.":"Dots follow the tissue coordinates; histology is not shown.")+
            (options.study?" Map shows the entire plotted section, not just the selected niche.":"");
      }
      select.addEventListener("change",draw);
      draw();
      return true;
    } catch{
      status.textContent="Tissue map could not load. Please reload to try again.";
      return false;
    }
  };
})();
