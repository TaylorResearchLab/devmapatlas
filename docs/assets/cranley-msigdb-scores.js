"use strict";
(() => {
  const base = "./assets/cranley-msigdb-scores/";
  const cols = {Hallmark:"Hallmark", C2_CP:"Canonical pathways", C5_GO_BP:"GO Biological Process"};
  let index;
  const chunks = new Map(), current = new WeakMap();
  async function get(path, compressed = false) {
    const res = await fetch(base + path);
    if (!res.ok) throw Error("Scores unavailable");
    return compressed ? new Response(res.body.pipeThrough(new DecompressionStream("gzip"))).json() : res.json();
  }
  function add(parent, tag, text) {
    const node = document.createElement(tag);
    if (text !== undefined) node.textContent = text;
    parent.append(node);
    return node;
  }
  function button(parent, text) {const b=add(parent,"button",text);b.type="button";return b;}
  const pretty = s => s.replace(/^(GOBP|HALLMARK)_/,"").replaceAll("_"," ").toLowerCase();
  window.renderCranleyMSigdb = async (root, group, size, collection) => {
    const panel = document.createElement("div");
    current.set(root,panel);root.replaceChildren(panel);
    const progress=add(panel,"p","Loading saved MSigDB scores…");progress.setAttribute("role","status");
    try {
      const idx = await (index ||= get("index.json").catch(e=>{index=null;throw e}));
      const chunk = Math.floor(Number(group)/idx.chunk);
      if(!chunks.has(chunk)) chunks.set(chunk,get(chunk+".json.gz",true).catch(e=>{chunks.delete(chunk);throw e}));
      const values=(await chunks.get(chunk))[group];
      if(current.get(root)!==panel || !panel.isConnected) return;
      if(!values || values.length!==idx.terms.length) throw Error("Incomplete results");
      const rows=idx.terms.map(([source,term,K],i)=>{
        const [hits,p,q]=values[i], expected=size*K/idx.N;
        return {source,term,label:pretty(term),hits,p,q,expected};
      }).filter(r=>!collection||r.source===collection)
        .sort((a,b)=>a.q-b.q||a.p-b.p||a.term.localeCompare(b.term));
      progress.remove();
      add(panel,"p","MSigDB 2026.1 · q values are adjusted across all 136 communities. GO Biological Process was corrected separately from the combined Hallmark and Canonical pathways run. Some source collections are omitted from display; q values are unchanged.").className="muted";
      const filters=add(panel,"div");
      const label=add(filters,"label","Filter pathways ");
      const search=add(label,"input");search.type="search";
      const scopeLabel=add(filters,"label"," Show ");
      const scope=add(scopeLabel,"select");
      for(const [value,text] of [["short","Shortlist (nominal p < 0.1)"],["sig","Significant only (q ≤ 0.05)"],["all","All scored pathways"]]){
        add(scope,"option",text).value=value;
      }
      scope.value="short";
      const status=add(panel,"p");status.setAttribute("aria-live","polite");
      const clip=add(panel,"div");clip.className="clip";clip.tabIndex=0;
      clip.setAttribute("aria-label","Scrollable pathway scores");
      const tab=add(clip,"table");tab.className="terms";
      const head=tab.createTHead().insertRow();
      for(const name of ["Pathway","Collection","Hits","Expected","Fold","p","q","Result"]){
        add(head,"th",name).scope="col";
      }
      const body=tab.createTBody();
      const pager=add(panel,"p");
      const prev=button(pager,"Previous"), next=button(pager,"Next");
      prev.after(document.createTextNode(" "));
      let page=0;
      function draw() {
        const q=search.value.toLowerCase().trim().replaceAll("_"," ").split(/\s+/).filter(Boolean);
        const matched=rows.filter(r=>(scope.value==="all" || (scope.value==="sig" ? r.q<=.05 : r.p<.1)) && q.every(w=>r.term.toLowerCase().replaceAll("_"," ").includes(w)));
        const sig=matched.filter(r=>r.q<=.05).length, first=25*page, last=Math.min(first+25,matched.length);
        status.textContent=matched.length ? `Showing ${first+1}–${last} of ${matched.length.toLocaleString()} scored pathways · ${sig} significant`
          : scope.value==="sig"?"No pathways pass q ≤ 0.05 in this selection."
          :scope.value==="short"?"No pathways match the shortlist (nominal p < 0.1). Select All scored pathways to widen the view."
          :"No scored pathways match this search.";
        body.replaceChildren();
        for(const r of matched.slice(first,last)){
          const tr=body.insertRow(), name=add(tr,"th",r.label);name.scope="row";name.title=r.term;name.style.textTransform="none";
          for(const value of [cols[r.source],r.hits,r.expected.toFixed(2),(r.hits/r.expected).toFixed(2),r.p.toPrecision(3),r.q.toPrecision(3)]){
            add(tr,"td",value);
          }
          const flag=add(tr,"td"); if(r.q<=.05)add(flag,"strong","Significant");else flag.textContent="Above cutoff";
        }
        clip.hidden=!matched.length;pager.hidden=matched.length<=25;
        prev.disabled=!page;next.disabled=last>=matched.length;
      }
      prev.onclick=()=>{page--;draw()};next.onclick=()=>{page++;draw()};
      search.oninput=scope.onchange=()=>{page=0;draw()};draw();
    } catch {
      if(current.get(root)===panel && panel.isConnected){
        progress.textContent="The saved enrichment scores could not load.";
        button(panel,"Retry").onclick=()=>window.renderCranleyMSigdb(root,group,size,collection);
      }
    }
  };
})();