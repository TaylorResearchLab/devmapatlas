'use strict';
(() => {
  const palette = ['#086765', '#6740a8', '#9b4f09', '#2662a5'];
  const cached = new Map();
  function bundle(key) {
    if (!cached.has(key)) {
      const promise = new Promise((resolve, reject) => {
        const script = document.createElement('script');
        script.src = './assets/cranley-pathway-' + key + '.js?v=1';
        script.onload = resolve;
        script.onerror = reject;
        document.head.append(script);
      }).then(async () => {
        const bytes = Uint8Array.from(atob(window.devmapPathwayData[key]), c => c.charCodeAt(0));
        delete window.devmapPathwayData[key];
        const data = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
        return new Response(data).json();
      }).catch(e => { cached.delete(key); throw e; });
      cached.set(key, promise);
    }
    return cached.get(key);
  }
  function u16(encoded) {
    const byte = atob(encoded);
    const a = new Uint16Array(byte.length / 2);
    for (let i = 0; i < a.length; ++i) a[i] = byte.charCodeAt(2*i) | (byte.charCodeAt(2*i+1) << 8);
    return a;
  }
  function score(set, ranked, m) {
    let n = 0, ranks = 0;
    for (const i of set) if (ranked[i]) { ++n; ranks += ranked[i] / 2; }
    return n && m > n ? 100 * (ranks - n*(n+1)/2)/(n*(m-n)) : null;
  }
  window.attachCranleyPathwayExpression = (index,label) => {
    const $ = id => document.getElementById(id);
    const box = $('expression-position'), pin = $('pin-pathway'), tags = $('expression-pins');
    const canvas = $('pathway-map'), ctx = canvas.getContext('2d');
    const status = $('expression-status'), scores = $('expression-scores'), genes = $('expression-genes');
    const saved = new Set(), overview = $('expression-overview'), overviewResults = $('expression-overview-results');
    overview.ontoggle = () => { if (overview.open && term) render(); };
    let term, serial = 0;
    function add(parent, tag, text) {
      const el = document.createElement(tag);
      if (text !== undefined) el.textContent = text;
      parent.append(el);
      return el;
    }
    index.grid.map(([age,niche], i) => [age,niche,i])
      .sort((x,y) => x[0]-y[0] || x[1].localeCompare(y[1]))
      .forEach(([age,niche,i]) => { add(box,'option',age+' PCW · '+niche).value = i; });
    box.value = index.grid.findIndex(([a,n]) => a === 4 && n === 'Great vessel');
    box.onchange = () => render();
    pin.onclick = () => {
      if (saved.has(term)) saved.delete(term);
      else if (saved.size < 3) saved.add(term);
      render();
    };
    async function render() {
      const ticket = ++serial, id = Number(box.value), [age,niche] = index.grid[id];
      const chosen = [...new Set([term, ...saved])];
      tags.replaceChildren();
      pin.disabled = saved.size >= 3 && !saved.has(term);
      pin.textContent = saved.has(term) ? 'Unpin pathway' : 'Keep for comparison';
      for (const t of saved) {
        const b = add(tags,'button',label(t)+' ×');
        b.type='button';
        b.setAttribute('aria-label','Unpin '+label(t));
        b.onclick=() => { saved.delete(t); render(); };
      }
      scores.replaceChildren(); genes.replaceChildren(); ctx.clearRect(0,0,680,420);
      overviewResults.replaceChildren();
      if (overview.open) add(overviewResults,'p','Loading scores across ages…');
      canvas.onpointermove = null;
      canvas.removeAttribute('title');
      status.textContent='Loading pathway expression…';
      let plot, data, sets;
      try {
        [plot,data,sets] = await Promise.all([bundle('plot'),bundle('age-'+age),
          Promise.all(chosen.map(t => bundle('set-'+index.terms[t]).then(x=>x[t])))]);
      } catch {
        if (ticket === serial) status.textContent='Expression data could not load. Try selecting the niche again.';
        return;
      }
      if (ticket !== serial) return;
      const [spots, measured, encodedDet, encodedRank] = data[id];
      const det = u16(encodedDet), ranks = u16(encodedRank);
      status.textContent = `${niche}, ${age} PCW · ${spots.toLocaleString()} spots · ${measured.toLocaleString()} measured UMAP genes`+
        (spots < 10 ? ' · Fewer than 10 spots; interpret cautiously.' : '.');
      const table = add(scores,'table');
      const tr = add(add(table,'thead'),'tr');
      for (const title of ['Pathway','Detected / measured','Expression score']) add(tr,'th',title).scope='col';
      const tbody = add(table,'tbody');
      const marks = new Map();
      sets.forEach((ids,k) => {
        const row = add(tbody,'tr');
        const cell = add(row,'td');
        add(cell,'i').style.backgroundColor=palette[k];
        add(cell,'span',label(chosen[k]));
        const available = ids.filter(i=>det[i]!==65535);
        const visible = available.filter(i=>det[i]>0);
        add(row,'td',`${visible.length} / ${available.length}`);
        const auc=score(ids,ranks,measured);
        add(row,'td',auc===null?'Not scored':auc.toFixed(1));
        visible.forEach(i=>{const current=marks.get(i)||[];current.push(k);marks.set(i,current);});
        const d = add(genes,'details');
        d.open = k === 0;
        add(d,'summary',label(chosen[k])+': '+visible.length+' detected genes');
        const list = visible.slice().sort((a,b)=>det[b]-det[a]||plot[a][0].localeCompare(plot[b][0]));
        if (list.length) {
          const copy = add(d,'button','Copy gene list');
          copy.type = 'button';
          copy.setAttribute('aria-label','Copy gene list for '+label(chosen[k]));
          const feedback = add(d,'span');
          feedback.setAttribute('role','status');
          let manual;
          const symbols = list.map(i=>plot[i][0]).join('\n');
          copy.onclick = async () => {
            try {
              await navigator.clipboard.writeText(symbols);
              if (manual) manual.hidden = true;
              feedback.textContent = ` Copied ${list.length} gene ${list.length === 1 ? 'symbol' : 'symbols'}.`;
            } catch {
              if (!d.isConnected) return;
              if (!manual) {
                manual = add(d,'textarea');
                manual.readOnly = true;
                manual.rows = 5;
                manual.value = symbols;
                manual.setAttribute('aria-label','Gene symbols to copy');
              }
              manual.hidden = false;
              feedback.textContent = ' Clipboard access blocked. Press ⌘C or Ctrl+C to copy the selected symbols.';
              manual.focus();
              manual.select();
            }
          };
        }
        add(d,'p',list.length ? list.map(i=>`${plot[i][0]} (${det[i]}/${spots} spots)`).join(', ') : 'None detected.');
      });
      ctx.beginPath(); ctx.fillStyle='#d1dbe1';
      for (const [,x,y] of plot) {ctx.moveTo(x+1.45,y);ctx.arc(x,y,1.45,0,2*Math.PI);}
      ctx.fill();
      for (const [i,classes] of marks) {
        const [,x,y]=plot[i], r=classes.length>1?4.5:3.5;
        if(classes.length>1) {ctx.beginPath();ctx.arc(x,y,r+.75,0,2*Math.PI);ctx.fillStyle='#172b3b';ctx.fill();}
        classes.forEach((k,j)=>{
          ctx.beginPath();ctx.moveTo(x,y);ctx.arc(x,y,r,2*Math.PI*j/classes.length,2*Math.PI*(j+1)/classes.length);
          ctx.closePath();ctx.fillStyle=palette[k];ctx.fill();
        });
      }
      canvas.setAttribute('aria-label',`Cranley gene UMAP: ${marks.size} detected genes highlighted across ${chosen.length} selected pathways in ${niche}, ${age} PCW`);
      if (overview.open) void renderOverview(chosen, sets, id, ticket);
      canvas.onpointermove = event => {
        const r=canvas.getBoundingClientRect(), xx=(event.clientX-r.left)*680/r.width, yy=(event.clientY-r.top)*420/r.height;
        let best=null, distance=49;
        for(const i of marks.keys()){
          const [g,x,y]=plot[i], d=(xx-x)**2+(yy-y)**2;
          if(d<distance){distance=d;best=`${g}: ${det[i]}/${spots} spots`;}
        }
        canvas.title=best||'';
      };
    }
    async function renderOverview(chosen, sets, id, ticket) {
      const aa = [...new Set(index.grid.map(r=>r[0]))];
      let banks;
      try { banks = Object.assign({}, ...await Promise.all(aa.map(a=>bundle('age-'+a)))); }
      catch {
        if(ticket===serial) overviewResults.textContent='Some age data did not load. Close and reopen to retry.';
        return;
      }
      if(ticket!==serial || !overview.open) return;
      overviewResults.replaceChildren();
      add(overviewResults,'p','Sorted by the active pathway’s expression score. These are descriptive scores, not enrichment p-values. Select a niche to see its genes.').className='muted';
      const wrap=add(overviewResults,'div');wrap.className='heat-scroll';
      const t=add(wrap,'table'), head=add(add(t,'thead'),'tr');
      for(const x of ['Niche and age','Spots',...chosen.map(label)]) add(head,'th',x).scope='col';
      const rows=index.grid.map(([age,niche],i)=>{
        const [n,m,,v]=banks[i], rank=u16(v);
        return {where:`${niche}, ${age} PCW`,i,n,v:sets.map(s=>score(s,rank,m))};
      }).sort((a,b)=>(b.v[0]??-1)-(a.v[0]??-1)||a.i-b.i);
      const body=add(t,'tbody');
      for(const row of rows){
        const tr=add(body,'tr'), btn=add(add(tr,'td'),'button',row.where);
        btn.type='button';btn.onclick=()=>{box.value=row.i;render();box.focus();};
        if(row.i===id) btn.setAttribute('aria-current','true');
        add(tr,'td',row.n.toLocaleString());
        row.v.forEach(v=>{add(tr,'td',v===null?'Not scored':v.toFixed(1));});
      }
    }
    return {setTerm(t){term=t;render();},setPosition(i){box.value=i;render();}};
  };
})();
