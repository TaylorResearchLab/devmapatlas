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
  window.attachCranleyPathwayExpression = (index,label,onPosition) => {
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
    const defaultPosition = box.value;
    function updatedPosition() { onPosition?.(Number(box.value)); render(); }
    box.onchange = updatedPosition;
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
        wrap.tabIndex=0;wrap.setAttribute('aria-label','Scrollable community results');
      const t=add(wrap,'table'), head=add(add(t,'thead'),'tr');
      for(const x of ['Niche and age','Spots',...chosen.map(label)]) add(head,'th',x).scope='col';
      const rows=index.grid.map(([age,niche],i)=>{
        const [n,m,,v]=banks[i], rank=u16(v);
        return {where:`${niche}, ${age} PCW`,i,n,v:sets.map(s=>score(s,rank,m))};
      }).sort((a,b)=>(b.v[0]??-1)-(a.v[0]??-1)||a.i-b.i);
      const body=add(t,'tbody');
      for(const row of rows){
        const tr=add(body,'tr'), btn=add(add(tr,'td'),'button',row.where);
        btn.type='button';btn.onclick=()=>{box.value=row.i;updatedPosition();box.focus();};
        if(row.i===id) btn.setAttribute('aria-current','true');
        add(tr,'td',row.n.toLocaleString());
        row.v.forEach(v=>{add(tr,'td',v===null?'Not scored':v.toFixed(1));});
      }
    }
    return {setTerm(t,i){term=t;if(i !== undefined)box.value=i ?? defaultPosition;render();},setPosition(i){box.value=i ?? defaultPosition;render();}};
  };

  window.attachCranleyCommunityFeatures = (index, label, onMode, onCommunity) => {
    const $ = id => document.getElementById(id);
    const byNiche = $('feature-by-niche'), byCommunity = $('feature-by-community');
    const niche = $('feature-niche-view'), community = $('feature-community-view');
    if (!byNiche || !byCommunity || !niche || !community) return;
    const out = $('feature-community-results'), status = $('feature-community-status');
    let term, requested, generation = 0, memberships;

    function add(parent, tag, value) {
      const node = document.createElement(tag);
      if (value !== undefined) node.textContent = value;
      parent.append(node);
      return node;
    }
    function setMode(mode, refresh = true) {
      niche.hidden = mode !== 'niche';
      community.hidden = mode !== 'community';
      $('pin-pathway').hidden = !community.hidden;
      byNiche.setAttribute('aria-pressed', String(!niche.hidden));
      byCommunity.setAttribute('aria-pressed', String(!community.hidden));
      if (refresh && !community.hidden && term) void render();
      else ++generation;
    }
    byNiche.onclick = () => { setMode('niche');onMode?.('niche'); };
    byCommunity.onclick = () => { setMode('community');onMode?.('community'); };

    function groups() {
      if (!memberships) memberships = fetch('./cranley-communities.html').then(async response => {
        if (!response.ok) throw Error('Could not load community membership');
        const html = new DOMParser().parseFromString(await response.text(),'text/html');
        return JSON.parse(html.getElementById('cluster').textContent).groups;
      }).catch(error => { memberships = null; throw error; });
      return memberships;
    }
    function statistics(communities, plot, pathway) {
      const N = plot.length, M = pathway.size;
      const logFactorial = new Float64Array(N+1);
      for(let i=2;i<=N;++i) logFactorial[i]=logFactorial[i-1]+Math.log(i);
      const choose=(n,r)=>logFactorial[n]-logFactorial[r]-logFactorial[n-r];
      const bySymbol = new Map(plot.map(([gene],i)=>[gene,i]));
      const seen=new Set();
      const results = Object.entries(communities).map(([id,group])=>{
        const member=group.symbols.map(g=>bySymbol.get(g));
        if(member.some(i=>i===undefined || seen.has(i))) throw Error('Community and gene map do not match');
        member.forEach(i=>seen.add(i));
        const overlap=member.filter(i=>pathway.has(i)), n=member.length, k=overlap.length;
        const expected=M*n/N;
        let p=1;
        if(k>0){
          p=0;
          for(let x=k;x<=Math.min(n,M);++x) p+=Math.exp(choose(M,x)+choose(N-M,n-x)-choose(N,n));
          p=Math.min(1,p);
        }
        return {id,member,overlap,expected,fold:expected?k/expected:0,p,q:1};
      });
      if(seen.size!==N) throw Error('Community background is incomplete');
      results.sort((a,b)=>a.p-b.p || Number(a.id)-Number(b.id));
      let min=1;
      for(let i=results.length-1;i>=0;--i) results[i].q=min=Math.min(min,results[i].p*results.length/(i+1));
      return results;
    }
    function map(canvas, plot, row) {
      const ctx=canvas.getContext('2d');
      ctx.clearRect(0,0,680,420);
      function draw(ids,r,color) {
        ctx.beginPath();ctx.fillStyle=color;
        for(const i of ids){const [,x,y]=plot[i];ctx.moveTo(x+r,y);ctx.arc(x,y,r,0,2*Math.PI);}
        ctx.fill();
      }
      const hits=new Set(row.overlap), members=new Set(row.member);
      const dotRadius=1.5;
      draw(Array.from(plot.keys()).filter(i=>!members.has(i)),dotRadius,'#eff1f3');
      draw(row.member.filter(i=>!hits.has(i)),dotRadius,'#e5b92f');
      draw(row.overlap,dotRadius,'#39205d');
      canvas.setAttribute('aria-label','Gene UMAP of community '+row.id+' with '+row.overlap.length+' overlapping pathway genes highlighted');
    }
    async function render() {
      const token=++generation, active=term;
      out.replaceChildren();status.textContent='Loading community overlaps…';
      try {
        const [data,plot,sets]=await Promise.all([groups(),bundle('plot'),bundle('set-'+index.terms[active])]);
        if(token!==generation)return;
        const pathway=new Set(sets[active]||[]);
        status.textContent=label(active)+': '+pathway.size.toLocaleString()+' pathway genes in the '+plot.length.toLocaleString()+'-gene Cranley map.';
        if(!pathway.size){add(out,'p','None of this pathway’s genes are in the map.');return;}
        const rows=statistics(data,plot,pathway);
        const layout=add(out,'div');layout.className='expression-layout';
        const left=add(layout,'div'), right=add(layout,'div');
        const title=add(left,'h4');
        const canvas=add(left,'canvas'); canvas.width=680; canvas.height=420;
        canvas.style.width='100%';canvas.style.height='auto';
        canvas.setAttribute('role','img');
        const note=add(left,'div');note.className='key muted';
        for(const [color,label] of [['#eff1f3','Outside selected community'],['#e5b92f','Selected community, not in pathway'],['#39205d','Pathway hit in selected community']]){
          const item=add(note,'span'), swatch=add(item,'i');
          swatch.style.backgroundColor=color;swatch.style.borderRadius='50%';swatch.setAttribute('aria-hidden','true');
          add(item,'span',label);
        }
        const links=add(left,'p'), overlap=add(left,'p');
        const wrap=add(right,'div');wrap.className='heat-scroll';
        wrap.style.maxHeight='27rem';wrap.style.overflow='auto';
        const table=add(wrap,'table');table.setAttribute('aria-label','All gene communities for the selected pathway');
        const header=add(add(table,'thead'),'tr');
        for(const item of ['Community','Overlap','Expected','Fold','q-value'])add(header,'th',item).scope='col';
        const body=add(table,'tbody'), buttons=[];
        function select(row) {
          requested=row.id;onCommunity?.(row.id);
          title.textContent='Gene UMAP · Community '+row.id;
          links.replaceChildren();const link=add(links,'a','Open community '+row.id);link.href='./cranley-communities.html#cluster='+encodeURIComponent(row.id);
          const symbols=row.overlap.map(i=>plot[i][0]).sort();
          overlap.textContent=symbols.length?symbols.join(', '):'No overlap with this pathway.';
          for(const [button,id] of buttons)button.setAttribute('aria-pressed',String(id===row.id));
          map(canvas,plot,row);
        }
        for(const row of rows) {
          const tr=add(body,'tr'), button=add(add(tr,'td'),'button','C'+row.id);
          button.type='button';button.onclick=()=>select(row);buttons.push([button,row.id]);
          add(tr,'td',row.overlap.length+' / '+row.member.length);
          add(tr,'td',row.expected.toFixed(2));
          add(tr,'td',row.fold.toFixed(2)+'×');
          const q=row.q<.001?row.q.toExponential(2):row.q.toFixed(3);
          add(tr,'td',q+(row.q<.05?' *':''));
        }
        select(rows.find(r => r.id === requested) ?? rows[0]);
      } catch (error) {
        if(token===generation)status.textContent='Community results could not load. Select By community to retry.';
      }
    }
    return {setMode, setTerm(t,id){term=t;if(id !== undefined)requested=id;if(!community.hidden)void render();}};
  };
})();
