'use strict';
(() => {
  const byId = id => document.getElementById(id);
  const index = window.cranleyFeatureIndex;
  const rows = index?.grid;
  const status = byId('search-status');
  if (!Array.isArray(rows) || !rows.length) {
    status.textContent = 'The Cranley summary could not load. Try reloading this page.';
    return;
  }
  const form = byId('feature-search'), input = byId('feature-query');
  const picker = byId('match-picker'), select = byId('feature-term');
  const results = byId('results'), heatmap = byId('heatmap'), detail = byId('feature-detail');
  const byPosition = new Map(rows.map((r,i) => [position(r[1], r[0]), i]));
  const names = [...new Set(rows.map(r => r[1]))].sort((a,b) => a.localeCompare(b));
  const ages = [...new Set(rows.map(r => r[0]))].sort((a,b) => a-b);
  const terms = Object.keys(index.terms);
  const termSet = new Set(terms);
  const copy = byId('copy-feature-link'), feedback = byId('feature-link-status');
  const fallback = byId('feature-link-fallback'), linkField = byId('feature-link-url');
  let mode = 'niche', currentTerm = null, selectedPosition = null, selectedCluster = null;
  let highlightNiche = null;
  const expression = window.attachCranleyPathwayExpression?.(index, label, rowId => {
    selectedPosition = rowId;
    highlightNiche?.(rowId);
    updateLink();
  });
  const communities = window.attachCranleyCommunityFeatures?.(index, label, view => {
    mode = view;
    updateLink();
  }, cluster => {
    selectedCluster = cluster;
    updateLink();
  });

  function updateLink() {
    if (!currentTerm) return;
    const hash = new URLSearchParams({term: currentTerm, view: mode});
    if (mode === 'niche' && selectedPosition !== null && rows[selectedPosition]) {
      const [age,niche] = rows[selectedPosition];
      hash.set('age', age);
      hash.set('niche', niche);
    }
    if (mode === 'community' && selectedCluster !== null) hash.set('cluster', selectedCluster);
    const next = '#' + hash;
    if (location.hash !== next) {
      history.replaceState(null, '', next);
      if (feedback) feedback.textContent = '';
    }
    if (linkField) linkField.value = location.href;
  }

  function restoreLink() {
    const hash = new URLSearchParams(location.hash.slice(1));
    const term = hash.get('term');
    mode = hash.get('view') === 'community' ? 'community' : 'niche';
    selectedPosition = byPosition.get(position(hash.get('niche'),Number(hash.get('age')))) ?? null;
    const cluster = hash.get('cluster') || '';
    selectedCluster = /^[0-9]{1,3}$/.test(cluster) ? cluster : null;
    communities?.setMode(mode,false);
    if (termSet.has(term)) {
      input.value = label(term);
      search(input.value,term);
    } else {
      if (term) input.value = input.defaultValue;
      search(input.value);
      if (term) status.textContent = 'That process is not available in this atlas. Showing the default search.';
    }
  }

  copy?.addEventListener('click', async () => {
    updateLink();
    try {
      await navigator.clipboard.writeText(location.href);
      feedback.textContent = 'Link copied.';
      fallback.hidden = true;
    } catch {
      fallback.hidden = false;
      linkField.focus();
      linkField.select();
      feedback.textContent = 'Select and copy the address below.';
    }
  });
  const parts = new Map();
  let request = 0;
  function loadPart(slot) {
    if (!parts.has(slot)) {
      const task = new Promise((resolve, reject) => {
        const script = document.createElement('script');
        script.src = './assets/cranley-feature-part-' + slot + '.js?v=2';
        script.onload = resolve;
        script.onerror = reject;
        document.head.append(script);
      }).then(async () => {
        const bytes = Uint8Array.from(atob(window.cranleyFeatureParts[slot]), c => c.charCodeAt(0));
        const data = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
        return new Response(data).json();
      }).catch(error => { parts.delete(slot); throw error; });
      parts.set(slot, task);
    }
    return parts.get(slot);
  }
  const aliases = new Map([
    ['emt', ['epithelial to mesenchymal transition']],
    ['cohesin', ['sister chromatid cohesion', 'cohesin']],
  ]);
  function position(n, a) { return JSON.stringify([n, a]); }
  function label(term) {
    const name = term.replace(/^GOBP_/, '').replaceAll('_', ' ').toLowerCase();
    return name[0].toUpperCase() + name.slice(1);
  }
  function normalized(s) { return s.toLowerCase().replace(/[^a-z0-9]+/g,' ').trim(); }
  function add(parent, tag, value) {
    const el = document.createElement(tag);
    if (value !== undefined) el.textContent = value;
    parent.append(el);
    return el;
  }
  function search(q, preferred) {
    const value = normalized(q);
    const look = aliases.get(value) || [value];
    const pattern = look[0];
    const matches = value ? terms.filter(t => look.some(s => normalized(label(t)).includes(s) || normalized(t) === value)) : [];
    matches.sort((a,b) => Number(normalized(label(b)) === pattern) - Number(normalized(label(a)) === pattern) ||
                         label(a).localeCompare(label(b)));
    if (preferred && !matches.includes(preferred)) matches.unshift(preferred);
    select.replaceChildren();
    matches.forEach(t => { add(select,'option',label(t)).value = t; });
    picker.hidden = !matches.length;
    results.hidden = !matches.length;
    status.textContent = matches.length
      ? value === 'cohesin'
        ? 'Showing related biological processes. Sister chromatid cohesion is broader than cohesin complex membership.'
        : `${matches.length} matching process${matches.length === 1 ? '' : 'es'} in the Cranley tests.`
      : value ? 'No matching process is listed in the Cranley tests. Try EMT or cohesin.' : 'Enter a process or keyword.';
    if (matches.length) {
      select.value = preferred || matches[0];
      render(select.value);
    } else {
      ++request;
      currentTerm = null;
      highlightNiche = null;
      if (location.hash) history.replaceState(null,'',location.pathname + location.search);
    }
  }
  async function render(term) {
    const sequence = ++request;
    currentTerm = term;
    updateLink();
    highlightNiche = null;
    byId('heat-title').textContent = label(term);
    expression?.setTerm(term, selectedPosition);
    communities?.setTerm(term, selectedCluster);
    heatmap.replaceChildren();
    detail.replaceChildren();
    add(detail, 'p', 'Loading scored results…');
    let values;
    try { values = (await loadPart(index.terms[term]))[term]; }
    catch {
      if (sequence === request) detail.textContent = 'Results did not load. Try the search again.';
      return;
    }
    if (sequence !== request) return;
    const scores = new Map();
    for (let i = 0; i < values.length; i += 5) scores.set(values[i], values.slice(i+1,i+5));
    detail.replaceChildren();
    add(detail, 'p', 'Select a cell for its overlap, fold enrichment and adjusted q-value.');
    const header = add(add(heatmap,'thead'),'tr');
    add(header, 'th', 'Niche').scope = 'col';
    ages.forEach(a => { add(header, 'th', `${a} PCW`).scope = 'col'; });
    const body = add(heatmap, 'tbody');
    let active = null;
    const detailsByRow = new Map();
    for (const name of names) {
      const tr = add(body, 'tr');
      add(tr, 'th', name).scope = 'row';
      for (const age of ages) {
        const rowId = byPosition.get(position(name,age));
        const row = rows[rowId];
        const hit = scores.get(rowId);
        const td = add(tr, 'td');
        const where = `${name}, ${age} PCW`;
        if (!hit) {
          const state = !row ? ['absent','Niche not listed'] : !row[2] ? ['unscored','Niche present, not scored'] : ['untested','Gene set not eligible in this age’s background'];
          td.className = state[0];
          td.setAttribute('aria-label', `${where}: ${state[1]}`);
          td.title = state[1];
          continue;
        }
        const [overlap,available,q,significant] = hit;
        const fold = overlap * row[3] / (available * row[2]);
        const button = add(td,'button',`${fold.toFixed(2)}×${significant ? ' *' : ''}`);
        if (significant) button.classList.add('significant');
        button.type = 'button';
        button.setAttribute('aria-pressed','false');
        button.setAttribute('aria-label', `${where}: ${fold.toFixed(2)} fold enrichment${significant ? ', significant' : ''}`);
        const strength = fold === 0 ? 1 : Math.min(1, Math.abs(Math.log2(fold))/3);
        const hue = fold >= 1 ? 164 : 36;
        button.style.backgroundColor = `hsl(${hue} 40% ${96-56*strength}%)`;
        button.style.color = strength > .72 && fold > 1 ? '#fff' : '#172b3b';
        const choose = () => {
          active?.setAttribute('aria-pressed','false');
          active = button;
          button.setAttribute('aria-pressed','true');
          detail.replaceChildren();
          add(detail,'strong',where);
          add(detail,'p',`${overlap} of ${available} eligible genes in this GO set overlapped the ${row[2].toLocaleString()} genes with positive peak specificity in this niche (${row[3].toLocaleString()} genes in the age-specific background). ${fold.toFixed(2)}× enrichment; adjusted q = ${q.toPrecision(5)}${significant ? ' (significant)' : ' (not significant)'}.`);
        };
        detailsByRow.set(rowId,choose);
        button.addEventListener('click', () => {
          selectedPosition = rowId;
          expression?.setPosition(rowId);
          choose();
          updateLink();
        });
      }
    }
    highlightNiche = rowId => {
      const show = detailsByRow.get(rowId);
      if (show) show();
      else {
        active?.setAttribute('aria-pressed','false');
        active = null;
        detail.textContent = 'No scored enrichment for the selected niche and age.';
      }
    };
    if (selectedPosition !== null) highlightNiche(selectedPosition);
  }
  form.addEventListener('submit', e => { e.preventDefault(); search(input.value); });
  select.addEventListener('change', () => render(select.value));
  for (const b of document.querySelectorAll('[data-query]')) {
    b.addEventListener('click', () => { input.value = b.dataset.query; search(input.value); });
  }
  window.addEventListener('hashchange',restoreLink);
  restoreLink();
})();
