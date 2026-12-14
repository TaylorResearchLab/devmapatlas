'use strict';
(() => {
  const byId = id => document.getElementById(id);
  const rows = window.cranleyFeatureRows;
  const status = byId('search-status');
  if (!Array.isArray(rows) || !rows.length) {
    status.textContent = 'The Cranley summary could not load. Try reloading this page.';
    return;
  }
  const form = byId('feature-search'), input = byId('feature-query');
  const picker = byId('match-picker'), select = byId('feature-term');
  const results = byId('results'), heatmap = byId('heatmap'), detail = byId('feature-detail');
  const byPosition = new Map(rows.map(r => [position(r[1], r[0]), r]));
  const names = [...new Set(rows.map(r => r[1]))].sort((a,b) => a.localeCompare(b));
  const ages = [...new Set(rows.map(r => r[0]))].sort((a,b) => a-b);
  const terms = [...new Set(rows.flatMap(r => r[3].map(h => h[0])))];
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
  function search(q) {
    const value = normalized(q);
    const look = aliases.get(value) || [value];
    const pattern = look[0];
    const matches = value ? terms.filter(t => look.some(s => normalized(label(t)).includes(s) || normalized(t) === value)) : [];
    matches.sort((a,b) => Number(normalized(label(b)) === pattern) - Number(normalized(label(a)) === pattern) ||
                         label(a).localeCompare(label(b)));
    select.replaceChildren();
    matches.forEach(t => { add(select,'option',label(t)).value = t; });
    picker.hidden = !matches.length;
    results.hidden = !matches.length;
    status.textContent = matches.length
      ? value === 'cohesin'
        ? 'Showing related biological processes. Sister chromatid cohesion is broader than cohesin complex membership.'
        : `${matches.length} matching process${matches.length === 1 ? '' : 'es'} in the saved Cranley results.`
      : value ? 'No matching process is listed in this export. Try EMT or cohesin.' : 'Enter a process or keyword.';
    if (matches.length) render(matches[0]);
  }
  function render(term) {
    byId('heat-title').textContent = label(term);
    heatmap.replaceChildren();
    detail.replaceChildren();
    add(detail, 'p', 'Select a colored cell for its overlap, fold enrichment and adjusted q-value.');
    const header = add(add(heatmap,'thead'),'tr');
    add(header, 'th', 'Niche').scope = 'col';
    ages.forEach(a => { add(header, 'th', `${a} PCW`).scope = 'col'; });
    const body = add(heatmap, 'tbody');
    let active = null;
    for (const name of names) {
      const tr = add(body, 'tr');
      add(tr, 'th', name).scope = 'row';
      for (const age of ages) {
        const row = byPosition.get(position(name,age));
        const hit = row?.[3].find(r => r[0] === term);
        const td = add(tr, 'td');
        const where = `${name}, ${age} PCW`;
        if (!hit) {
          const state = !row ? ['absent','Niche not listed'] : !row[2] ? ['unscored','Niche present, not scored'] : ['unreported','Result not in export'];
          td.className = state[0];
          td.setAttribute('aria-label', `${where}: ${state[1]}`);
          td.title = state[1];
          continue;
        }
        const [,overlap,available,fold,q] = hit;
        const button = add(td,'button',`${fold.toFixed(2)}×`);
        button.type = 'button';
        button.setAttribute('aria-pressed','false');
        button.setAttribute('aria-label', `${where}: ${fold.toFixed(2)} fold enrichment`);
        const strength = Math.max(0,Math.min(1, Math.log2(fold)/4));
        button.style.backgroundColor = `hsl(164 34% ${92-66*strength}%)`;
        button.style.color = strength > .65 ? '#fff' : '#172b3b';
        button.addEventListener('click', () => {
          active?.setAttribute('aria-pressed','false');
          active = button;
          button.setAttribute('aria-pressed','true');
          detail.replaceChildren();
          add(detail,'strong',where);
          add(detail,'p',`${overlap} of ${available} genes from this GO set in the tested background overlapped the niche list. ${fold.toFixed(2)}× enrichment; adjusted q = ${q.toPrecision(3)}.`);
        });
      }
    }
  }
  form.addEventListener('submit', e => { e.preventDefault(); search(input.value); });
  select.addEventListener('change', () => render(select.value));
  for (const b of document.querySelectorAll('[data-query]')) {
    b.addEventListener('click', () => { input.value = b.dataset.query; search(input.value); });
  }
  search(input.value);
})();
