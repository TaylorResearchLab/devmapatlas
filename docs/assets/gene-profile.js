"use strict";
(async () => {
  const $ = id => document.getElementById(id);
  const add = (parent, tag, text) => {
    const node = document.createElement(tag);
    if (text !== undefined) node.textContent = text;
    parent.append(node);
    return node;
  };
  const link = (parent, name, href) => { const a = add(parent, "a", name); a.href = href; return a; };
  const cite = (parent, name, href) => {
    const p = add(parent, "p");
    p.className = "source";
    link(p, name, href);
  };
  const releases = window.DEVMAP_RELEASES || {};
  const original = new URLSearchParams(location.search).get("gene")?.trim() || "";
  const query = original.toUpperCase();
  const status = $("profile-message");
  if (!query) {
    status.textContent = "Enter an approved human gene symbol or an HGNC ID.";
    return;
  }
  let catalog;
  try {
    status.textContent = "Loading gene profile…";
    catalog = await unpack(window.devmapGeneCatalogGzip);
    status.textContent = "";
    delete window.devmapGeneCatalogGzip;
  } catch {
    status.textContent = "The gene catalog could not load. Reload this page to try again.";
    return;
  }
  const {genes, communities, sources} = catalog;
  const symbols = new Set([...Object.keys(genes), ...Object.keys(communities), ...Object.keys(releases)]);
  const folded = new Map();
  for (const symbol of symbols) {
    const key = symbol.toUpperCase();
    const candidates = folded.get(key) || [];
    candidates.push(symbol);
    folded.set(key, candidates);
  }
  const options = folded.get(query) || [];
  const approved = options.filter(symbol => Object.hasOwn(genes, symbol));
  const idSymbol = /^HGNC:\d+$/.test(query)
    ? Object.keys(genes).find(symbol => genes[symbol][0] === query) : undefined;
  const symbol = idSymbol || (symbols.has(original) ? original : undefined) ||
    (approved.length === 1 ? approved[0] : undefined) || (options.length === 1 ? options[0] : undefined);
  if (!symbol) {
    $("profile-query").value = original;
    status.textContent = options.length > 1
      ? "More than one atlas feature matches this spelling. Enter the exact symbol or its HGNC ID."
      : "No match in the approved HGNC catalog or published DevMap views. Check the symbol or try an HGNC ID.";
    return;
  }
  $("gene-title").textContent = symbol;
  document.title = symbol + " | DevMap";
  const [hgnc, name, , entrez] = genes[symbol] || [];
  const identity = $("gene-identity");
  if (name) identity.append(document.createTextNode(name + " · "));
  if (hgnc) link(identity, hgnc, "https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/" + hgnc);
  else identity.append(document.createTextNode("Symbol as reported in a published DevMap view."));
  if (entrez) {
    identity.append(document.createTextNode(" · "));
    link(identity, "NCBI Gene", "https://www.ncbi.nlm.nih.gov/gene/" + entrez);
  }
  if (original !== symbol && location.protocol !== "file:") {
    history.replaceState(null, "", "./gene.html?" + new URLSearchParams({gene:symbol}));
  }
  $("profile-content").hidden = false;

  const records = communities[symbol] || [];
  const datasets = $("profile-datasets");
  if (records.length) {
    const list = add(datasets, "ul");
    for (const [source, community] of records) {
      const [tissue, study, path] = sources[source];
      const row = add(list, "li", tissue + " · " + study + " · ");
      link(row, "Community " + community, "./" + path + "#cluster=" + encodeURIComponent(community));
    }
    add(datasets, "p", "Community membership reflects a shared gene profile. It does not mean expression is restricted to that tissue.");
  } else {
    add(datasets, "p", "No community assignment is indexed for this gene. This does not establish that the gene is absent from a dataset.");
  }

  const annotations = $("profile-annotations");
  const release = releases[symbol];
  if (release?.hgnc || release?.ncc?.length) {
    const list = add(annotations, "ul");
    if (release.hgnc) {
      const row = add(list, "li");
      link(row, "DevMap-CHD", "https://doi.org/10.5281/zenodo.22934496");
      row.append(document.createTextNode(" · Registry membership, not a claim of causality."));
    }
    if (release.ncc?.length) {
      const row = add(list, "li");
      link(row, "DevMap-NCC", "https://doi.org/10.5281/zenodo.24971577");
      row.append(document.createTextNode(" · " + release.ncc.join("; ")));
    }
  } else {
    add(annotations, "p", "No DevMap-CHD or DevMap-NCC membership is indexed.");
  }

  const expression = $("expression-evidence");
  const germline = $("germline");
  const diseaseExpression = $("disease-expression");
  const inCranley = records.some(([source]) => sources[source][2] === "cranley-communities.html");
  if (hgnc === "HGNC:6188") {
    add(expression, "p", "Human embryo in situ studies detected JAG1 in the distal cardiac outflow tract, pulmonary artery, and other major vessels, as well as several noncardiac structures.");
    cite(expression, "Jones, Clement-Jones & Wilson · Journal of Medical Genetics (2000)", "https://pubmed.ncbi.nlm.nih.gov/10978356/");
    add(expression, "p", "Adult reference tissue profiles are available through the Human Protein Atlas. Pediatric reference expression is not yet indexed in DevMap.");
    cite(expression, "Human Protein Atlas · JAG1 tissue expression", "https://www.proteinatlas.org/ENSG00000101384-JAG1/tissue");
    add(germline, "p", "Pathogenic germline variants in JAG1 cause autosomal dominant Alagille syndrome.");
    cite(germline, "GeneReviews · Alagille Syndrome", "https://www.ncbi.nlm.nih.gov/books/NBK1273/");
    add(diseaseExpression, "p", "In breast cancer, tumor JAG1 expression has been associated with bone metastasis; experimental models support a role in the bone microenvironment. This is tumor-expression evidence, not inherited susceptibility.");
    cite(diseaseExpression, "Sethi et al. · Cancer Cell (2011)", "https://pubmed.ncbi.nlm.nih.gov/21295524/");
  } else {
    add(expression, "p", inCranley
      ? "Prenatal heart data are available below. Pediatric and adult expression are not yet indexed for this gene."
      : "No tissue-by-age measurements are indexed for this gene on this page. Missing coverage is not evidence of absent expression.");
    add(germline, "p", "No germline gene–disease evidence has been curated for this profile.");
    add(diseaseExpression, "p", "No disease-associated expression evidence has been curated for this profile.");
  }
  if (inCranley) {
    const block = $("cranley-expression");
    block.hidden = false;
    cite(block, "Cranley et al. · Nature (2026)", "https://doi.org/10.1038/s41586-026-11125-y");
    const button = add(block, "button", "Load detection by niche and PCW");
    button.type = "button";
    button.addEventListener("click", async () => {
      button.disabled = true;
      const note = $("cranley-status");
      note.textContent = "Loading prenatal heart data…";
      try {
        const count = await showCranley(symbol);
        note.textContent = count ? "PCW = postconceptional weeks." : "No scored niche rows were found for this gene.";
        button.textContent = count ? "Detection data loaded" : "No niche rows found";
      } catch {
        note.textContent = "The measurement files could not load. Please try again.";
        button.disabled = false;
      }
    });
  }

  const banks = new Map();
  function unpack(encoded) {
    const bytes = Uint8Array.from(atob(encoded), c => c.charCodeAt(0));
    return new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"))).json();
  }
  function bundle(key) {
    if (!banks.has(key)) {
      const promise = new Promise((resolve, reject) => {
        const script = document.createElement("script");
        script.src = "./assets/cranley-pathway-" + key + ".js?v=1";
        script.onload = resolve;
        script.onerror = reject;
        document.head.append(script);
      }).then(() => {
        const encoded = window.devmapPathwayData[key];
        delete window.devmapPathwayData[key];
        return unpack(encoded);
      }).catch(err => { banks.delete(key); throw err; });
      banks.set(key, promise);
    }
    return banks.get(key);
  }

  async function showCranley(gene) {
    const plot = await bundle("plot");
    const position = plot.findIndex(([symbol]) => symbol === gene);
    if (position < 0) return 0;
    const {grid} = window.cranleyFeatureIndex;
    const ages = [...new Set(grid.map(([age]) => age))].sort((a,b) => a-b);
    const measurements = await Promise.all(ages.map(age => bundle("age-" + age)));
    const rows = [];
    measurements.forEach((bank, i) => {
      for (const [idx, [spots, , encoded]] of Object.entries(bank)) {
        const [age, niche] = grid[idx];
        if (age !== ages[i]) throw new Error("Unexpected stage");
        const data = atob(encoded);
        if (data.length !== 2 * plot.length) throw new Error("Unexpected number of genes");
        const count = data.charCodeAt(position * 2) | (data.charCodeAt(position * 2 + 1) << 8);
        if (count === 65535) continue;
        if (count > spots) throw new Error("Detected count exceeds spot count");
        rows.push({age, niche, count, spots});
      }
    });
    if (!rows.length) return 0;
    rows.sort((a,b) => a.age - b.age || a.niche.localeCompare(b.niche));
    const table = add($("cranley-table"), "table");
    add(table, "caption", gene + " detection in spatial spots");
    const header = add(add(table, "thead"), "tr");
    for (const text of ["Age", "Niche", "Detected / measured", "Detected"]) add(header, "th", text).scope = "col";
    const body = add(table, "tbody");
    for (const {age,niche,count,spots} of rows) {
      const row = add(body, "tr");
      for (const value of [age + " PCW", niche, count + " / " + spots,
        (100 * count / spots).toFixed(1) + "%" + (spots < 10 ? " (fewer than 10 spots)" : "")]) add(row, "td", value);
    }
    return rows.length;
  }
})();
