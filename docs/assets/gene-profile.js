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
  const {genes, communities} = catalog;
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
  const [hgnc, name, ensembl, entrez] = genes[symbol] || [];
  const identity = $("gene-identity");
  identity.textContent = name || "Symbol as reported in a published DevMap view.";
  const identifiers = $("gene-identifiers");
  const functional = $("function-links");
  if (hgnc) link(identifiers, hgnc, "https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/" + hgnc);
  if (ensembl) link(identifiers, "Ensembl", "https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=" + encodeURIComponent(ensembl));
  if (ensembl && hgnc) link(identifiers, "GENCODE · UCSC", "https://genome.ucsc.edu/cgi-bin/hgTracks?" +
    new URLSearchParams({db:"hg38",knownGene:"pack",singleSearch:"knownCanonical",position:symbol}));
  if (entrez) link(identifiers, "NCBI Gene", "https://www.ncbi.nlm.nih.gov/gene/" + entrez);
  if (hgnc === "HGNC:6188") {
    link(identifiers, "OMIM:601920", "https://omim.org/entry/601920");
    link(functional, "Reactome · JAG1", "https://www.reactome.org/content/detail/R-HSA-157098");
    link(functional, "STRING · JAG1", "https://string-db.org/network/9606.ENSP00000254958");
    link(functional, "ClinGen · JAG1", "https://search.clinicalgenome.org/kb/genes/JAG1");
  }
  if (original !== symbol && location.protocol !== "file:") {
    history.replaceState(null, "", "./gene.html?" + new URLSearchParams({gene:symbol}));
  }
  $("profile-content").hidden = false;
  $("profile-context").hidden = false;


  const atlasViews = [
    ["cranley", "Cranley et al. 2026", "Developing heart"],
    ["lazar", "Lázár & Mauron et al. 2025", "Developing heart"],
    ["leshem", "Leshem et al. 2026", "Outflow tract and valves"],
    ["gopee-face", "Gopee et al. 2024", "Prenatal face skin"],
    ["gopee-abdomen", "Gopee et al. 2024", "Prenatal abdomen skin"],
    ["zhang", "Zhang et al. 2024", "Embryonic limb skin"]
  ];
  const overview = new Map();

  // Preserve each dataset's coverage and let one selected cell expand to its indexed niches.
  const stages = ["4","5","5w6d","6w2d","7","8w1d","10","12","13","16"];
  const coverage = {
    cranley:["4","5","7","13","16"], lazar:["7"], leshem:["12"],
    "gopee-face":["10"], "gopee-abdomen":["10"], zhang:["5w6d","6w2d","7","8w1d"]
  };
  const studyNames = {cranley:"Cranley",lazar:"Lázár & Mauron",leshem:"Leshem",
    "gopee-face":"Gopee","gopee-abdomen":"Gopee",zhang:"Zhang"};
  const displayStage = stage => {
    const match = /^(\d+)w([0-6])d$/.exec(stage);
    return match ? (Number(match[1])+Number(match[2])/7).toFixed(2) : stage;
  };
  const stageLabel = stage => displayStage(stage)+" PCW";
  function stageKey(row) {
    const age = row.age.trim().replace(/\s*PCW$/i,"");
    const limb = {"5.6":"5w6d","6.2":"6w2d","7.0":"7","7w0d":"7","8.1":"8w1d"};
    return limb[age] ?? age;
  }
  function pct(value) {
    if (value > 0 && value < .001) return "<0.1%";
    return (100*value).toFixed(1).replace(/\.0$/,"") + "%";
  }
  function renderOverview() {
    const host = $("gene-atlas-overview");
    host.replaceChildren();
    add(host,"h2","Detection across DevMap");
    add(host,"p","Each cell shows the median share of spots detecting "+symbol+" across indexed groups for one dataset and age.");
    const help = add(host,"p");
    add(help,"strong","Select a cell, then look below the table for niche counts and links.");
    const scroller = add(host,"div");
    scroller.className = "profile-scroll globe-scroll";
    scroller.tabIndex = 0;
    scroller.setAttribute("role","region");
    scroller.setAttribute("aria-label","Scrollable atlas detection heatmap");
    const table = add(scroller,"table");
    table.className = "gene-detection-grid";
    add(table,"colgroup").span = 1;
    add(table,"colgroup").span = stages.length;
    const thead = add(table,"thead");
    const units = add(thead,"tr");
    const tissueHeader = add(units,"th","Tissue / atlas");
    tissueHeader.scope = "col";
    tissueHeader.rowSpan = 2;
    const ageHeader = add(units,"th","PCW");
    ageHeader.scope = "colgroup";
    ageHeader.colSpan = stages.length;
    const head = add(thead,"tr");
    for (const stage of stages) add(head,"th",displayStage(stage)).scope = "col";
    const body = add(table,"tbody");
    const legend = add(host,"p","PCW = postconceptional weeks. Ages recorded in weeks and days are rounded to two decimal places in the table. A spot counts as detected when it has a nonzero count for this gene. Darker = higher detection; 0% is a measured median. † = some spots detected despite a zero median. — = age not represented; other labels describe missing data.");
    legend.className = "overview-note";
    const focus = add(host,"div");
    focus.className = "overview-detail";
    focus.id = "atlas-age-detail";
    focus.setAttribute("aria-label","Selected age and atlas");
    function renderDetail(key, stage, rows, control) {
      for (const item of table.querySelectorAll("button")) item.setAttribute("aria-pressed",String(item === control));
      focus.replaceChildren();
      const heading = add(focus,"h3",stageLabel(stage)+" · "+studyNames[key]);
      heading.tabIndex = -1;
      add(focus,"p",methodologies[key]);
      const sorted = rows.slice().sort((a,b) =>
        (b.count/b.spots)-(a.count/a.spots) || b.spots-a.spots || a.niche.localeCompare(b.niche));
      const highest = sorted[0];
      const destination = add(focus,"p");
      destination.className = "overview-destination";
      link(destination,"Open "+studyNames[key]+": "+highest.niche,atlasLink(key,highest));
      const first = add(focus,"ul");
      for (const row of sorted.slice(0,6)) renderNiche(first,key,row);
      if (sorted.length > 6) {
        const more = add(focus,"details");
        add(more,"summary","Show "+(sorted.length-6)+" more groups");
        const rest = add(more,"ul");
        for (const row of sorted.slice(6)) renderNiche(rest,key,row);
      }
      heading.focus({preventScroll:true});
      heading.scrollIntoView({block:"nearest"});
    }
    for (const [key,,tissue] of atlasViews) {
      const row = add(body,"tr");
      const title = add(row,"th",tissue);
      title.scope = "row";
      add(title,"small",studyNames[key]);
      const result = overview.get(key);
      for (const stage of stages) {
        const cell = add(row,"td");
        const rows = (result?.rows || []).filter(r => stageKey(r) === stage);
        if (!rows.length) {
          const label = !coverage[key].includes(stage) ? "—" :
            result?.state === "unmatched" ? "No match" :
            result?.state === "error" ? "Load error" :
            result?.state === "loading" ? "Loading" : "Not indexed";
          cell.textContent = label;
          cell.className = "overview-na";
          if (label === "—") cell.setAttribute("aria-label","Age not represented");
          if (label === "No match") cell.title = "No matching feature in this dataset export";
          continue;
        }
        const rates = rows.map(r => r.count/r.spots).sort((a,b)=>a-b);
        const m = (rates[Math.floor((rates.length-1)/2)] + rates[Math.floor(rates.length/2)]) / 2;
        const mixed = m === 0 && rates.at(-1) > 0;
        const button = add(cell,"button",pct(m)+(mixed?"†":""));
        button.type = "button";
        button.setAttribute("aria-pressed","false");
        button.setAttribute("aria-controls","atlas-age-detail");
        button.setAttribute("aria-label",tissue+", "+studyNames[key]+", "+stageLabel(stage)+
          ": "+pct(m)+" median detection, "+rows.length+" measured groups"+
          (mixed?", some detection despite zero median":""));
        button.style.backgroundColor = m === 0 ? "#e9eeed" :
          "hsl(175 44% "+(92-65*m).toFixed(1)+"%)";
        button.style.color = m > .64 ? "white" : "#182d3b";
        button.title = rows.length+" indexed groups · range "+pct(rates[0])+"–"+pct(rates.at(-1));
        button.addEventListener("click",() => renderDetail(key,stage,rows,button));
      }
    }
  }

  const atlasStatus = new Map();
  const atlasPanels = new Map();
  for (const [key, study, tissue] of atlasViews) {
    const row = add($("atlas-coverage"), "tr");
    const title = add(row, "th");
    title.scope = "row";
    link(title, study, "./" + key + ".html");
    add(title, "small", tissue);
    const cell = add(row, "td");
    atlasStatus.set(key, add(cell, "p", key === "lazar" || (!ensembl && key !== "cranley")
      ? "Gene-by-niche detection not yet indexed" : "Checking coverage…"));
    if (key !== "lazar") {
      const panel = add(cell, "div");
      panel.hidden = true;
      panel.className = "atlas-panel";
      atlasPanels.set(key, panel);
    }
  }

  const mapDetails = $("gene-section-details");
  const mapHost = $("gene-tissue-expression");
  mapDetails.addEventListener("toggle", async () => {
    if (!mapDetails.open || mapDetails.dataset.loaded) return;
    mapDetails.dataset.loaded = "true";
    const rendered = await window.renderDevMapTissueExpression?.(mapHost,symbol);
    if (!rendered && mapHost.hidden) {
      mapHost.hidden = false;
      add(mapHost,"p","No standalone section maps are indexed for this gene. Use the atlas and niche links above to inspect indexed measurements.");
    }
  });
  const annotations = $("profile-annotations");
  const release = releases[symbol];
  if (release?.hgnc || release?.ncc?.length) {
    add(annotations, "h2", "DevMap memberships");
    const list = add(annotations, "ul");
    if (release.hgnc) {
      const row = add(list, "li");
      link(row, "DevMap-CHD", "https://doi.org/10.5281/zenodo.22934496");
      row.append(document.createTextNode(" · Registry membership."));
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
  if (hgnc === "HGNC:6188") {
    add($("gene-summary"), "p", "JAG1 encodes Jagged-1, a ligand that activates Notch signaling in neighboring cells. This signaling helps coordinate cell fate during development.");
    cite($("gene-summary"), "NCBI Gene · curated RefSeq summary", "https://www.ncbi.nlm.nih.gov/gene/182");
    add(expression, "p", "Human embryo in situ studies detected JAG1 in the distal cardiac outflow tract, pulmonary artery, and other major vessels, as well as several noncardiac structures.");
    cite(expression, "Jones, Clement-Jones & Wilson · Journal of Medical Genetics (2000)", "https://pubmed.ncbi.nlm.nih.gov/10978356/");
    add(expression, "p", "Adult reference tissue profiles are available through the Human Protein Atlas. Pediatric reference expression is not yet indexed in DevMap.");
    cite(expression, "Human Protein Atlas · JAG1 tissue expression", "https://www.proteinatlas.org/ENSG00000101384-JAG1/tissue");
    add(germline, "p", "Pathogenic germline variants in JAG1 cause autosomal dominant Alagille syndrome.");
    cite(germline, "GeneReviews · Alagille Syndrome", "https://www.ncbi.nlm.nih.gov/books/NBK1273/");
    add(diseaseExpression, "p", "In breast cancer, tumor JAG1 expression has been associated with bone metastasis; experimental models support a role in the bone microenvironment. This is tumor-expression evidence, not inherited susceptibility.");
    cite(diseaseExpression, "Sethi et al. · Cancer Cell (2011)", "https://pubmed.ncbi.nlm.nih.gov/21295524/");
  } else if (hgnc === "HGNC:3327") {
    add($("gene-summary"), "p", "ELN encodes elastin, an extracellular matrix protein that gives elastic fibers their ability to stretch and recoil. These fibers help vessels, skin and other tissues withstand repeated mechanical strain.");
    cite($("gene-summary"), "NCBI Gene · curated RefSeq summary", "https://www.ncbi.nlm.nih.gov/gene/2006");
    link(identifiers, "OMIM:130160", "https://omim.org/entry/130160");
    add(expression, "p", "Prenatal detection is shown by atlas and section. Pediatric expression is not yet indexed.");
    cite(expression, "Human Protein Atlas · ELN tissue expression", "https://www.proteinatlas.org/ENSG00000049540-ELN/tissue");
    add(germline, "p", "Pathogenic variants in ELN are associated with supravalvular aortic stenosis and autosomal dominant cutis laxa.");
    cite(germline, "NCBI Gene · ELN", "https://www.ncbi.nlm.nih.gov/gene/2006");
    add(diseaseExpression, "p", "No disease-associated expression evidence has been curated for this profile.");
  } else if (hgnc === "HGNC:4504") {
    add($("gene-summary"), "p", "LGR5 is a receptor for R-spondins that modulate Wnt signaling. It helps maintain adult intestinal stem cells. The current DevMap panels show heart and skin sections, not an intestinal atlas.");
    cite($("gene-summary"), "NCBI Gene · curated RefSeq summary", "https://www.ncbi.nlm.nih.gov/gene/8549");
    link(identifiers, "OMIM:606667", "https://omim.org/entry/606667");
    add(expression, "p", "Prenatal detection is shown by atlas and section. Pediatric expression is not yet indexed.");
    add(expression, "p", "External human colon data, not yet integrated: LGR5 RNA was diffuse at 10 PCW and localized to the crypt base at later stages.");
    cite(expression, "Fawkner-Corbett et al. · colon tissue images (Fig. 3G)", "https://pmc.ncbi.nlm.nih.gov/articles/PMC7864098/#fig3");
    add(germline, "p", "No germline gene–disease evidence has been curated for this profile.");
    add(diseaseExpression, "p", "No disease-associated expression evidence has been curated for this profile.");
  } else {
    add($("gene-summary"), "p", "No functional summary has been curated for this gene in DevMap.");
    add(expression, "p", "Pediatric and adult expression are not yet indexed for this gene. See Where in DevMap? for atlas measurements.");
    add(germline, "p", "No germline gene–disease evidence has been curated for this profile.");
    add(diseaseExpression, "p", "No disease-associated expression evidence has been curated for this profile.");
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

  const methodologies = {
    cranley: "Author-assigned Visium niches. Coverage is limited to the existing Cranley detection export.",
    leshem: "Author-assigned spatial annotations, section D1 only. These are not anatomical niche labels.",
    "gopee-face": "Gopee microenvironments, one specimen. Counts use spots where the leading author weight was more than 1.25 times the next highest.",
    "gopee-abdomen": "Gopee microenvironments, one specimen. Counts use spots where the leading author weight was more than 1.25 times the next highest.",
    zhang: "Limb skin only. Gopee microenvironments projected onto Zhang sections, not native Zhang niche labels. Counts use spots where the leading weight was more than 1.25 times the next highest."
  };
  const indexed = atlasViews.filter(([key]) => key === "cranley" || (key !== "lazar" && ensembl));
  indexed.forEach(([key]) => overview.set(key,{state:"loading"}));
  renderOverview();
  await Promise.all(indexed
    .map(async ([key, study, tissue]) => {
      const note = atlasStatus.get(key);
      try {
        const rows = key === "cranley" ? await cranleyRows(symbol) : await annotationRows(key, ensembl);
        overview.set(key, rows === null ? {state:"unmatched"} : {state:"ready",rows});
        if (rows === null) {
          note.textContent = "Not assayed in the indexed sections (no matching Ensembl feature)";
        } else if (rows.length) {
          const detected = rows.filter(row => row.count > 0).length;
          note.textContent = detected
            ? "Detected in " + detected + " of " + rows.length + " indexed groups"
            : "Measured but not detected in " + rows.length + " indexed groups";
          renderAtlas(key, rows);
        } else {
          note.textContent = "Gene-by-niche detection not yet indexed for this gene";
        }
      } catch {
        overview.set(key,{state:"error"});
        note.textContent = "Measurements couldn’t load. Reload this page to try again.";
      }
    }));
  renderOverview();

  async function annotationRows(key, id) {
    await new Promise((resolve, reject) => {
      const s = document.createElement("script");
      s.src = "./assets/location-detection-" + key + ".js";
      s.onload = resolve;
      s.onerror = reject;
      document.head.append(s);
    });
    const encoded = window.devmapLocationData[key];
    delete window.devmapLocationData[key];
    const {features, groups} = await unpack(encoded);
    const index = features.indexOf(id);
    if (index < 0) return null;
    const rows = [];
    for (const [age, screen, niche, values] of groups) {
      const data = atob(values);
      if (data.length !== features.length * 4) throw new Error("Invalid location counts");
      const offset = index * 4, u16 = i => data.charCodeAt(i) | data.charCodeAt(i+1) << 8;
      const count = u16(offset), spots = u16(offset+2);
      if (count > spots) throw new Error("Invalid location count");
      if (spots) rows.push({age, screen, niche, count, spots});
    }
    return rows;
  }

  async function cranleyRows(gene) {
    const plot = await bundle("plot");
    const position = plot.findIndex(([symbol]) => symbol === gene);
    if (position < 0) return [];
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
        if (count > spots || spots < 1) throw new Error("Invalid detection count");
        rows.push({age:age+" PCW", screen:age+" PCW", niche, count, spots});
      }
    });
    return rows.sort((a,b) => parseInt(a.age,10) - parseInt(b.age,10) || a.niche.localeCompare(b.niche));
  }

  function renderAtlas(key, rows) {
    const host = atlasPanels.get(key);
    host.hidden = false;
    const overview = rows.filter(row => row.count > 0 && row.spots >= 10)
      .sort((a,b) => b.count / b.spots - a.count / a.spots || b.spots - a.spots).slice(0, 3);
    if (overview.length) {
      const list = add(host, "ul");
      for (const row of overview) renderNiche(list, key, row);
    }
    const details = add(host, "details");
    add(details, "summary", "All measured groups (" + rows.length + ")");
    details.open = !overview.length;
    add(details, "p", methodologies[key]);
    const all = add(details, "ul");
    for (const row of rows) renderNiche(all, key, row);
  }

  function atlasLink(key,{screen,niche}) {
    return "./"+key+".html#"+new URLSearchParams({age:screen,niche,gene:symbol});
  }
  function renderNiche(list, key, {age,screen,niche,count,spots}) {
    const row = add(list, "li");
    link(row, niche, atlasLink(key,{screen,niche}));
    add(row, "small", age + " · " + count + "/" + spots + " spots (" + (100*count/spots).toFixed(1) + "%)" +
      (count === 0 ? " · Not detected" : "") + (spots < 10 ? " · Fewer than 10 spots" : ""));
  }
})();
