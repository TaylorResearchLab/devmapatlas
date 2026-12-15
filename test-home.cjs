const assert = require("node:assert/strict");
const {pathToFileURL} = require("node:url");
const {resolve} = require("node:path");
const {chromium} = require("playwright");

(async () => {
  const browser = await chromium.launch(process.env.CHROMIUM_BIN ?
    {executablePath:process.env.CHROMIUM_BIN,args:["--no-sandbox"]} : {});
  try {
    const page = await browser.newPage({viewport:{width:1360,height:900},offline:true});
    const errors = [];
    page.context().on("weberror", e => errors.push(String(e.error())));
    await page.goto(pathToFileURL(resolve("docs/index.html")).href);
    assert.equal(await page.locator("#answer").count(),0);
    assert.equal(await page.getByRole("heading",{name:"Explore the roles genes play in human development"}).count(),1);

    async function newPage(action, heading) {
      const [child] = await Promise.all([page.waitForEvent("popup"),action()]);
      await child.getByRole("heading",{name:heading,exact:true}).waitFor();
      assert.notEqual(child.url(),page.url());
      assert.equal(await child.evaluate(() => window.opener === null),true);
      return child;
    }
    async function search(text, heading, useEnter=false) {
      await page.locator("#gene").fill(text);
      return newPage(() => useEnter ? page.locator("#gene").press("Enter") :
        page.getByRole("button",{name:"Search",exact:true}).click(), heading);
    }

    const jag = await search("JAG1","JAG1",true);
    assert.match(await jag.locator("#gene-identifiers").innerText(),/HGNC:6188/);
    assert.match(await jag.locator("#gene-identifiers").innerText(),/OMIM:601920/);
    assert.match(await jag.locator("#germline").innerText(),/Alagille syndrome/);
    assert.equal(await jag.locator("#atlas-coverage > tr").count(),6);
    const map = jag.getByRole("img",{name:/JAG1 spatial expression map/});
    await map.waitFor();
    assert.match(await map.getAttribute("alt"), /4 PCW/);
    await jag.getByRole("combobox",{name:"Tissue expression section"}).selectOption("HCAHeartST11605167");
    assert.match(await jag.locator("#gene-tissue-expression figcaption").innerText(),/510 of 692/);
    await jag.getByText("Detected in 86 of 86 indexed groups", {exact:true}).waitFor();
    for (const [study, tissue, niche, value] of [
      ["Leshem", "Outflow tract and valves", "Mesenchymal_clust9", "284/438"],
      ["Gopee", "Prenatal face skin", "Epidermal", "17/32"],
      ["Gopee", "Prenatal abdomen skin", "Epidermal", "23/67"],
      ["Zhang", "Embryonic limb skin", "Early neurovascular", "27/132"]
    ]) {
      const row = jag.locator("#atlas-coverage > tr").filter({hasText:study}).filter({hasText:tissue});
      await row.locator("li").filter({hasText:niche}).filter({hasText:value}).first().waitFor();
    }
    const cranley = jag.locator("#atlas-coverage > tr").filter({hasText:"Cranley"});
    await cranley.getByText("All measured groups (86)", {exact:true}).click();
    const all = cranley.locator("details");
    assert.match(await all.innerText(),/4 PCW/);
    assert.match(await all.innerText(),/16 PCW/);
    const niche = all.getByRole("link",{name:"Great vessel",exact:true}).first();
    const href = await niche.getAttribute("href");
    assert.match(href,/cranley.html#age=4\+PCW&niche=Great\+vessel&gene=JAG1/);
    await niche.click();
    assert.equal(await jag.getByRole("combobox",{name:"Niche",exact:true}).inputValue(),"Great vessel");
    assert.match(jag.url(),/gene=JAG1/);
    await jag.getByRole("img",{name:/JAG1 spatial expression map/}).waitFor();
    assert.match(await jag.locator(".tissue-expression-panel figcaption").innerText(),/entire plotted section/);
    await jag.close();

    const hgnc = await search("hgnc:6188","JAG1");
    await hgnc.close();
    const xist = await search("XIST","XIST");
    assert.match(await xist.locator("#gene-identity").innerText(),/HGNC:12810/);
    assert.match(await xist.locator("#profile-annotations").innerText(),/No DevMap-CHD or DevMap-NCC membership/);
    await xist.close();
    const noMatch = await search("<unknown>","Find a gene");
    await noMatch.getByText("No match in the approved HGNC catalog", {exact:false}).waitFor();
    assert.equal(await noMatch.locator("#profile-content").isVisible(),false);
    await noMatch.close();
    const sox = await newPage(() => page.locator(".examples").getByRole("link",{name:"SOX10"}).click(),"SOX10");
    assert.match(await sox.locator("#profile-annotations").innerText(),/DevMap-NCC/);
    await sox.close();
    const firstModuleGene = page.locator("#module-members a").first();
    const member = await newPage(() => firstModuleGene.click(),await firstModuleGene.innerText());
    await member.close();

    await page.setViewportSize({width:390,height:844});
    assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth),390);
    const mobile = await search("JAG1","JAG1");
    assert.equal(await mobile.evaluate(()=>document.documentElement.scrollWidth),390);
    assert.deepEqual(errors,[]);
    console.log("DEVMAP_GENE_PROFILES_PASS: new tabs, symbols and HGNC IDs, non-release genes, annotation links, all Cranley stages, mobile, unknown terms");
  } finally { await browser.close(); }
})().catch(e=>{console.error(e);process.exitCode=1});
