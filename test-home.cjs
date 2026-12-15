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
    assert.match(await jag.locator("#gene-identity").innerText(),/HGNC:6188/);
    assert.match(await jag.locator("#germline").innerText(),/Alagille syndrome/);
    assert.match(await jag.locator("#profile-datasets").innerText(),/Cranley/);
    await jag.getByRole("button",{name:"Load detection by niche and PCW"}).click();
    await jag.getByRole("table",{name:"JAG1 detection in spatial spots"}).waitFor();
    const ages = await jag.locator("#cranley-table tbody td:first-child").allTextContents();
    assert.deepEqual([...new Set(ages)],["4 PCW","5 PCW","7 PCW","13 PCW","16 PCW"]);
    assert.equal(await jag.locator("#cranley-table tbody tr").count()>20,true);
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
