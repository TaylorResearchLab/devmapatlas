const { chromium }=require('playwright');
const assert=require('node:assert/strict');
(async()=>{
const browser=await chromium.launch({headless:true,executablePath:process.env.CHROMIUM_PATH || undefined,args:['--no-sandbox']});
try{
const page=await browser.newPage({viewport:{width:390,height:844}});
await page.goto(process.env.SOM_URL || 'http://127.0.0.1:8764/cranley-som.html');
await page.locator('#som-view').selectOption('grouped');
await page.getByRole('heading',{name:'Grouped SOM enrichment · G4'}).waitFor();
const host=page.locator('#som-group-enrichment');
await host.getByText('8 pair spots vs 33 comparison spots', {exact:false}).waitFor();
assert(await host.getByText('ELASTIC FIBRE FORMATION',{exact:false}).count()>0);
await page.locator('button[data-node="11"]').click();
await host.getByRole('heading',{name:'Grouped SOM enrichment · G4'}).waitFor();
assert.equal(await page.locator('button[data-node="3"]').getAttribute('aria-pressed'),'true');
await host.getByLabel("Collection").selectOption("devmap-chd");
await host.getByText("DevMap-CHD (2026.09.08)",{exact:true}).waitFor();
await page.locator('button[data-node="6"]').click();
await host.getByRole('heading',{name:'Grouped SOM enrichment · G7'}).waitFor();
await host.getByLabel("Collection").selectOption("canonical");
await host.getByText('5 pair spots vs 35 comparison spots',{exact:false}).waitFor();
await host.getByLabel("Same-direction hits in both comparisons").check();
await host.getByText('16 matching terms',{exact:false}).waitFor();
await page.locator('button[data-node="0"]').click();
await page.locator('#som-enrichment').getByText('13 spots in the selected node vs 45 comparison spots',{exact:false}).waitFor();
assert.equal(await host.isVisible(),false);
assert.equal(await page.locator('#som-view').inputValue(),'grouped');
assert.equal(await page.locator('#som-enrichment-jump a').textContent(),'View archived Reactome results for tile 0');
await page.locator('#som-view').selectOption('original');
assert.equal(await host.isVisible(),false);
assert.equal(await page.locator('#som-enrichment').isVisible(),true);
assert.equal(await page.locator('#som-enrichment-jump a').getAttribute('href'),'#som-enrichment');
console.log('G4 paired clicks, G7 filter, singleton and Original switch OK');
}finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1;});
