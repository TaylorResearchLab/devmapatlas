const assert = require('node:assert/strict');
const { chromium } = require('playwright');
(async () => {
  const browser = await chromium.launch({executablePath: process.env.DEVMAP_CHROMIUM,args:['--no-sandbox']});
  try {
    const page = await browser.newPage({viewport:{width:390,height:844}});
    const errors = [];
    page.on('pageerror', e => errors.push(e.message));
    await page.goto(new URL('index.html', process.argv[2]).href);
    await page.getByRole('link',{name:'Explore Features',exact:true}).click();
    await page.getByRole('heading',{name:'Epithelial to mesenchymal transition',exact:true}).waitFor();
    await page.getByRole('button',{name:'Great vessel, 4 PCW: 1.75 fold enrichment'}).click();
    assert.match(await page.locator('#feature-detail').innerText(),/57 of 141.*0\.000250/s);
    await page.getByLabel('Process or keyword').fill('cohesin');
    await page.getByLabel('Process or keyword').press('Enter');
    await page.getByRole('heading',{name:'Sister chromatid cohesion',exact:true}).waitFor();
    await page.getByRole('button',{name:'LN, 16 PCW: 1.72 fold enrichment'}).click();
    assert.match(await page.locator('#feature-detail').innerText(),/28 of 54/);
    assert(!await page.getByRole('columnheader',{name:'Across ages'}).count());
    assert(await page.locator('#heatmap td.unreported').count());
    assert(await page.locator('#heatmap td.unscored').count());
    assert(await page.locator('#heatmap td.absent').count());
    assert.equal(await page.locator('aside.citation a').count(),1);
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth),390);
    await page.getByLabel('Process or keyword').fill('xyzzq-none');
    await page.getByRole('button',{name:'Search',exact:true}).click();
    assert.match(await page.getByRole('status').innerText(),/No matching process/);
    assert(await page.locator('#results').isHidden());
    await page.getByRole('button',{name:'EMT',exact:true}).click();
    await page.getByRole('heading',{name:'Epithelial to mesenchymal transition',exact:true}).waitFor();
    assert.deepEqual(errors, []);
    console.log('FEATURE_EXPLORER_PASS');
  } finally { await browser.close(); }
})().catch(e=>{ console.error(e); process.exitCode=1; });
