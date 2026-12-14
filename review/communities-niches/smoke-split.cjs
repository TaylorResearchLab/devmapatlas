const {chromium}=require('playwright'), path=require('node:path'), {pathToFileURL}=require('node:url'), assert=require('node:assert/strict');
(async()=>{const browser=await chromium.launch({executablePath:process.env.DEVMAP_CHROMIUM,args:['--no-sandbox']});
try{
 const pg=await browser.newPage({viewport:{width:390,height:844}}), errs=[];
 pg.on("pageerror",e=>errs.push(e.message));
 const url=pathToFileURL(path.resolve(process.argv[2],"index.html")).href;
 await pg.goto(url);await pg.getByRole("link",{name:"Communities",exact:true}).click();await pg.getByRole("heading",{name:"Gene communities",exact:true}).waitFor();
 await pg.getByRole("link",{name:/Cranley/}).click();
 await pg.getByRole("img",{name:/C3 highlighted/}).waitFor();
 await pg.getByLabel("Filter member genes").fill("ELN");assert.match(await pg.locator("#genes").innerText(),/ELN/);
 await pg.getByLabel("Community",{exact:true}).selectOption("6");
 assert.match(await pg.getByRole("img").getAttribute('aria-label'),/C6 highlighted/);
 await pg.getByRole("link",{name:"Datasets",exact:true}).click();
 await pg.getByRole('heading',{name:'Datasets',exact:true}).waitFor();
 await pg.getByRole("link",{name:'Skin',exact:true}).click();
 await pg.getByRole("link",{name:/Gopee.*Face/}).click();await pg.getByLabel("Niche",{exact:true}).selectOption("Early neurovascular (ME01)");
 await pg.getByLabel("Gene-set collection").selectOption("devmap.ncc");
 assert.match(await pg.locator("#view").innerText(),/migration[_ ]systems/i);
 assert.equal(await pg.locator('a[href^="https:"]').count(),1);
 if(process.argv[3]==='public'){
  await pg.getByRole("heading",{name:"Section summary"}).waitFor();
  const payload=JSON.parse(await pg.locator('#dataset').textContent());
  assert.ok(payload.resultsOnly);
  assert.ok(Object.values(payload.sections).every(s=>!s.points&&!s.bulk&&s.nSpots>0));
  assert.equal(await pg.locator('canvas').count(),0);
 }
 assert.equal(await pg.evaluate(()=>document.documentElement.scrollWidth <= innerWidth),true);
 assert.deepEqual(errs,[]);console.log("PASS: separate Communities and Datasets, C3 ELN and cluster switch, face ME01 NCC, one citation, 390px");
}finally{await browser.close()}})().catch(e=>{console.error(e);process.exit(1)});
