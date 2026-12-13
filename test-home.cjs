const assert=require("node:assert/strict"),fs=require("node:fs");
const {pathToFileURL}=require("node:url"),{resolve}=require("node:path");
const {chromium}=require("playwright");
(async()=>{
 const b=await chromium.launch(process.env.CHROMIUM_BIN?{executablePath:process.env.CHROMIUM_BIN,args:["--no-sandbox"]}:{});
 try{
   const p=await b.newPage({viewport:{width:1360,height:900},offline:true});const errors=[];
   p.on("pageerror",e=>errors.push(String(e)));
   await p.goto(pathToFileURL(resolve("docs/index.html")).href);
   assert.ok(await p.getByRole("img",{name:"DevMap logo"}).evaluate(e=>e.complete&&e.naturalWidth===1254));
   await p.getByRole("button",{name:"JAG1"}).click();
   assert.match(await p.locator("#answer").innerText(),/JAG1.*HGNC:6188/);
   assert.ok(await p.locator("#answer").getByRole("link",{name:"DevMap-CHD"}).isVisible());
   await p.getByRole("button",{name:"SOX10"}).click();
   assert.match(await p.locator("#answer").innerText(),/DevMap-NCC/i);
   await p.locator("#gene").fill("hgnc:6188");await p.getByRole("button",{name:"Search",exact:true}).click();
   assert.match(await p.locator("#answer").innerText(),/JAG1/);
   await p.locator("#gene").fill("<unknown>");await p.getByRole("button",{name:"Search",exact:true}).click();
   assert.match(await p.locator("#answer").innerText(),/No exact match/);
   if(process.env.SCREENSHOT)await p.screenshot({path:process.env.SCREENSHOT,fullPage:true});
   await p.setViewportSize({width:390,height:844});
   assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth),390);
   assert.equal(await p.locator('#resources a[href="https://doi.org/10.5281/zenodo.24971577"]').count(),1);
   assert.equal(await p.locator("#function-module option").count(),8);
   for(const [name,target] of [["Explore communities","#communities"],["Explore cell types","#cell-types"],["Explore functions","#functions"]]){
     await p.getByRole("link",{name,exact:true}).click();
     assert.ok(new URL(p.url()).hash===target);
   }
   await p.locator("#function-module").selectOption("CARDIAC NCC");
   const first=p.locator("#module-members button").first(), gene=(await first.innerText()).trim();
   await first.click();
   assert.ok((await p.locator("#answer strong").innerText()).startsWith(gene));
   assert.equal(await p.locator("#gene").evaluate(el=>el===document.activeElement),true);
   assert.deepEqual(errors,[]);
   console.log("DEVMAP_HOME_BROWSER_PASS desktop and mobile; local logo and release search");
 }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
