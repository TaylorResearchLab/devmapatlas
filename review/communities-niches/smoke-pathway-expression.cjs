const vm=require('node:vm'), fs=require('node:fs'),assert=require('node:assert/strict');
const dir=require('node:path').resolve(__dirname,'../../docs');
class El {
 getContext(){return Object.fromEntries(['beginPath','clearRect','moveTo','arc','fill','closePath'].map(k=>[k,()=>{}]));}
 removeAttribute(k){delete this.attrs[k];}
 focus(){}
 select(){}
 constructor(tag){this.tag=tag;this.children=[];this.attrs={};this.events={};this.style={};this.classes=[];this.textContent='';this.classList={add:c=>this.classes.push(c)};}
 append(e){this.children.push(e);if(e.tag==='script'){vm.runInContext(fs.readFileSync(dir+'/'+e.src.split('?')[0],'utf8'),ctx);e.onload();}}
 replaceChildren(){this.children=[];}
 setAttribute(k,v){this.attrs[k]=v;}
 addEventListener(k,v){this.events[k]=v;}
 get full(){return this.textContent+' '+this.children.map(e=>e.full).join(' ');}
}
const ids=Object.fromEntries(['search-status','feature-search','feature-query','match-picker','feature-term','results','heatmap','feature-detail','heat-title','expression-position','pin-pathway','expression-pins','pathway-map','expression-status','expression-scores','expression-genes','expression-overview','expression-overview-results','feature-by-niche','feature-by-community','feature-niche-view','feature-community-view','feature-community-results','feature-community-status','copy-feature-link','feature-link-status','feature-link-fallback','feature-link-url'].map(x=>[x,new El('div')]));
const events={};
const location=new URL('https://devmapatlas.org/features.html');
let clipboard=null, blocked=false;
const ctx=vm.createContext({window:{addEventListener:(k,v)=>events[k]=v},
 document:{getElementById:k=>ids[k],createElement:t=>new El(t),querySelectorAll:()=>[],head:new El('head')},
 Blob,Response,DecompressionStream,atob,URLSearchParams,location,
 history:{replaceState(_a,_b,url){location.href=new URL(url,location).href;}},
 navigator:{clipboard:{async writeText(v){if(blocked)throw Error('Clipboard blocked');clipboard=v;}}},
 fetch:async path=>({ok:true,text:async()=>fs.readFileSync(dir+'/'+path,'utf8')}),
 DOMParser:class{parseFromString(s){return {getElementById:id=>({textContent:s.match(new RegExp('<script[^>]*id="'+id+'"[^>]*>(.*?)</script>','s'))[1]})};}}
});
vm.runInContext(fs.readFileSync(dir+'/assets/cranley-feature-results.js','utf8'),ctx);
vm.runInContext(fs.readFileSync(dir+'/assets/pathway-expression.js','utf8'),ctx);
ids['feature-query'].defaultValue=ids['feature-query'].value='EMT';
vm.runInContext(fs.readFileSync(dir+'/assets/features.js','utf8'),ctx);
const buttons=()=>ids.heatmap.children[1]?.children.flatMap(x=>x.children.flatMap(td=>td.children))??[];
(async()=>{
 for(let i=0;!buttons().length&&i<100;i++)await new Promise(r=>setTimeout(r,20));
 const awaitUntil=async f=>{for(let i=0;!f()&&i<120;i++)await new Promise(r=>setTimeout(r,20));assert(f());};
 await awaitUntil(()=>ids['expression-status'].full.includes('164 spots'));
 assert.match(ids['expression-scores'].full,/Epithelial to mesenchymal transition +\d+ \/ \d+ +\d+\.\d/);
 assert.match(ids['pathway-map'].attrs['aria-label'],/detected genes highlighted across 1 selected pathways/);
 ids['pin-pathway'].onclick();
 assert.equal(ids['expression-pins'].children.length,1);
 assert.equal(ids['heat-title'].textContent,'Epithelial to mesenchymal transition');
 const emt=buttons().find(x=>x.attrs['aria-label']==='Great vessel, 4 PCW: 1.75 fold enrichment, significant');
 assert(emt,buttons().length);emt.events.click();
 assert.match(ids['feature-detail'].full,/57 of 141 eligible genes.*0\.00024957/);
 assert(buttons().some(x=>!x.classes.includes('significant')));
 ids['feature-query'].value='cohesin';ids['feature-search'].events.submit({preventDefault(){}});
 for(let i=0;!buttons().length&&i<100;i++)await new Promise(r=>setTimeout(r,20));
 await awaitUntil(()=>ids['expression-scores'].full.includes('Sister chromatid cohesion'));
 assert.match(ids['expression-scores'].full,/Sister chromatid cohesion.*Epithelial to mesenchymal transition/);
 assert.match(ids['pathway-map'].attrs['aria-label'],/across 2 selected pathways/);
 ids['expression-overview'].open=true;ids['expression-overview'].ontoggle();
 await awaitUntil(()=>ids['expression-overview-results'].full.includes('Sorted by the active pathway'));
 const ov=ids['expression-overview-results'].children[1].children[0].children[1];
 assert.equal(ov.children.length,86);
 assert.equal(ids['heat-title'].textContent,'Sister chromatid cohesion');
 const coch=buttons().find(x=>x.attrs['aria-label']==='LN, 16 PCW: 1.72 fold enrichment, significant');
 assert(coch);coch.events.click();
 assert.match(ids['feature-detail'].full,/28 of 54/);
 await awaitUntil(()=>ids['expression-status'].full.includes('LN, 16 PCW'));
 const zero=buttons().find(x=>x.textContent==='0.00×');assert(zero);zero.events.click();
 assert.match(ids['feature-detail'].full,/0 of .*not significant/);
 assert.equal(ctx.window.cranleyFeatureIndex.tested,343344);
 assert.equal(ctx.window.cranleyFeatureIndex.terms.GOBP_SISTER_CHROMATID_COHESION>=0,true);
 const fragment=new URLSearchParams(location.hash.slice(1));
 assert.equal(fragment.get('term'),'GOBP_SISTER_CHROMATID_COHESION');
 assert.equal(fragment.get('view'),'niche');
 assert.ok(fragment.get('age'));
 assert.ok(fragment.get('niche'));
 location.hash=new URLSearchParams({term:'GOBP_SISTER_CHROMATID_COHESION',view:'niche',age:16,niche:'LN'});
 events.hashchange();
 await awaitUntil(()=>ids['feature-detail'].full.includes('28 of 54'));
 assert.equal(new URLSearchParams(location.hash.slice(1)).get('niche'),'LN');
 assert.equal(ids['feature-by-niche'].attrs['aria-pressed'],'true');
 await ids['copy-feature-link'].events.click();
 assert.equal(clipboard, location.href);
 blocked=true;
 await ids['copy-feature-link'].events.click();
 assert.equal(ids['feature-link-fallback'].hidden,false);
 assert.equal(ids['feature-link-url'].value,location.href);
 location.hash='term=GOBP_SISTER_CHROMATID_COHESION&view=community&cluster=34';
 events.hashchange();
 await awaitUntil(()=>ids['feature-community-results'].full.includes('Gene UMAP · Community 34'));
 assert.equal(ids['feature-by-community'].attrs['aria-pressed'],'true');
 assert.equal(new URLSearchParams(location.hash.slice(1)).get('cluster'),'34');
 // Invalid community falls back to a real ranked community, without blanking the view.
 location.hash='term=GOBP_SISTER_CHROMATID_COHESION&view=community&cluster=999';
 events.hashchange();
 await awaitUntil(()=>ids['feature-community-results'].full.includes('Gene UMAP · Community '));
 assert.notEqual(new URLSearchParams(location.hash.slice(1)).get('cluster'),'999');
 console.log('PATHWAY_EXPRESSION_AND_DEEP_LINK_DOM_PASS');
})().catch(e=>{console.error(e);process.exitCode=1;});
