"""Split the atlas navigator and add data-backed gene-community pages."""
import argparse,json
from pathlib import Path
from build import packed

def output(out,name,doc,model):
    citation=f'<a href="https://doi.org/{model["doi"]}">{model["study"]}. <cite>{model["title"]}</cite>. {model["journal"]}.</a>'
    doc=doc.replace('__PAYLOAD__',json.dumps(model,separators=(',',':'),ensure_ascii=False).replace('<','\\u003c')).replace('__SOURCE__',citation).replace('__TITLE__',model['name'])
    (out/name).write_text(doc)

def main(a):
    root=Path(__file__).parent; out=a.out
    datasets=out/'datasets.html'; old=out/'communities.html'
    if not datasets.exists(): old.rename(datasets)
    datasets.write_text(datasets.read_text().replace('<title>Communities | DevMap</title>','<title>Datasets | DevMap</title>').replace('DevMap / Communities','DevMap / Datasets'))
    for name in ['cranley','gopee-face','gopee-abdomen','lazar','leshem','zhang','heart','skin']:
        path=out/f'{name}.html'; s=path.read_text()
        s=s.replace('href="./communities.html">Communities / Datasets</a>','href="./communities.html">Communities</a> <a href="./datasets.html">Datasets</a>')
        path.write_text(s.replace('Communities / Datasets</p>','DevMap / Datasets</p>'))
    home=out/'index.html';s=home.read_text()
    if './datasets.html' not in s:
        s=s.replace('<a href="./communities.html">Communities</a>','<a href="./communities.html">Communities</a><a href="./datasets.html">Datasets</a>')
    home.write_text(s)
    refs={name:packed(out/f'{name}.html','dataset') for name in ['cranley','gopee-face','gopee-abdomen','zhang']}
    d=packed(a.heart,'atlasData')
    groups={}; points=[]
    for g in d['resolutions']['6']['groups']:
        k=g['id']
        groups[k]={'name':g['name'],'symbols':g['genes'],'terms':[[t,c,k,round(exp,2),fold,q] for t,c,k,q,exp,fold,qa,glist in g['terms']]}
        points.extend([symbol,*d['genes'][symbol][10],k] for symbol in g['genes'] if d['genes'][symbol][10])
    rows=[]
    doc=(root/'cluster.html').read_text()
    def add(n,data,groups,points,m):
        refs=data
        a={'name':refs['name'],'study':refs['study'],'title':refs['title'],'doi':refs['doi'],'journal':refs['journal'],
           'groups':groups,'points':points,'method':m,'dataset':n+'.html'}
        path=n+'-communities.html'; output(out,path,doc,a)
        rows.append(f'<li><a href="{path}">{a["study"]} · {a["name"]}</a></li>')
    add('cranley',refs['cranley'],groups,points,'Cranley heart gene graph across ages and niches, Leiden resolution 6. The plot uses coordinates from the saved heart atlas UMAP. Enrichment uses the original saved full-background adjusted q-values.')
    s=a.skin/'index.html'; maps=packed(s,'mapData'); e=packed(s,'viewData'); ncc=packed(s,'nccData')
    for name,view in [('gopee-face','face'),('gopee-abdomen','abdomen'),('zhang','limb')]:
        points=[[sym,round(x,6),round(-y,6),g] for _,sym,g,x,y in maps['genes'][view]]
        groups={}
        for k,x in e[view]['community']['groups'].items():
            terms=[*x['hits'],*ncc[view]['community']['groups'].get(k,[])]
            groups[k]={'name':'','symbols':sorted({sym for sym,x,y,g in points if str(g)==k}),
                'terms':[[t['term'],t['collection'],t['overlap'],None,t['fold'],t['q']] for t in terms if t['q'] is not None]}
        add(name,refs[name],groups,points,'Gene UMAP and the existing Leiden fit for this dataset. These points are genes, not tissue spots. Skin niches use published Gopee weights or projections; no source spot-weight arrays are included on this page.')
    (out/'communities.html').write_text((root/'clusters.html').read_text().replace('__LINKS__','\n'.join(rows)))
    for f in ['clusters.js','communities.css']:(out/'assets'/f).write_text((root/f).read_text())
    if a.results_only:
        for path in out.glob('*.html'):
            s=path.read_text()
            if 'id="dataset"' not in s:continue
            model=packed(path,'dataset')
            for n in model['niches']:
                n['summaries']={}
                for sid in n['sections']:
                    pts=model['sections'][sid]['points']
                    if model['mode']=='weights':
                        total=sum(t[5+n['factor']] for t in pts)
                        n['summaries'][sid] = [len(pts), 'Mean niche weight', round(total/len(pts),3)]
                    else:
                        n['summaries'][sid] = [len(pts), 'Assigned spots', sum(t[2]==n['name'] for t in pts)]
            for x in model['sections'].values():
                x['nSpots']=len(x.pop('points'))
                x.pop('bulk',None)
            model['resultsOnly']=True
            for x in model['niches']:
                x.pop('factor',None)
                x['genes']=[]
                for t in x['terms']: t[6]=[]
            import re
            val=json.dumps(model,separators=(',',':'),ensure_ascii=False).replace('<','\\u003c')
            s=re.sub(r'(<script id="dataset"[^>]*>).*?(</script>)',lambda m:m[1]+val+m[2],s,flags=re.S)
            path.write_text(s)
        (out/'assets'/'communities.js').write_text((root/'communities.js').read_text())
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for x in ['heart','skin','out']:p.add_argument('--'+x,required=True,type=Path)
    p.add_argument('--results-only',action='store_true')
    main(p.parse_args())
