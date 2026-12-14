"""Build an offline DevMap Communities review from existing atlas browser exports.
No data retrieval, fitting, annotation crosswalk, or public deployment.
"""
import argparse, base64, collections, gzip, json, re, shutil
from pathlib import Path

def packed(path, name):
    s = path.read_text()
    m = re.search(fr'<script[^>]*id="{name}"[^>]*>(.*?)</script>',s,re.S)
    if not m: raise ValueError(f"Missing {name} in {path.name}")
    v = m[1].strip()
    return json.loads(gzip.decompress(base64.b64decode(v)) if v.startswith('H4sI') else v)

def heart(h):
    v=packed(h,'atlasViews')
    s={k:{'age':str(x['age'])+' PCW','points':[[a,b,x['labels'][i],node] for a,b,i,node in x['pts']],
          'bulk':x.get('bulk',{})} for k,x in v['sections'].items()}
    scopes=[]
    for n,ages in sorted(v['niche'].items()):
        for age,x in ages.items():
            a='Across ages' if age=='0' else age+' PCW'
            cs=[k for k,p in s.items() if (age=='0' or p['age']==a) and any(t[2]==n for t in p['points'])]
            if not cs: continue
            scopes.append(dict(age=a,name=n,sections=cs,genes=sorted(x['genes'],key=lambda g:g[1],reverse=True),
                terms=[[t,'GO BP',k,m,f,q,[]] for t,k,m,f,q in x['enrichment']],note=f"{x['n']:,} genes with positive peak specificity; {x['bg']:,} eligible background genes. GO BP; BH within scope."))
    all_scopes={(x['age'],x['name']) for x in scopes}
    for capture,x in s.items():
        for n in set(p[2] for p in x['points']):
            if (x['age'],n) not in all_scopes:
                all_scopes.add((x['age'],n))
                scopes.append(dict(age=x['age'],name=n,sections=[k for k,t in s.items() if t['age']==x['age'] and any(p[2]==n for p in t['points'])],genes=[],terms=[],note='No scored enrichment result in the saved export.'))
    return dict(id='cranley',organ='Heart',study='Cranley et al. 2026',name='Developing human heart',
        title='Dynamics of human cardiogenesis and its disruption in trisomy 21',journal='Nature (2026)',doi='10.1038/s41586-026-11125-y',
        note='Native Visium spot labels. Gene maps and contrasts come from the existing Spatial CHD analysis.',
        mode='labels',sections=s,niches=scopes)

def skin(h,kind):
    maps=packed(h,'mapData'); enrichment=packed(h,'viewData')[kind]; ncc=packed(h,'nccData')[kind]
    factors=['Early neurovascular','Myeloid / megakaryocyte–erythroid','Epidermal','Deep dermal','Late neurovascular','Mid-to-deep dermal','Immune-enriched','Lymphatic-enriched','Superficial dermal','Neural-enriched']
    def label(i): return f'{factors[i]} (ME{i+1:02})'
    def terms(x,n):
        return [[t['term'],t['collection'],t['overlap'],t['term_size'],t['fold'],t['q'],t['genes']] for t in [*x.get('hits',[]),*n] if t.get('q') is not None]
    screens=maps['screens'][kind]
    sections={k:dict(age=maps['sections'][k]['age'],site=maps['sections'][k]['site'],points=maps['sections'][k]['points']) for k in sorted({c for _,cs in screens.values() for c in cs})}
    scopes=[]
    for key,(i,cs) in screens.items():
        x=enrichment['niche']['groups'][key]; ts=terms(x,ncc['niche']['groups'].get(key,[]))
        age=key.split(' | ')[0]; age={'5.6 PCW':'5w6d','6.2 PCW':'6w2d','7.0 PCW':'7w0d','8.1 PCW':'8w1d'}.get(age,age)
        scopes.append(dict(age=age,name=label(i),factor=i,sections=cs,terms=ts,genes=[],
          note=f"{x['query']:,} genes in this screen. Published niche weights are continuous; gene overlaps are not measurements of pathway activity."))
    limb=kind=='limb'
    return dict(id='zhang' if limb else 'gopee',organ='Skin',study='Zhang et al. 2024' if limb else 'Gopee et al. 2024',
      name={'face':'Prenatal skin · Face','abdomen':'Prenatal skin · Abdomen','limb':'Limb skin'}[kind],
      title='A human embryonic limb cell atlas resolved in space and time' if limb else 'A prenatal skin atlas reveals immune regulation of human skin morphogenesis',
      journal='Nature (2024)',doi='10.1038/s41586-023-06806-x' if limb else '10.1038/s41586-024-08002-x',
      note='Skin-focused subset of Zhang limb sections with projected Gopee microenvironment weights. This view is not a whole-limb analysis of muscle or cartilage; the weights are not native Zhang hard labels.' if limb else 'Original continuous niche weights for the two sections at this site, from one specimen.',
      mode='weights',sections=sections,niches=scopes,native=kind)

def lazar(paths):
    import fitz
    sections={}; scopes={}
    for file in paths:
        page=fitz.open(file)[0]; tx=page.get_text()
        sid=re.search(r'V10A13-160_[A-Z][0-9]',tx)[0]; dots=page.get_drawings()
        legend=[]; legend_top=580
        for block in page.get_text('dict')['blocks']:
            if 'lines' not in block: continue
            for row in block['lines']:
                a=''.join(x['text'] for x in row['spans']).strip()
                b=fitz.Rect(row['bbox']); m=re.fullmatch(r'(.*?)\s+\((\d+)\)',a)
                if not m or not (b.x0>810 and 325<b.y0<520): continue
                legend_top=min(legend_top,b.y0)
                x=818 if b.x0<925 else 925.5
                dotsnear=[d for d in dots if (d['fill'] or d['color']) and len(d['items'])==8 and abs((d['rect'].x0+d['rect'].x1)/2-x)<1.8 and abs((d['rect'].y0+d['rect'].y1)/2-(b.y0+b.y1)/2)<2.3]
                if len(dotsnear)!=1: raise ValueError((sid,a,len(dotsnear)))
                legend.append((m[1],int(m[2]),(dotsnear[0]['fill'] or dotsnear[0]['color'])))
        colors={col:name for name,k,col in legend}
        points=[[round(r.x0+r.width/2,2),round(r.y0+r.height/2,2),colors[d['fill'] or d['color']],None]
             for d in dots if (r:=d['rect']).x0>730 and 94<r.y0<legend_top-8 and len(d['items'])==8 and (d['fill'] or d['color']) in colors]
        assert len(legend)==24 and collections.Counter(p[2] for p in points)=={name:k for name,k,col in legend},(sid,len(legend),len(points),len(colors),collections.Counter(p[2] for p in points))
        sections[sid]={'age':'7 PCW','points':points}
        for n,k,c in legend:
            if n.startswith('('):continue
            scopes.setdefault(n,[]).append(sid)
    return dict(id='lazar',organ='Heart',study='Lázár & Mauron et al. 2025',name='Developing human heart',
        title='Spatiotemporal gene expression and cellular dynamics of the developing human heart',journal='Nature Genetics (2025)',doi='10.1038/s41588-025-02352-6',
        note='Two 7 PCW sections in this preview. Native fine labels redrawn from the spot-only panels; no histology registration or cross-study merge.',
        mode='labels',sections=sections,niches=[dict(age='7 PCW',name=k,sections=v,terms=[],genes=[],note='No niche gene enrichment in this snapshot.') for k,v in sorted(scopes.items())],clusters={})

def build(a):
    out=a.out; out.mkdir(exist_ok=True,parents=True)
    root=Path(__file__).parent; assets=out/'assets';assets.mkdir(exist_ok=True)
    for n in ['communities.css','communities.js']: shutil.copyfile(root/n,assets/n)
    html=(root/'dataset.html').read_text()
    data=[heart(a.heart),lazar(a.lazar),*[skin(a.skin/'index.html',n) for n in ['face','abdomen','limb']]]
    if a.leshem: data.append(leshem(a.leshem))
    links=[]; organ_links={'Heart':[],'Skin':[]}
    for d in data:
        slug=d['id']+('-'+d['native'] if d['id']=='gopee' else '')
        doc=html.replace('__PAYLOAD__',json.dumps(d,separators=(',',':'),ensure_ascii=False).replace('<','\\u003c'))
        doc=doc.replace('__TITLE__',d['study']).replace('__SOURCE__',f'<a href="https://doi.org/{d["doi"]}">{d["study"]}. <cite>{d["title"]}</cite>. {d["journal"]}.</a>')
        (out/f'{slug}.html').write_text(doc)
        row=f'<li data-organ="{d["organ"]}"><a href="{slug}.html">{d["study"]} · {d["name"]}</a></li>'
        links.append(row);organ_links[d['organ']].append(row)
    (out/'communities.html').write_text((root/'communities.html').read_text().replace('__DATASETS__','\n'.join(links)))
    template=(root/'organ.html').read_text()
    for organ,rows in organ_links.items():
        (out/f'{organ.lower()}.html').write_text(template.replace('__ORGAN__',organ).replace('__DATASETS__','\n'.join(rows)))
    home=out/'index.html'
    if home.exists():
        s=home.read_text(); link='<a href="./communities.html">Communities</a>'
        if link not in s: s=s.replace('<a href="#gene-search">Find a gene</a>','<a href="#gene-search">Find a gene</a>'+link)
        home.write_text(s)

def leshem(path):
    # The argument is a reviewed spot-coordinate-only JSON export of the published D1 matrix.
    section=json.loads(path.read_text()); pts=section['points']; assert len(pts)>0
    return dict(id='leshem',organ='Heart',study='Leshem et al. 2026',name='Developing outflow tract and valves',
       title=section['title'],journal='eLife (2026)',doi='10.7554/eLife.107748',
       note='12 PCW as reported in the paper, corresponding to the 13th post-fertilization week in the source metadata. One available section (D1).',
       mode='annotation',sections={'D1':{'age':'12 PCW','points':pts}},
       niches=[dict(age='12 PCW',name=n,sections=['D1'],terms=[],genes=[],
           note='Source spot annotation, not an anatomical niche. No niche enrichment packaged for D1.')
           for n in sorted({p[2] for p in pts if p[2] and not p[2].startswith('(')})])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['heart','skin','out']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--lazar',nargs=2,type=Path,required=True)
    p.add_argument('--leshem',type=Path)
    build(p.parse_args())
