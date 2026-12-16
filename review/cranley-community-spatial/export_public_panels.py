"""Export the frozen Cranley community raster panels and section-level summaries."""
import argparse
import base64
import hashlib
import io
import json
from pathlib import Path

import fitz
import numpy as np
import pandas as pd
from PIL import Image

PIN = "6a45429e8ae41a4bb6aaa843563c82f0e9e6a01567558281abf7f5b8ad9f9aac"
AGES = (4, 5, 7, 13, 16)
CHUNK = 8
INPUT_SHA = {
    "community_gene_membership.tsv": "e814fb7c62ef6403c2bf33615e9482d63261aad32b6e01af774df7f54b705d92",
    "community_panel_index.tsv": "059b221231a08f614b4a62d630429ac39b0ee7539d947cd1cd544286c0e9743f",
    "community_spot_scores_r6.tsv.gz": "09148b6513e20716d9f5ec497fa3fd446a44e4aa89130d4ef188d1dc269d4c5f",
}

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--sweep", required=True, type=Path)
    cli.add_argument("--communities-page", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    args = cli.parse_args()
    root = args.sweep
    pdf = root / "community_composites_r6.pdf"
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PIN:
        raise ValueError("Unexpected community composite PDF")
    for source, digest in INPUT_SHA.items():
        if hashlib.sha256((root / source).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected archived input: {source}")
    groups = json.loads(args.communities_page.read_text().split('id="cluster">',1)[1].split("</script>",1)[0])["groups"]
    membership = pd.read_csv(root/"community_gene_membership.tsv",sep="\t",keep_default_na=False)
    if len(membership)!=13237 or membership.gene.nunique()!=13237 or set(groups)!={str(i) for i in range(136)}:
        raise ValueError("Unexpected Leiden membership")
    panel_index = pd.read_csv(root/"community_panel_index.tsv",sep="\t")
    panel_index = panel_index[panel_index.resolution.eq(6)].sort_values(["community","pcw"])
    if len(panel_index)!=680:
        raise ValueError("Expected five panels per community")
    scores = pd.read_csv(root/"community_spot_scores_r6.tsv.gz",sep="\t",keep_default_na=False)
    columns = [f"C{i}" for i in range(136)]
    if tuple(sorted(scores.pcw.unique()))!=AGES or not np.isfinite(scores[columns].to_numpy()).all():
        raise ValueError("Invalid score data")
    labels=sorted(set(scores.atlas_niche))
    section={}
    means={}
    for age in AGES:
        age_scores=scores[scores.pcw.eq(age)]
        sample,=age_scores.sample_id.unique()
        n_total=len(age_scores)
        section[age]={"id":sample,"spots":n_total,"ffpe":age==16}
        totals=age_scores[columns].sum()
        for label, cells in age_scores.groupby("atlas_niche"):
            n=len(cells)
            s=cells[columns].sum()
            means[age,label]=(n, (s/n-(totals-s)/(n_total-n)).to_numpy() if min(n,n_total-n)>=10 else None)
    args.out.mkdir(parents=True,exist_ok=False)
    index={"ages":AGES,"sections":section,"niches":labels,"chunk":CHUNK,"source_pdf_sha256":PIN,"communities":{}}
    shards={}
    with fitz.open(pdf) as doc:
        if len(doc)!=24:
            raise ValueError("Unexpected plate page count")
        for i in range(136):
            c=str(i)
            m=membership[membership.leiden_6.eq(i)]
            covered=int(m.in_composite.sum())
            if sorted(m.gene)!=sorted(groups[c]["symbols"]):
                raise ValueError(f"Community roster mismatch: {c}")
            rows=panel_index[panel_index.community.eq(i)]
            if rows.pcw.tolist()!=list(AGES) or set(rows.shared_features)!={covered} or set(rows.community_genes)!={len(m)}:
                raise ValueError(f"Panel counts mismatch: {c}")
            for r in rows.itertuples():
                if (r.sample_id,r.spots)!=(section[r.pcw]["id"],section[r.pcw]["spots"]):
                    raise ValueError(f"Section mismatch: {c}, {r.pcw}")
            page=doc[1+i//6]
            if f"C{i}" not in page.get_text().splitlines():
                raise ValueError(f"Missing plate row: {c}")
            w,h=page.rect.width,page.rect.height
            y=.758-(i%6)*.121
            crop=fitz.Rect(.148*w,(1-y-.113)*h,.953*w,(1-y)*h)
            pix=page.get_pixmap(matrix=fitz.Matrix(2,2),clip=crop,alpha=False)
            image=Image.frombytes("RGB",(pix.width,pix.height),pix.samples)
            buf=io.BytesIO()
            image.save(buf,format="WEBP",quality=92,method=4)
            cell_rows=[]
            for label in labels:
                row=[]
                for age in AGES:
                    if (age,label) not in means:
                        row.append(None)
                        continue
                    n,val=means[age,label]
                    row.append([n,round(float(val[i]),5) if val is not None else None])
                cell_rows.append(row)
            index["communities"][c]={"n":len(m),"contributors":covered,"label":groups[c].get("name","")}
            shards.setdefault(i//CHUNK,{})[c]=[base64.b64encode(buf.getvalue()).decode("ascii"),cell_rows]
    for a,rows in shards.items():
        (args.out/f"{a}.json").write_text(json.dumps(rows,separators=(",",":"))+"\n")
    (args.out/"index.json").write_text(json.dumps(index,separators=(",",":"))+"\n")
    print(f"Verified {len(index['communities'])} community rosters and {len(panel_index)} maps")

if __name__ == "__main__":
    main()
