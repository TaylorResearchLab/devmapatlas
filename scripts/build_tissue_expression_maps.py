"""Render descriptive Visium expression maps. Publish raster images, not spot records."""
import argparse
import base64
import csv
import hashlib
import io
import json
from pathlib import Path
import re

import h5py
import numpy as np
from PIL import Image, ImageDraw, ImageOps
from scipy.spatial import cKDTree
from build_location_detection import read_matrix, rows

GENES = {"JAG1":"ENSG00000101384", "ELN":"ENSG00000049540", "LGR5":"ENSG00000139292"}
COLORS = np.asarray([[171,219,211], [51,151,154], [14,96,120], [26,48,85]])
W, H, CAP = 680, 405, 5.0


def load(adata, kind):
    features, ids, counts, _ = read_matrix(adata, kind)
    with h5py.File(adata) as f:
        xy = f["obsm/X_spatial" if kind == "cranley" else "obsm/spatial"][:]
        tissue = f["obs/in_tissue"][:] == 1
        sections = f["obs/sample"] if kind == "cranley" else None
        names = (sections["categories"].asstr()[:][sections["codes"][:]] if sections is not None
                 else np.full(len(ids), "D1" if kind == "leshem" else adata.name.split("_raw")[0]))
        image_groups = {}
        if kind == "cranley":
            for name in set(names):
                grp = f.get(f"uns/spatial/{name}")
                if grp is not None and "images/lowres" in grp:
                    img = np.asarray(grp["images/lowres"])
                    if np.issubdtype(img.dtype,np.floating):
                        assert np.isfinite(img).all() and img.min() >= 0 and img.max() <= 1
                        img = np.round(255*img).astype("uint8")
                    scl = float(grp["scalefactors/tissue_lowres_scalef"][()])
                    image_groups[name] = (Image.fromarray(img).convert("RGB"), scl)
    return features, ids, counts, xy, tissue, names, image_groups


def gopee(data_dir, capture):
    directory = data_dir / capture / capture
    path = directory / "filtered_feature_bc_matrix.h5"
    features, ids, counts, _ = read_matrix(path, "gopee")
    positions = {}
    with (directory / "spatial/tissue_positions_list.csv").open() as file:
        for spot, tissue, _, _, y, x in csv.reader(file):
            if spot in positions:
                raise ValueError("Duplicate Visium position")
            if tissue == "1":
                positions[spot] = (int(x), int(y))
    if not set(ids) <= positions.keys():
        raise ValueError("Expected valid tissue position for every filtered Gopee spot")
    return path, features, counts, np.array([positions[i] for i in ids])


def render(xy, signal, histology):
    if xy.shape != (len(signal), 2) or not np.isfinite(xy).all() or len(set(map(tuple,xy))) != len(xy):
        raise ValueError("Invalid section coordinates")
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    if min(hi-lo) <= 0:
        raise ValueError("Degenerate section")
    mid = (hi+lo)/2
    scale = min((W-36)/(hi-lo)[0], (H-36)/(hi-lo)[1])
    center = np.asarray([W/2,H/2])
    draw_xy = (xy-mid)*scale+center
    im = Image.new("RGB", (W,H), "#faf9f6")
    if histology:
        hist, factor = histology
        if (xy.min()<0 or (xy[:,0]*factor>=hist.width).any() or (xy[:,1]*factor>=hist.height).any()):
            raise ValueError("Coordinates exceed histology dimensions")
        hist = Image.blend(ImageOps.grayscale(hist).convert("RGB"),im.resize(hist.size),.37)
        corner = (mid-center/scale)*factor
        sf = factor/scale
        im = hist.transform((W,H),Image.Transform.AFFINE,(sf,0,corner[0],0,sf,corner[1]),
                            Image.Resampling.BICUBIC,fillcolor="#faf9f6")
    spacing = np.median(cKDTree(draw_xy).query(draw_xy,k=2)[0][:,1])
    r = max(1.4,min(7.,.43*spacing))
    g = ImageDraw.Draw(im)
    for i in np.argsort(signal,kind="stable"):
        x,y = draw_xy[i]
        value = signal[i]
        t = np.minimum(value,CAP)/CAP*(len(COLORS)-1)
        c = min(int(t),len(COLORS)-2)
        rgb = tuple(np.rint(COLORS[c]+(t-c)*(COLORS[c+1]-COLORS[c])).astype(int))
        if not value:
            rgb = "#c9ced0"
        g.ellipse((x-r,y-r,x+r,y+r),fill=rgb)
    img = io.BytesIO()
    im.save(img, format="WEBP", quality=88, method=5)
    return "data:image/webp;base64,"+base64.b64encode(img.getvalue()).decode("ascii")


def build(args):
    index = {gene:[] for gene in GENES}
    audit = dict(genes=GENES, measurement="ln(1 + raw gene count per 10,000 total counts), capped at 5 for color",
                 sources={})
    spec = {}
    for key in ["cranley","leshem","gopee-face","gopee-abdomen","zhang"]:
        html = (args.docs / f"{key}.html").read_text()
        spec[key] = json.loads(re.search(r'<script[^>]*id="dataset"[^>]*>(.*?)</script>',html,re.S)[1])

    def record(study, section, path, ids, matrix, xy, histology=None):
        depth = np.asarray(matrix.sum(axis=1)).ravel().astype(float)
        if len(depth) != len(xy) or (depth <= 0).any():
            raise ValueError(f"Unexpected zero depth or coordinate mismatch: {section}")
        with path.open("rb") as f:
            checksum = hashlib.file_digest(f,"sha256").hexdigest()
        audit["sources"][section] = {"sha256":checksum,"spots":len(depth),"histology":histology is not None}
        for gene, ensembl in GENES.items():
            j = np.flatnonzero(ids == ensembl)
            if len(j) != 1:
                raise ValueError(f"Unexpected Ensembl match, {gene} {section}")
            counts = matrix[:,int(j[0])].toarray().ravel()
            signal = np.log1p(1e4*(counts/depth))
            n = int(np.count_nonzero(counts))
            entry = dict(study=study,section=section,age=spec[study]["sections"][section]["age"],
                         total=len(depth), detected=n, histology=histology is not None,
                         src=render(xy,signal,histology))
            index[gene].append(entry)
            audit["sources"][section][gene] = n

    for path in args.cranley:
        f, _, x, xy, mask, names, images = load(path,"cranley")
        for section in sorted(set(names)):
            ix = (names==section)&mask
            record("cranley",section,path,f,x[ix],xy[ix],images.get(section))
    f,_,x,xy,mask,_,_ = load(args.leshem_d1,"leshem")
    mask &= np.asarray(x.sum(axis=1)).ravel()>0
    record("leshem","D1",args.leshem_d1,f,x[mask],xy[mask])

    for study in ("gopee-face","gopee-abdomen"):
        for section in spec[study]["sections"]:
            path,f,x,xy = gopee(args.gopee_data,section)
            record(study,section,path,f,x,xy)
    join = rows(args.limb_join)
    for section in spec["zhang"]["sections"]:
        selected = {r["visium_barcode"] for r in join if r["section"]==section and r["join_status"]=="matched"}
        path = args.limb_data / f"{section}_raw.h5ad"
        f, ids, x, xy, mask, _, _ = load(path,"zhang")
        if len(selected) != spec["zhang"]["sections"][section]["nSpots"]:
            raise ValueError("Limb coverage differs from the indexed matched subset")
        ix = np.isin(ids,list(selected)) & mask
        if ix.sum()!=len(selected):
            raise ValueError("Limb join disagrees with the source matrix")
        record("zhang",section,path,f,x[ix],xy[ix])

    for gene, items in index.items():
        (args.docs / f"assets/tissue-map-{gene.lower()}.js").write_text(
            "window.devmapTissueMaps="+json.dumps(items,separators=(",",":"))+";\n")
    (args.docs.parent / "tissue-expression-map-audit.json").write_text(json.dumps(audit,indent=2)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--docs",type=Path,default=Path("docs"))
    p.add_argument("--cranley",type=Path,nargs="+",required=True)
    p.add_argument("--leshem-d1",type=Path,required=True)
    p.add_argument("--gopee-data",type=Path,required=True)
    p.add_argument("--limb-data",type=Path,required=True)
    p.add_argument("--limb-join",type=Path,required=True)
    build(p.parse_args())
