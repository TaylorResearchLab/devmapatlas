"""Build gene-by-annotation detection aggregates. No counts per spot, weights or coordinates are exported."""
import argparse
import base64
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

import h5py
import numpy as np
from scipy.sparse import csr_matrix

FACTORS = [f"ME{i:02}" for i in range(1, 11)]


def rows(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def read_matrix(path, kind):
    with h5py.File(path) as f:
        if kind == "gopee":
            m = f["matrix"]
            features = m["features/id"].asstr()[:]
            ids = m["barcodes"].asstr()[:]
            shape = tuple(m["shape"][:][::-1])  # CSC genes x spots = CSR spots x genes
        else:
            m = f["X"]
            if m.attrs["encoding-type"] != "csr_matrix":
                raise ValueError("Expected AnnData CSR")
            features = f["var/gene_ids"].asstr()[:]
            ids = f["obs"][f["obs"].attrs["_index"]].asstr()[:]
            shape = tuple(m.attrs["shape"])
        x = csr_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape)
        x.check_format(full_check=True)
        x.sum_duplicates()
        x.eliminate_zeros()
        if (not np.isfinite(x.data).all() or np.any(x.data <= 0)
                or np.any(x.data != np.rint(x.data)) or x.shape != (len(ids), len(features))
                or len(set(features)) != len(features) or len(set(ids)) != len(ids)):
            raise ValueError(f"Unexpected raw count or identifier layout: {path.name}")
        if kind == "leshem":
            if np.any(f["var/feature_is_filtered"][:]):
                raise ValueError("Unexpected filtered assay features")
            codes = f["obs/annotation/codes"][:]
            names = f["obs/annotation/categories"].asstr()[:]
            tissue = f["obs/in_tissue"][:] == 1
            groups = {n: np.flatnonzero(tissue & (codes == i)) for i, n in enumerate(names)}
        else:
            groups = None
    return features, ids, x, groups


def dominant_labels(ids, weights):
    positions = {k: i for i, k in enumerate(ids)}
    out = {factor: [] for factor in FACTORS}
    used = set()
    for row in weights:
        spot = row["visium_barcode"]
        if spot in used or spot not in positions:
            raise ValueError(f"Invalid matched barcode: {spot}")
        used.add(spot)
        w = np.array([float(row[k]) for k in FACTORS])
        if not np.isfinite(w).all() or np.any((w < 0) | (w > 1)):
            raise ValueError("Invalid niche weights")
        lo, hi = np.argsort(w)[-2:]
        if w[hi] > 1.25 * w[lo]:
            out[FACTORS[hi]].append(positions[spot])
    return out


def build(docs, key, root, weights, limb_join, leshem, assignment_input=None):
    page = (docs / f"{key}.html").read_text()
    spec = json.loads(re.search(r'<script[^>]*id="dataset"[^>]*>(.*?)</script>', page, re.S)[1])
    captures = {}
    hashes = {}
    for capture in spec["sections"]:
        kind = key.split("-")[0]
        if kind == "gopee":
            path = root / capture / capture / "filtered_feature_bc_matrix.h5"
            w = [r for r in weights if r["section"] == capture]
        elif kind == "zhang":
            path = root / f"{capture}_raw.h5ad"
            w = [r for r in limb_join if r["section"] == capture and r["join_status"] == "matched"]
        else:
            path = leshem
        f, ids, x, labels = read_matrix(path, kind)
        with path.open("rb") as file:
            hashes[capture] = hashlib.file_digest(file, "sha256").hexdigest()
        if labels is None:
            if len(w) != spec["sections"][capture]["nSpots"]:
                raise ValueError(f"Spot coverage drift: {capture}")
            labels = dominant_labels(ids, w)
        captures[capture] = f, x, labels

    ids = sorted(set().union(*(set(f) for f, _, _ in captures.values())))
    pos = {key: i for i, key in enumerate(ids)}
    available = {c: np.array([pos[g] for g in data[0]]) for c, data in captures.items()}
    out = []
    for niche in spec["niches"]:
        name, screen = niche["name"], niche["age"]
        age = spec["sections"][niche["sections"][0]]["age"]
        factor = (re.search(r"\((ME\d\d)\)$", name)[1] if spec["mode"] == "weights" else name)
        observed, total = np.zeros(len(ids), dtype=np.int32), np.zeros(len(ids), dtype=np.int32)
        for capture in niche["sections"]:
            if spec["sections"][capture]["age"] != age:
                raise ValueError("Unexpected cross-age capture membership")
            _, matrix, labels = captures[capture]
            selected = labels[factor]
            if key == "leshem" and len(selected) != niche["summaries"][capture][2]:
                raise ValueError("Leshem label-count disagreement")
            m = matrix[np.asarray(selected, dtype=int)]
            detected = np.bincount(m.indices, minlength=matrix.shape[1])
            observed[available[capture]] += detected
            total[available[capture]] += len(selected)
        if not total.max():
            continue
        if (observed > total).any() or total.max() >= 65535:
            raise ValueError("Invalid spot aggregate")
        values = np.column_stack((observed, total)).astype("<u2")
        out.append([age, screen, name, base64.b64encode(values.tobytes()).decode()])
    payload = dict(features=ids, groups=out, source_sha256=hashes)
    if assignment_input is not None:
        payload["assignment_input_sha256"] = hashlib.sha256(assignment_input.read_bytes()).hexdigest()
    packed = base64.b64encode(gzip.compress(json.dumps(payload, separators=(",", ":")).encode(), mtime=0)).decode()
    (docs / f"assets/location-detection-{key}.js").write_text(
        f"window.devmapLocationData ??= {{}};\nwindow.devmapLocationData[{json.dumps(key)}]={json.dumps(packed)};\n")
    j = pos["ENSG00000101384"]
    print(key, len(ids), [(a, n, np.frombuffer(base64.b64decode(v),dtype="<u2").reshape(-1,2)[j].tolist()) for a, _, n, v in out])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--docs", type=Path, default=Path("docs"))
    parser.add_argument("--gopee-data", type=Path, required=True)
    parser.add_argument("--gopee-weights", type=Path, required=True)
    parser.add_argument("--limb-data", type=Path, required=True)
    parser.add_argument("--limb-join", type=Path, required=True)
    parser.add_argument("--leshem-d1", type=Path, required=True)
    inputs = parser.parse_args()
    weights, join = rows(inputs.gopee_weights), rows(inputs.limb_join)
    for key, root in [("gopee-face", inputs.gopee_data), ("gopee-abdomen", inputs.gopee_data),
                      ("zhang", inputs.limb_data), ("leshem", None)]:
        assignment = inputs.gopee_weights if key.startswith("gopee") else inputs.limb_join if key == "zhang" else None
        build(inputs.docs, key, root, weights, join, inputs.leshem_d1, assignment)
