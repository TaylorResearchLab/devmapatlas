"""Build detection summaries and expression ranks for the existing Cranley gene UMAP."""
import argparse
import base64
import gzip
import json
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse
from scipy.stats import rankdata

from build_features import embedded

AGES = (4, 5, 7, 13, 16)
V = "1"


def js_bundle(path, target, payload):
    data = json.dumps(payload, separators=(",", ":"), allow_nan=False).encode()
    pack = base64.b64encode(gzip.compress(data, mtime=0)).decode()
    path.write_text(f'window.devmapPathwayData ??= {{}};window.devmapPathwayData[{json.dumps(target)}]="{pack}";\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlas", type=Path, required=True, help="Directory of author-published normalized H5AD files")
    p.add_argument("--gmt", type=Path, required=True)
    p.add_argument("--docs", type=Path, default=Path(__file__).resolve().parents[2] / "docs")
    a = p.parse_args()
    assets = a.docs / "assets"
    assert a.gmt.name == "c5.go.bp.v2026.1.Hs.symbols.gmt"
    features = json.loads((assets / "cranley-feature-results.js").read_text().split("=", 1)[1].strip().rstrip(";"))
    points = embedded(a.docs / "cranley-communities.html", "cluster")["points"]
    point_ids = {row[0]: i for i, row in enumerate(points)}
    assert len(point_ids) == len(points) == 13237
    sets = {}
    for line in a.gmt.read_text().splitlines():
        tag, _, *genes = line.split("\t")
        if tag in features["terms"]:
            sets[tag] = sorted({point_ids[g] for g in genes if g in point_ids})
    assert set(sets) == set(features["terms"])
    for shard in range(16):
        js_bundle(assets / f"cranley-pathway-set-{shard}.js", f"set-{shard}",
                  {tag: sets[tag] for tag, b in features["terms"].items() if b == shard})
    xs, ys = np.array([row[1:3] for row in points]).T
    scale = min(635 / np.ptp(xs), 373 / np.ptp(ys))
    plot = [[g, round(340+(x-(xs.max()+xs.min())/2)*scale, 2),
             round(210+(y-(ys.max()+ys.min())/2)*scale, 2)] for g, x, y, _ in points]
    js_bundle(assets / "cranley-pathway-plot.js", "plot", plot)
    for age in AGES:
        filename = f"Visium_{age}PCW{'_FFPE' if age == 16 else ''}_lognormalised.h5ad"
        obj = ad.read_h5ad(a.atlas / filename, backed="r")
        try:
            groups = obj.obs["annotation_final"].astype(str).str.strip().to_numpy()
            obs_in = obj.obs["in_tissue"].astype(int).to_numpy() == 1
            var = obj.var["SYMBOL"].astype(str).str.strip().to_numpy()
            raw = obj.X[:]
            raw = sparse.csr_matrix(raw)
            assert raw.shape == obj.shape and np.isfinite(raw.data).all() and raw.data.min(initial=0) == 0
            raw.eliminate_zeros()
            # A symbol must map unambiguously to one assayed feature.
            uni, count = np.unique(var, return_counts=True)
            uniq = set(uni[count == 1])
            panel = [(point_ids[s], j) for j, s in enumerate(var) if s in point_ids and s in uniq]
            idx, cols = np.array(sorted(panel)).T
            x = raw[:, cols]
            del raw
            payload = {}
            for rowid, (yy, niche, _, _) in enumerate(features["grid"]):
                if yy != age:
                    continue
                mask = (groups == niche) & obs_in
                sub = x[mask]
                n = sub.shape[0]
                if not n:
                    raise ValueError((age, niche, set(groups)))
                nd = np.asarray(sub.getnnz(axis=0)).ravel()
                means = np.asarray(sub.sum(axis=0, dtype=np.float64)).ravel() / n
                # Exact average ranks, encoded as doubled integers to preserve ties.
                detection = np.full(len(points), 65535, dtype="<u2")
                ranks = np.zeros(len(points), dtype="<u2")
                detection[idx] = nd
                ranks[idx] = (2 * rankdata(means, method="average")).astype("<u2")
                assert n < 65535 and len(idx) * 2 < 65535
                payload[str(rowid)] = [n, len(idx), base64.b64encode(detection.tobytes()).decode(),
                                       base64.b64encode(ranks.tobytes()).decode()]
            print(age, obj.shape, len(idx), len(payload), flush=True)
            js_bundle(assets / f"cranley-pathway-age-{age}.js", f"age-{age}", payload)
        finally:
            obj.file.close()


if __name__ == "__main__":
    main()
