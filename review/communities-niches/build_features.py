"""Regenerate Cranley GO BP heatmap aggregates, preserving the original tests."""
import argparse
import base64
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import hypergeom

AGES = (4, 5, 7, 13, 16)
SHARDS = 16


def embedded(path, identifier):
    html = path.read_text()
    return json.loads(re.search(
        r'<script [^>]*\bid="' + identifier + r'"[^>]*>(.*?)</script>', html, re.S
    )[1])


def encode(value):
    return json.dumps(value, ensure_ascii=True, separators=(",", ":"), allow_nan=False).replace("<", r"\u003c")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--heart", type=Path, required=True, help="Frozen private heart atlas HTML")
    p.add_argument("--gmt", type=Path, required=True, help="Original MSigDB GO BP GMT, obtained separately")
    p.add_argument("--docs", type=Path, default=Path(__file__).resolve().parents[2] / "docs")
    args = p.parse_args()
    frozen = embedded(args.heart, "atlasViews")
    public = embedded(args.docs / "cranley.html", "dataset")
    assert public["id"] == "cranley" and public["resultsOnly"] is True
    assert args.gmt.name == frozen["gmt"], "GMT release does not match the frozen source"

    genes = sorted(frozen["detail"])
    ix = {g: i for i, g in enumerate(genes)}
    bg = defaultdict(set)
    query = defaultdict(set)
    for g, row in frozen["detail"].items():
        assert len(row) == len(AGES)
        for age, value in zip(AGES, row):
            if value is not None:
                niche, score, _ = value
                bg[age].add(ix[g])
                if score > 0:
                    query[age, niche].add(ix[g])
    names, rr, cc = [], [], []
    for line in args.gmt.read_text().splitlines():
        term, _, *symbols = line.split("\t")
        ids = sorted({ix[g] for g in symbols if g in ix})
        if len(ids) >= 10:
            rr.extend([len(names)] * len(ids))
            cc.extend(ids)
            names.append(term)
    assert len(names) == len(set(names))
    inc = csr_matrix((np.ones(len(rr), dtype=np.int32), (rr, cc)), shape=(len(names), len(ix)))
    size_by_age = {age: np.asarray(inc[:, sorted(ids)].sum(axis=1)).ravel() for age, ids in bg.items()}
    grid, scores = [], defaultdict(list)
    matched = tested = significant = 0
    for niche in public["niches"]:
        m = re.fullmatch(r"(\d+) PCW", niche["age"])
        if not m:
            continue
        age, name = int(m[1]), niche["name"]
        idx = len(grid)
        expected = frozen["niche"].get(name, {}).get(str(age))
        if not expected:
            assert not niche["terms"], (age, name)
            grid.append([age, name, 0, 0])
            continue
        ids = query[age, name]
        N, n = len(bg[age]), len(ids)
        assert (N, n) == (expected["bg"], expected["n"]), (age, name)
        grid.append([age, name, n, N])
        counts = np.asarray(inc[:, sorted(ids)].sum(axis=1)).ravel()
        sizes = size_by_age[age]
        valid = np.flatnonzero((sizes >= 10) & (sizes <= 500))
        pval = hypergeom.sf(counts[valid]-1, N, sizes[valid], n)
        order = np.argsort(pval, kind="stable")
        adjust = np.minimum(1, np.minimum.accumulate(
            (pval[order] * len(order) / np.arange(1, len(order)+1))[::-1])[::-1])
        replay = {}
        for i, q in zip(valid[order], adjust):
            term, k, m = names[i], int(counts[i]), int(sizes[i])
            q = float(q)
            scores[term].extend([idx, k, m, float(f"{q:.9g}"), int(q < .05)])
            tested += 1
            significant += q < .05
            if q < .05 and k >= 3:
                replay[term] = (k, m, round(k*N/(m*n), 2), q)
        original = {t:(k,s,f,q) for t,c,k,s,f,q,*_ in niche["terms"] if c == "GO BP"}
        assert replay.keys() == original.keys() and all(
            np.allclose(replay[t], original[t], rtol=1e-9, atol=1e-22) for t in original
        ), f"Published results did not reproduce: {age} PCW {name}"
        matched += len(original)

    assert len({(a,n) for a,n,*_ in grid}) == len(grid)
    assert tested > matched > 0 and len(scores) > 0
    assets = args.docs / "assets"
    shards = [{} for _ in range(SHARDS)]
    terms = {}
    for term, data in sorted(scores.items()):
        slot = hashlib.sha256(term.encode()).digest()[0] % SHARDS
        terms[term] = slot
        shards[slot][term] = data
    for slot, data in enumerate(shards):
        packed = base64.b64encode(gzip.compress(encode(data).encode(), mtime=0)).decode()
        (assets / f"cranley-feature-part-{slot}.js").write_text(
            f'(window.cranleyFeatureParts ??= {{}})[{slot}]="{packed}";\n')
    meta = dict(grid=grid, terms=terms, tested=int(tested), significant=int(significant), matched=matched,
                gmt_sha256=hashlib.sha256(args.gmt.read_bytes()).hexdigest())
    (assets / "cranley-feature-results.js").write_text("window.cranleyFeatureIndex=" + encode(meta) + ";\n")
    print(f"FEATURE_DATA_PASS {len(grid)} niche-age positions, {len(terms)} terms, {tested} tests, "
          f"{significant} significant, {matched} original hits reproduced")


if __name__ == "__main__":
    main()
