"""Append DevMap-NCC overrepresentation results to the Cranley community browser.

Inputs: the published cranley-communities.html roster and released assets/releases.js.
Output: the Cranley DevMap-NCC browser asset. No expression data are read or exported.
"""
import argparse
import hashlib
import json
import re
from math import comb
from pathlib import Path

LABELS = {
    'CARDIAC NCC': 'Cardiac neural crest', 'CRANIAL NCC': 'Cranial neural crest',
    'NCC CILIA SIGNALING': 'Neural crest cilia signaling', 'NCC EMT DELAMINATING': 'EMT and delamination',
    'NCC MIGRATION SYSTEMS': 'Migration systems', 'NCC MIGRATORY': 'Migratory neural crest',
    'NCC PREMIGRATORY': 'Premigratory neural crest', 'NPB WNT': 'Neural plate border and WNT',
}

def hypergeom_upper(N, K, n, k):
    if k <= max(0, n - (N - K)):
        return 1.0
    return sum(comb(K, i) * comb(N - K, n - i) for i in range(k, min(K, n) + 1)) / comb(N, n)

def bh(rows):
    ordered = sorted(rows, key=lambda r: r['p'])
    last = 1.0
    for rank in range(len(ordered), 0, -1):
        row = ordered[rank - 1]
        last = min(last, row['p'] * len(ordered) / rank)
        row['q'] = last

def evaluate(groups, sets):
    assert set(sets) == set(LABELS), "Unexpected release module IDs"
    assert all(len(x) == len(set(x)) for x in groups.values())
    universe = set().union(*(set(g) for g in groups.values()))
    assert len(universe) == sum(map(len, groups.values())) == 13237 and len(groups) == 136
    full = set().union(*(set(x) for x in sets.values()))
    assert len(full) == 163 and sum(map(len, sets.values())) == 196
    references = {'DevMap-NCC (all modules)': full, **{LABELS[k]: set(sets[k]) for k in sorted(sets)}}
    out = {}
    for cluster, symbols in groups.items():
        out[cluster] = []
        for name, gs in references.items():
            ref = gs & universe
            hit = sorted(set(symbols) & ref)
            expected = len(symbols) * len(ref) / len(universe)
            out[cluster].append(dict(name=name, source=len(gs), covered=len(ref), hits=hit,
                expected=expected, fold=len(hit) / expected if expected else None,
                p=hypergeom_upper(len(universe), len(ref), len(symbols), len(hit)) if ref else None, q=None))
    rows = [x for group in out.values() for x in group if x['p'] is not None]
    bh(rows)
    return dict(n=len(universe), tests=len(rows), groups=out)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    for label in ['roster', 'release', 'out']:
        p.add_argument('--'+label, required=True, type=Path)
    a = p.parse_args()
    roster, release = a.roster.read_text(), a.release.read_text()
    obj = json.loads(re.search(r'<script type="application/json" id="cluster">([\s\S]*?)</script>', roster).group(1))
    genes = json.loads(release.strip().removeprefix("window.DEVMAP_RELEASES=").removesuffix(";"))
    sets = {k: [g for g, r in genes.items() if k in r.get('ncc', [])] for k in LABELS}
    data = evaluate({k:v['symbols'] for k,v in obj['groups'].items()}, sets)
    data['source'] = {
        'roster_sha256': hashlib.sha256(a.roster.read_bytes()).hexdigest(),
        'release_sha256': hashlib.sha256(a.release.read_bytes()).hexdigest(),
        'release_doi': '10.5281/zenodo.24971577',
    }
    a.out.write_text("window.DEVMAP_CRANLEY_NCC="+json.dumps(data, separators=(',',':'))+";\n")
    sig=[(k,x['name'],x['q']) for k,r in data['groups'].items() for x in r if x['q'] is not None and x['q']<.05]
    print(f"NCC_ENRICHMENT_PASS {data['n']} genes; {data['tests']} tests; significant: {sig}")

if __name__ == '__main__':
    main()
