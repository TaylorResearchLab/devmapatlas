"""Export public score-only Cranley r6 enrichment, preserving the archived tests."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

FILES = {
    "MSigDB_R6_Hallmark_C2CP.tsv.gz": "8d086ca0f9cc2b7467cc30cd996fed2187ffbafccec3bfd80821deeb01df929e",
    "MSigDB_R6_C5_GOBP.tsv.gz": "7d1a1016fe406c6bff5bc0e22676543645c58940697deb70d8ae432e4b2cb1ae",
}
COUNTS = {"Hallmark":50, "C2_CP":2846, "C5_GO_BP":4438}
WITHHELD = ("KEGG_", "BIOCARTA_", "ST_")
CHUNK = 4

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--communities", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    groups = json.loads(a.communities.read_text().split('id="cluster">',1)[1].split('</script>',1)[0])["groups"]
    sizes = {k:len(g["symbols"]) for k,g in groups.items()}
    if set(sizes) != {str(i) for i in range(136)} or sum(sizes.values()) != 13237:
        raise ValueError("Expected the frozen Cranley resolution-6 communities")
    a.out.mkdir(parents=True, exist_ok=False)
    data = {k:{} for k in sizes}
    skip = {k:0 for k in sizes}
    terms = {}
    for name, sha in FILES.items():
        path = a.source / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f"Source checksum changed: {name}")
        with gzip.open(path,"rt",newline="") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                key = (r["collection"],r["term"])
                group = r["cluster"]
                term_size, hits = int(r["term_K"]), int(r["hits_k"])
                prob, q = float(r["p"]), float(r["q_global"])
                if (key in data[group] or int(r["cluster_n"]) != sizes[group]
                    or int(r["background_N"]) != 13237 or not 0 <= prob <= q <= 1
                    or not 0 <= hits <= min(term_size, sizes[group]) or not 10 <= term_size <= 500):
                    raise ValueError(f"Invalid row: {group}, {key}")
                data[group][key] = [hits, prob, q]
                if key[1].startswith(WITHHELD):
                    skip[group] += 1
                elif terms.setdefault(key,term_size) != term_size:
                    raise ValueError(f"Term size changed between communities: {key}")
    keys = sorted(terms)
    for k,v in data.items():
        counts = {c:sum(x[0]==c for x in v) for c in COUNTS}
        if counts != COUNTS or len(v) != sum(COUNTS.values()) or len(v)-skip[k] != len(keys):
            raise ValueError(f"Unexpected coverage: community {k}")
    (a.out/"index.json").write_text(json.dumps({"chunk":CHUNK,"N":13237,"total":sum(COUNTS.values()),
        "terms":[[*key,terms[key]] for key in keys],"sources":FILES},separators=(",",":"))+"\n")
    for first in range(0,len(sizes),CHUNK):
        rows = {str(i): [data[str(i)][k] for k in keys] for i in range(first, min(first+CHUNK,len(sizes)))}
        (a.out/f"{first//CHUNK}.json.gz").write_bytes(gzip.compress(json.dumps(rows,separators=(",",":")).encode(),mtime=0))
    c22 = data["22"][("C5_GO_BP","GOBP_NUCLEUS_ORGANIZATION")]
    assert c22 == [8,0.000259307163,0.123235831]
    assert not any(v[2] <= .05 for v in data["22"].values())
    print(json.dumps({"communities":len(sizes),"displayed_terms_per_community":len(keys),
        "withheld_terms_per_community":skip["22"],"C22_nucleus_organization":c22}))

if __name__ == "__main__":
    main()
