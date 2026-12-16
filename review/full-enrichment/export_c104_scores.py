"""Export derived C104 SOM scores from a validated Jenner ZIP. No GMT or memberships."""
import argparse
import base64
import gzip
import hashlib
import json
import math
from pathlib import Path
from zipfile import ZipFile

LIBS = ("hallmark", "canonical", "go-bp", "devmap-chd", "devmap-ncc")
VARIANTS = ("full", "common_support")
WITHHELD = ("KEGG_", "BIOCARTA_", "ST_")

def emit(source, manifest, out, scope="pairs"):
    map_data = json.loads(manifest.read_text())
    if scope not in ("pairs","unmerged"):
        raise ValueError("Unknown analysis scope")
    single = scope == "unmerged"
    mapped = {g["id"]: g for g in map_data["groups"]
              if (len(g["tiles"]) == 1 and g["tiles"][0] > 2 if single else len(g["tiles"]) == 2)}
    with ZipFile(source) as z:
        assert z.testzip() is None
        items = [n for n in z.namelist() if not n.endswith("/")]
        names = {Path(n).name: n for n in items}
        assert len(names) == len(items)
        audit_raw = z.read(names.pop("analysis_audit.json"))
        contrasts = json.loads(audit_raw)["contrasts"]
        assert len(mapped) == (19 if single else 21) and set(contrasts) == set(mapped)
        if single:
            assert {g:d["tiles"][0] for g,d in contrasts.items() if d["state"] == "SUPPORTED"} == {
                "G14":18,"G24":35,"G32":45,"G42":61,"G43":63}
        expected = {f"{l}__{g}__{v}.json" for l in LIBS for g in mapped for v in VARIANTS}
        assert set(names) == expected
        digest = hashlib.sha256(audit_raw).hexdigest()
        out.mkdir(parents=True, exist_ok=True)
        supported = 0
        for g, d in contrasts.items():
            assert d["tiles"] == mapped[g]["tiles"] and d["plotted"] == mapped[g]["spots"]
            assert d["state"] in ("SUPPORTED", "INSUFFICIENT_COMMON_SUPPORT")
            available = d["state"] == "SUPPORTED"
            supported += available
            payload = {"id":g,"tiles":d["tiles"],"state":d["state"],"libraries":{}}
            if single:
                payload["support"] = {k:d[k] for k in ("common_pos","common_neg","common_strata")}
            for l in LIBS:
                payload["libraries"][l] = {}
                for v in VARIANTS:
                    p = json.loads(z.read(names[f"{l}__{g}__{v}.json"]))
                    m = p["meta"]
                    assert (m["collection"],m["group"],m["variant"],m["support_audit_sha256"]) == (l,g,v,digest)
                    assert m["version"] == "1.1.11" and m["permutations"] == 5000
                    if single:
                        assert m["weight"] == 1.0 and m["seed"] == 20261205
                    a = p["result"]
                    ts = {r["Term"] for r in a}
                    assert len(ts) == len(a) and ts == {t for t,x in p["coverage"].items() if x["status"] == "TESTED"}
                    if not available:
                        assert not a and p["status"] == d["state"]
                        continue
                    assert p["status"] == "TESTED" and p["n_ranked"] == d[v]["n_genes"]
                    prefix = "full" if v == "full" else "common"
                    rows = []
                    for r in a:
                        term = r["Term"]
                        if l == "canonical" and term.startswith(WITHHELD):
                            continue
                        nums = [r[k] for k in ("NES","NOM p-val","FDR q-val")]
                        assert all(n is None or math.isfinite(n) for n in nums)
                        rows.append([term,*nums,r["Tag %"]])
                    rows.sort(key=lambda r:(r[3] if r[3] is not None else 2,-abs(r[1] or 0),r[0]))
                    payload["libraries"][l][v] = {"pos":d[prefix+"_pos"],"neg":d[prefix+"_neg"],
                        "ranked":p["n_ranked"],"tested":len(a),"rows":rows}
                    if single:
                        payload["libraries"][l][v]["ties"] = d[v]["n_tied_scores"]
            body=json.dumps(payload,ensure_ascii=False,separators=(",",":"),allow_nan=False).encode()
            (out/f"c104-acc-gsea-{g}.txt").write_bytes(base64.b64encode(gzip.compress(body,mtime=0)))
        assert supported == (5 if single else 12)

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for option in ("archive","manifest","out"):
        parser.add_argument(option,type=Path)
    parser.add_argument("--scope", choices=("pairs","unmerged"), default="pairs")
    args=parser.parse_args()
    emit(args.archive,args.manifest,args.out,args.scope)
