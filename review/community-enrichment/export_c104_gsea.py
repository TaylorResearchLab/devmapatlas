"""Package the archived C104 Reactome GSEA contrasts for the DevMap viewer."""
import argparse
import base64
import gzip
import csv
import hashlib
import json
import math
from pathlib import Path

PINS = {
    "SOM_nodes_Reactome_GSEA_all.tsv": "8ad57c0879c6577ee3c7dd3f8768496fda3ac93002f4f9f61105805eda1ab6b6",
    "contrast_support.tsv": "7f5adbf92bd2459087bd9bf8c098df96102a2042d837d65b111b2168ffc72ff9",
}

def archive(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != PINS[path.name]:
        raise ValueError(f"Input checksum mismatch: {path.name}")
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive_dir", type=Path)
    p.add_argument("output_dir", type=Path)
    args = p.parse_args()
    rows = archive(args.archive_dir / "SOM_nodes_Reactome_GSEA_all.tsv")
    supports = archive(args.archive_dir / "contrast_support.tsv")
    if len(rows) != 7547 or len(supports) != 5:
        raise ValueError("Unexpected archived coverage")
    seen = set()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for node in range(3):
        contrast = f"node{node}_vs_other_GV"
        choices = {contrast, "node0_vs_nodes1and2"} if node == 0 else {contrast}
        groups = {}
        for row in rows:
            c, v, term = row["contrast"], row["variant"], row["Term"]
            if c not in choices:
                continue
            if not term.startswith("REACTOME_") or (c, v, term) in seen:
                raise ValueError("Bad or duplicate archived term")
            seen.add((c, v, term))
            nes, q = float(row["NES"]), float(row["FDR q-val"])
            if not math.isfinite(nes) or not 0 <= q <= 1:
                raise ValueError(f"Invalid test scores for {term}")
            groups.setdefault(c+"__"+v, []).append([term,nes,q,row["Tag %"]])
        for group in groups.values():
            group.sort(key=lambda row: (row[2],-abs(row[1]),row[0]))
        selected = {r["contrast"]:r for r in supports if r["contrast"] in choices}
        if len(groups) != len(choices)*2 or {x["state"] for x in selected.values()} != {"SUPPORTED"}:
            raise ValueError("Contrast support mismatch")
        data = {"support": selected,"groups": groups}
        path=args.output_dir / f"c104-som-reactome-{node}.txt"
        payload=(json.dumps(data,separators=(",",":"))+"\n").encode("utf-8")
        path.write_bytes(base64.b64encode(gzip.compress(payload,mtime=0)))
    if len(seen) != len(rows):
        raise ValueError("Unexpected unexported rows")

if __name__ == "__main__":
    main()
