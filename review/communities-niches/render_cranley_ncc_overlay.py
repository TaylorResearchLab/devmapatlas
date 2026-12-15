#!/usr/bin/env python3
"""Render the DevMap-NCC union on the frozen Cranley niche-profile gene UMAP.

Inputs: docs/cranley-communities.html and docs/assets/cranley-ncc.js from
DevMapAtlas commit ee780b37f751cd078ce80b83d713e4669e626863.
Usage: python render_cranley_ncc_overlay.py HTML NCC_JS output.png
"""
import argparse
import json
from pathlib import Path
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("html", "ncc_js", "out"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    pattern = r'id="cluster">(.*?)</script>'
    points = json.loads(re.search(pattern, args.html.read_text(), re.S)[1])["points"]
    payload = args.ncc_js.read_text().partition("=")[2].strip().removesuffix(";")
    data = json.loads(payload)
    union = set().union(*(rows[0]["hits"] for rows in data["groups"].values()))
    ncc = [p for p in points if p[0] in union]
    other = [p for p in points if p[0] not in union]
    left = sum(p[0] in union for p in sorted(points, key=lambda p: p[1])[:len(points)//4])
    if len({p[0] for p in points}) != len(points) or (len(points), len(union), len(ncc), left) != (13237, 137, 137, 89):
        raise ValueError("Coordinate table or membership differs from the frozen overlay")
    fig, ax = plt.subplots(figsize=(9, 6), layout="constrained")
    for group, color, label, alpha in (
        (other, "#b1bbc5", "Other atlas genes (13,100)", .38),
        (ncc, "#642782", "DevMap-NCC (137)", .93),
    ):
        ax.scatter([p[1] for p in group], [p[2] for p in group], s=9,
                   c=color, alpha=alpha, linewidths=0, label=label)
    ax.set_aspect("equal")
    ax.invert_yaxis()  # Preserve orientation of the original web canvas.
    ax.set(xticks=[], yticks=[], xlabel="UMAP 1", ylabel="UMAP 2")
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("DevMap-NCC on the Cranley cardiac-niche gene UMAP", loc="left",
                 fontweight="bold", fontsize=15, pad=15)
    ax.legend(loc="upper right", frameon=False, markerscale=1.5)
    fig.text(.98, .013, "Each dot is a gene. Coordinates from cardiac niche expression profiles.",
             ha="right", fontsize=9, color="#374151")
    fig.savefig(args.out, dpi=220)
    print(f"{len(ncc)} of {len(points)} genes highlighted; {left} in the leftmost quarter")

if __name__ == "__main__":
    main()
