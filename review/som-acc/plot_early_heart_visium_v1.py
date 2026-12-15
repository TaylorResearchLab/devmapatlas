#!/usr/bin/env python3
"""UseCase1: early-heart Visium gene maps extending the accepted ToF source methods.

Scientific contract: identical YAML -> manifest -> log_h5ad X resolution; raw values preserved.\n"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata
import yaml

EXPECTED_SECTIONS = {
    "HCAHeartST13162332": {"donor": "C104", "pcw_label": "4 PCW", "pcw_numeric": 4.0, "n_spots": 413, "n_regions": 8},
    "HCAHeartST11605167": {"donor": "C92", "pcw_label": "5 PCW", "pcw_numeric": 5.0, "n_spots": 692, "n_regions": 17},
    "HCAHeartST11605168": {"donor": "C92", "pcw_label": "5 PCW", "pcw_numeric": 5.0, "n_spots": 639, "n_regions": 16},
}
SECTION_ORDER = list(EXPECTED_SECTIONS)

GRAY_BLUE = ["#D9D9D9", "#B7BCC3", "#8E9FB2", "#5C84BF", "#2B6CB0", "#0B4FB3"]
EXPR_CMAP = LinearSegmentedColormap.from_list("tof_gray_blue", GRAY_BLUE, N=256)

PANEL_GROUPS = {
    "core_transcription_factor": ["NKX2-5","GATA4","GATA5","GATA6","TBX1","TBX5","ZFPM2","FOXC1","FOXC2"],
    "signaling_pathway": ["NOTCH1","JAG1","FLT4","KDR","NFATC1","PTPN11","PDGFRA","SMAD2","SMAD4"],
    "structural_candidate": ["MYH6","MEIS2","SOX11","FLRT2","FKBP10","MST1R","GNE","PUF60","DVL3"],
}

REGION_DISPLAY_GROUPS = {
    "Great vessel": {"Great vessel"},
    "Valve": {"Aortic valve", "AV valves"},
    "Adventitia": {"Adventitia - Coronary"},
    "Epicardium": {"Epicardium"},
    "Endocardium": {"Endocardium - Ventricular", "Endocardium - Atrial"},
    "Atrium": {"Atrium - Left", "Atrium - Right"},
    "Myocardium / conduction": {
        "Ventricle - Compact - Left", "Ventricle - Compact - Right",
        "Ventricle - Trabeculated - Left", "Ventricle - Trabeculated - Right",
        "VCS - Proximal", "VCS - Distal", "AVnode", "SAnode",
    },
    "Cushion": {"Endocardial cusion"},
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def decode_array(arr: Any) -> np.ndarray | None:
    arr = np.asarray(arr)
    if arr.dtype.kind == "S":
        return np.array([x.decode("utf-8") for x in arr], dtype=object)
    if arr.dtype.kind == "U":
        return arr.astype(object)
    if arr.dtype.kind == "O":
        out = []
        for x in arr:
            if isinstance(x, (bytes, np.bytes_)):
                out.append(x.decode("utf-8"))
            else:
                out.append(str(x))
        return np.array(out, dtype=object)
    return None


def read_1d_column(group: h5py.Group, key: str) -> np.ndarray | None:
    if key not in group:
        return None
    obj = group[key]
    if isinstance(obj, h5py.Dataset):
        if obj.ndim != 1:
            return None
        decoded = decode_array(obj[()])
        if decoded is not None:
            return decoded
        return np.asarray(obj[()])
    if isinstance(obj, h5py.Group) and "codes" in obj and "categories" in obj:
        codes = np.asarray(obj["codes"][()])
        cats = decode_array(obj["categories"][()])
        if cats is None:
            return None
        vals = np.empty(len(codes), dtype=object)
        vals[:] = ""
        valid = (codes >= 0) & (codes < len(cats))
        vals[valid] = cats[codes[valid]]
        return vals
    return None


def list_1d_columns(group: h5py.Group) -> dict[str, np.ndarray]:
    out: dict[str, np.ndarray] = {}
    for key in group.keys():
        vals = read_1d_column(group, key)
        if vals is not None:
            out[key] = vals
    return out


def config_value(cfg: dict[str, Any], *path: str) -> Any:
    cur: Any = cfg
    for p in path:
        if not isinstance(cur, dict) or p not in cur:
            return None
        cur = cur[p]
    return cur


def candidate_names(value: Any, fallbacks: list[str]) -> list[str]:
    vals: list[str] = []
    if isinstance(value, str):
        vals.append(value)
    elif isinstance(value, (list, tuple)):
        vals.extend(str(x) for x in value)
    for f in fallbacks:
        if f not in vals:
            vals.append(f)
    return vals


def resolve_column(columns: dict[str, np.ndarray], candidates: list[str], label: str, required: bool = True):
    for cand in candidates:
        leaf = str(cand).split("/")[-1]
        for key in (str(cand), leaf):
            if key in columns:
                return key, columns[key]
    if required:
        raise RuntimeError(f"Could not resolve required {label}; candidates={candidates}; available={sorted(columns)}")
    return None, None


def read_matrix_x(h5: h5py.File) -> sparse.csr_matrix:
    if "X" not in h5:
        raise RuntimeError("H5AD missing /X")
    x = h5["X"]
    if isinstance(x, h5py.Dataset):
        arr = np.asarray(x[()])
        if arr.ndim != 2:
            raise RuntimeError("Dense /X is not 2D")
        return sparse.csr_matrix(arr)
    if not isinstance(x, h5py.Group):
        raise RuntimeError("Unsupported /X object")
    for req in ("data", "indices", "indptr"):
        if req not in x:
            raise RuntimeError(f"Sparse /X missing {req}")
    data = np.asarray(x["data"][()])
    indices = np.asarray(x["indices"][()])
    indptr = np.asarray(x["indptr"][()])
    shape = tuple(int(v) for v in x.attrs.get("shape", ()))
    if len(shape) != 2 and "shape" in x:
        shape = tuple(int(v) for v in np.asarray(x["shape"][()]))
    if len(shape) != 2:
        raise RuntimeError("Could not resolve sparse /X shape")
    enc_raw = x.attrs.get("encoding-type", "csr_matrix")
    enc = enc_raw.decode("utf-8") if isinstance(enc_raw, bytes) else str(enc_raw)
    if "csc" in enc.lower():
        return sparse.csc_matrix((data, indices, indptr), shape=shape).tocsr()
    return sparse.csr_matrix((data, indices, indptr), shape=shape)


def resolve_manifest(config_path: Path, cfg: dict[str, Any]) -> Path:
    raw = config_value(cfg, "inputs", "dataset_manifest")
    if raw is None:
        raise RuntimeError("Canonical YAML lacks inputs.dataset_manifest; superseded v1 parsing is prohibited")
    p = Path(str(raw))
    if not p.is_absolute():
        p = (config_path.parent / p).resolve()
    return p


def resolve_path(raw: str, base: Path) -> Path:
    p = Path(str(raw))
    return p if p.is_absolute() else (base / p).resolve()


def feature_symbol_resolution(h5: h5py.File, requested: list[str], cfg: dict[str, Any]):
    if "var" not in h5:
        raise RuntimeError("H5AD missing /var")
    varcols = list_1d_columns(h5["var"])
    configured = candidate_names(
        config_value(cfg, "metadata", "gene_symbol"),
        ["gene_symbol", "gene_symbols", "symbol", "feature_name", "features", "_index"],
    )
    req = set(requested)
    scored = []
    for key, vals in varcols.items():
        up = np.array([str(v).upper() for v in vals], dtype=object)
        score = int(sum(v in req for v in up))
        configured_bonus = 1 if key in configured else 0
        scored.append((score, configured_bonus, key, vals, up))
    if not scored:
        raise RuntimeError("No decodable 1D /var columns")
    scored.sort(key=lambda z: (-z[0], -z[1], z[2]))
    score, _, field, vals, up = scored[0]
    if score != len(req):
        missing = [g for g in requested if np.sum(up == g) == 0]
        raise RuntimeError(f"Feature symbol field {field} matched {score}/{len(req)} requested genes; missing={missing}")
    mapping: dict[str, int] = {}
    for g in requested:
        idx = np.flatnonzero(up == g)
        if len(idx) != 1:
            raise RuntimeError(f"Gene {g} exact matches in {field}: {len(idx)}")
        mapping[g] = int(idx[0])
    return field, vals, mapping


def find_spatial(h5: h5py.File, cfg: dict[str, Any], n_obs: int):
    if "obsm" not in h5:
        raise RuntimeError("H5AD missing /obsm")
    obsm = h5["obsm"]
    cands = []
    for p in [
        config_value(cfg, "analysis", "spatial_key"),
        config_value(cfg, "analysis", "spatial_candidates"),
        config_value(cfg, "metadata", "spatial"),
    ]:
        cands.extend(candidate_names(p, []))
    cands.extend(["spatial", "X_spatial"])
    seen = set()
    for c in cands:
        if c in seen:
            continue
        seen.add(c)
        if c in obsm and isinstance(obsm[c], h5py.Dataset):
            a = np.asarray(obsm[c][()])
            if a.ndim == 2 and a.shape[0] == n_obs and a.shape[1] >= 2:
                return c, a[:, :2].astype(float)
    for key, obj in obsm.items():
        if isinstance(obj, h5py.Dataset):
            a = np.asarray(obj[()])
            if a.ndim == 2 and a.shape[0] == n_obs and a.shape[1] >= 2:
                return key, a[:, :2].astype(float)
    raise RuntimeError("No suitable /obsm spatial coordinate matrix found")



# UseCase1 fixed candidate sets. Human PCDHG gamma cluster: 12 A + 7 B + 3 C.
NON_PCDHG = ["LZTR1", "POGZ", "FAM76A", "PELO", "CIC", "IREB2"]
PCDHG = (
    [f"PCDHGA{i}" for i in range(1, 13)]
    + [f"PCDHGB{i}" for i in range(1, 8)]
    + ["PCDHGC3", "PCDHGC4", "PCDHGC5"]
)
REQUESTED = NON_PCDHG + PCDHG
assert len(PCDHG) == 22 and len(set(REQUESTED)) == 28

SECTION_LABELS = {
    "HCAHeartST13162332": "4 PCW · C104",
    "HCAHeartST11605167": "5 PCW · C92 / 167",
    "HCAHeartST11605168": "5 PCW · C92 / 168",
}


def resolve_usecase_features(h5: h5py.File, cfg: dict) -> tuple[str, dict, int]:
    """Use exact unique symbols; retain missing features explicitly."""
    if "var" not in h5:
        raise RuntimeError("H5AD has no /var")
    varcols = list_1d_columns(h5["var"])
    configured = candidate_names(config_value(cfg, "metadata", "gene_symbol"), [
        "gene_symbol", "gene_symbols", "symbol", "feature_name",
        "features", "_index",
    ])
    options = []
    for field, values in varcols.items():
        up = np.asarray([str(x).strip().upper() for x in values], dtype=object)
        hits = len(set(up) & set(REQUESTED))
        preference = configured.index(field) if field in configured else 999
        options.append((-hits, preference, field, up))
    if not options:
        raise RuntimeError("No interpretable one-dimensional var symbol columns")
    options.sort(key=lambda r: (r[0], r[1], r[2]))
    _, _, field, symbols = options[0]
    if not (set(symbols) & set(REQUESTED)):
        raise RuntimeError("No requested genes found in any H5AD symbol field")
    mapping = {}
    for gene in REQUESTED:
        matches = np.flatnonzero(symbols == gene)
        if len(matches) > 1:
            raise RuntimeError(f"Ambiguous duplicate exact symbol {gene} in {field}")
        mapping[gene] = int(matches[0]) if len(matches) == 1 else None
    return field, mapping, len(symbols)


def plot_spots(ax, section: pd.DataFrame, gene: str, vmax: float,
               title: str, point_size: float = 9.0) -> bool:
    values = section[gene].to_numpy(dtype=float)
    present = bool(np.isfinite(values).all())
    x = section["spatial_x"].to_numpy(float)
    y = section["spatial_y"].to_numpy(float)
    if not present:
        ax.scatter(x, y, s=point_size, color="#E0E0E0", linewidths=0,
                   rasterized=True)
        ax.text(.5, .07, "Absent from H5AD", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=8, color="#555555")
    elif np.max(values) <= 0:
        ax.scatter(x, y, s=point_size, color=EXPR_CMAP(0.0), linewidths=0,
                   rasterized=True)
        ax.text(.5, .07, "No positive expression", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=7.5, color="#555555")
    else:
        ax.scatter(x, y, c=values, s=point_size, cmap=EXPR_CMAP,
                   vmin=0, vmax=vmax, linewidths=0, rasterized=True)
    # Reuse Visium spatial geometry with a consistent coordinate frame.
    dx = max(float(np.ptp(x)), 1.0)
    dy = max(float(np.ptp(y)), 1.0)
    ax.set_xlim(float(x.min() - .04 * dx), float(x.max() + .04 * dx))
    ax.set_ylim(float(y.max() + .04 * dy), float(y.min() - .04 * dy))
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title(title, fontsize=8.5, pad=5)
    return present


def pooled_scale(spot: pd.DataFrame, gene: str) -> tuple[float, int]:
    value = spot[gene].to_numpy(float)
    pos = value[np.isfinite(value) & (value > 0)]
    if len(pos) == 0:
        return 1.0, 0
    return float(np.quantile(pos, 0.99)), int(len(pos))


def plot_single(spot: pd.DataFrame, gene: str, vmax: float, output: Path,
                dpi: int) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.25))
    for ax, sid in zip(axes, SECTION_ORDER):
        d = spot[spot["sample_id"] == sid]
        plot_spots(ax, d, gene, vmax, SECTION_LABELS[sid], point_size=11)
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    sm = ScalarMappable(norm=Normalize(0, vmax), cmap=EXPR_CMAP)
    sm.set_array([])
    cb = fig.colorbar(sm, ax=axes.ravel().tolist(), fraction=.020, pad=.018)
    cb.set_label("log1p normalized expression", fontsize=9)
    cb.ax.tick_params(labelsize=8)
    fig.suptitle(gene, fontsize=16)
    fig.subplots_adjust(top=.82, bottom=.08, left=.04, right=.90, wspace=.06)
    fig.savefig(output, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def pcdhg_plate(spot: pd.DataFrame, genes: list[str], scales: dict,
                output: Path, dpi: int, side_by_side: bool) -> None:
    """All 22 genes: two 3-section blocks/row; optional 11-gene detail plates."""
    blocks = 2 if side_by_side else 1
    nrows = (len(genes) + blocks - 1) // blocks
    ncols = 3 * blocks
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(8.9 * blocks, 2.12 * nrows + 1.0),
                             squeeze=False)
    for k, gene in enumerate(genes):
        row, block = divmod(k, blocks)
        for j, sid in enumerate(SECTION_ORDER):
            ax = axes[row, block * 3 + j]
            d = spot[spot["sample_id"] == sid]
            title = SECTION_LABELS[sid]
            if j == 0:
                title = gene + " | " + title
            plot_spots(ax, d, gene, scales[gene], title, point_size=4.8)
            if j == 2:
                ax.text(1.0, -.025, f"0–{scales[gene]:.3g}",
                        transform=ax.transAxes, ha="right", va="top",
                        fontsize=7, color="#384C5D")
    for k in range(len(genes), nrows * blocks):
        row, block = divmod(k, blocks)
        for j in range(3):
            axes[row, block * 3 + j].axis("off")
    fig.suptitle("PCDHG gamma cluster: early human heart spatial expression",
                 fontsize=17, y=.997)
    fig.text(.5, .008,
             "Scale: 0 to the gene-specific pooled 99th percentile of positive "
             "log1p expression, held fixed across all three sections",
             ha="center", fontsize=9)
    fig.subplots_adjust(left=.018, right=.985, top=.97, bottom=.035,
                        hspace=.38, wspace=.08)
    fig.savefig(output, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--dpi", default=240, type=int)
    args = ap.parse_args()
    cfg_path = args.config.resolve()
    out = args.outdir.resolve()
    if out.exists():
        ap.error(f"Refusing to overwrite existing output directory: {out}")
    if args.dpi < 100 or args.dpi > 400:
        ap.error("--dpi must be 100–400")
    cfg = yaml.safe_load(cfg_path.read_text())
    manifest_path = resolve_manifest(cfg_path, cfg)
    manifest = pd.read_csv(manifest_path, sep="\t", dtype=str)
    if "log_h5ad" not in manifest.columns:
        raise RuntimeError("Source manifest missing log_h5ad column")
    sources = list(dict.fromkeys(str(resolve_path(raw, manifest_path.parent))
                                 for raw in manifest["log_h5ad"].dropna()))
    if not sources:
        raise RuntimeError("No H5AD source files resolved from canonical manifest")

    sample_names = candidate_names(config_value(cfg, "metadata", "sample"),
                                   ["sample_id", "sample", "section_id"])
    donor_names = candidate_names(config_value(cfg, "metadata", "donor"),
                                  ["donor_id", "donor"])
    region_names = candidate_names(config_value(cfg, "analysis", "region_column"),
                                   ["region", "region_label", "fine_region"])
    spot_frames = []
    inventory = []
    feature_inventory = []
    for path in sources:
        h5ad = Path(path)
        if not h5ad.is_file():
            raise RuntimeError(f"Missing source log H5AD: {h5ad}")
        with h5py.File(h5ad, "r") as h5:
            x = read_matrix_x(h5)
            obs = list_1d_columns(h5["obs"])
            sample_field, samples = resolve_column(obs, sample_names, "section")
            donor_field, donors = resolve_column(obs, donor_names, "donor")
            region_field, regions = resolve_column(obs, region_names, "region")
            spatial_field, coords = find_spatial(h5, cfg, x.shape[0])
            symbol_field, fmap, n_var = resolve_usecase_features(h5, cfg)
            if x.shape[0] != len(samples) or x.shape[1] != n_var:
                raise RuntimeError("X/obs/var dimensionality mismatch")
            mask = np.asarray(obs.get("in_tissue", np.ones(x.shape[0])))
            if len(mask) != x.shape[0]:
                raise RuntimeError("in_tissue vector has wrong length")
            sample_str = np.array([str(v) for v in samples])
            for sid in SECTION_ORDER:
                indices = np.flatnonzero((sample_str == sid) & (mask.astype(float) > 0))
                if len(indices) == 0:
                    continue
                expected = EXPECTED_SECTIONS[sid]
                if len(indices) != expected["n_spots"]:
                    raise RuntimeError(f"{sid}: wrong spot count {len(indices)}")
                donor_set = {str(v) for v in np.asarray(donors)[indices]}
                if donor_set != {expected["donor"]}:
                    raise RuntimeError(f"{sid}: donor mismatch: {donor_set}")
                region_vals = np.asarray(regions)[indices].astype(str)
                if len(set(region_vals)) != expected["n_regions"]:
                    raise RuntimeError(f"{sid}: wrong native-region count")
                available = [g for g in REQUESTED if fmap[g] is not None]
                cols = [fmap[g] for g in available]
                subset = x[indices, :][:, cols]
                if sparse.issparse(subset):
                    subset = subset.toarray()
                subset = np.asarray(subset, float)
                if not np.isfinite(subset).all() or np.any(subset < 0):
                    raise RuntimeError(f"{sid}: invalid log1p-normalized expression values")
                frame = pd.DataFrame(subset, columns=available)
                for missing in set(REQUESTED) - set(available):
                    frame[missing] = np.nan
                frame.insert(0, "region_label", region_vals)
                frame.insert(0, "spatial_y", coords[indices, 1].astype(float))
                frame.insert(0, "spatial_x", coords[indices, 0].astype(float))
                frame.insert(0, "sample_id", sid)
                spot_frames.append(frame)
                inventory.append({
                    "sample_id": sid, "donor_id": expected["donor"],
                    "n_spots": len(indices), "n_regions": len(set(region_vals)),
                    "log_h5ad": path, "sample_field": sample_field,
                    "donor_field": donor_field, "region_field": region_field,
                    "spatial_field": spatial_field, "symbol_field": symbol_field,
                })
                for g in REQUESTED:
                    v = frame[g].to_numpy(float)
                    feature_inventory.append({
                        "sample_id": sid, "donor_id": expected["donor"],
                        "gene_symbol": g,
                        "class": "PCDHG" if g in PCDHG else "Other",
                        "feature_index": fmap[g] if fmap[g] is not None else "",
                        "feature_status": "present_unique" if fmap[g] is not None else "absent_from_var",
                        "n_detected_spots": int(np.sum(np.isfinite(v) & (v > 0))),
                        "mean_expression": float(np.nanmean(v)) if fmap[g] is not None else np.nan,
                        "detection_fraction": float(np.sum(v > 0) / len(v))
                        if fmap[g] is not None else np.nan,
                    })
    if not spot_frames:
        raise RuntimeError("None of the three accepted sections resolved from source")
    keys = [f["sample_id"].iloc[0] for f in spot_frames]
    if sorted(keys) != sorted(SECTION_ORDER) or len(keys) != 3:
        raise RuntimeError(f"Sections absent or duplicated: {keys}")
    spot = pd.concat(spot_frames, ignore_index=True)
    if len(spot) != 1744:
        raise RuntimeError(f"Accepted total spot count is 1744, saw {len(spot)}")

    # Write only after all source checks pass. Never overwrite accepted outputs.
    out.mkdir(parents=True, exist_ok=False)
    (out / "single_gene_maps").mkdir()
    (out / "PCDHG").mkdir()
    spot.to_csv(out / "usecase1_spot_expression.tsv.gz", sep="\t",
                index=False, compression="gzip")
    info = pd.DataFrame(feature_inventory)
    scale_rows = []
    scales = {}
    for g in REQUESTED:
        vmax, positive = pooled_scale(spot, g)
        scales[g] = vmax
        scale_rows.append({
            "gene_symbol": g, "positive_spots_pooled": positive,
            "vmin": 0.0, "vmax_pooled_positive_p99": vmax,
            "scale_status": "positive" if positive > 0 else "no_positive_expression_or_absent",
        })
    scale = pd.DataFrame(scale_rows)
    info.to_csv(out / "usecase1_feature_detection_inventory.tsv", sep="\t", index=False)
    scale.to_csv(out / "usecase1_fixed_scales.tsv", sep="\t", index=False)
    pd.DataFrame(inventory).to_csv(out / "usecase1_source_inventory.tsv", sep="\t", index=False)
    for g in REQUESTED:
        destination = out / ("PCDHG" if g in PCDHG else "single_gene_maps") / f"visium_{g}_4_5_PCW.png"
        plot_single(spot, g, scales[g], destination, dpi=args.dpi)
    pcdhg_plate(spot, PCDHG, scales, out / "PCDHG/PCDHG_22_composite.png",
                dpi=args.dpi, side_by_side=True)
    pcdhg_plate(spot, PCDHG[:11], scales, out / "PCDHG/PCDHG_1_11_detail.png",
                dpi=args.dpi, side_by_side=False)
    pcdhg_plate(spot, PCDHG[11:], scales, out / "PCDHG/PCDHG_12_22_detail.png",
                dpi=args.dpi, side_by_side=False)
    missing = sorted(set(info.loc[info.feature_status == "absent_from_var", "gene_symbol"]))
    summary = {
        "status": "PASS" if not missing else "PARTIAL_FEATURE_COVERAGE",
        "analysis": "UseCase1 early-heart spatial maps; descriptive only",
        "sections": SECTION_ORDER,
        "donors": ["C104", "C92"],
        "n_accepted_spots": len(spot),
        "n_non_pcdhg_genes": len(NON_PCDHG),
        "n_pcdhg_expected": 22,
        "pcdhg_genes": PCDHG,
        "missing_requested_symbols": missing,
        "source_config": str(cfg_path),
        "source_config_sha256": sha256(cfg_path),
        "source_manifest": str(manifest_path),
        "source_manifest_sha256": sha256(manifest_path),
        "data_source": "YAML -> manifest -> log_h5ad -> X",
        "value_transformations": "none; plotted log1p normalized X",
        "scale": "per gene pooled positive p99, fixed across three sections",
    }
    (out / "usecase1_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out / "STATUS.txt").write_text("USECASE1_STATUS=" + summary["status"] + "\n")
    # Manifest covers all source tables and derived image files.
    files = sorted(p for p in out.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt")
    (out / "SHA256SUMS.txt").write_text("".join(
        f"{sha256(p)}  {p.relative_to(out)}\n" for p in files))
    print("USECASE1_STATUS=" + summary["status"])
    print("PCDHG_REQUESTED=22")
    print("PCDHG_PRESENT_ALL_SECTIONS=" + str(sum(
        info[info.gene_symbol == g].feature_status.eq("present_unique").all()
        for g in PCDHG)))
    print("MISSING=" + ",".join(missing))
    print("OUTPUT=" + str(out))


if __name__ == "__main__":
    main()
