# C104 unmerged SOM tile enrichment

This extension keeps the q80 grouping and the original results for tiles 0, 1 and 2 unchanged. `run_unmerged.py` reuses the paired run's ranking method and tests the 19 unmerged, unprotected tiles for common support against other spots within the same atlas-author anatomy and spatial component. Original tiles 0, 1 and 2 are excluded from both arms. The previously specified gate requires at least five comparable spots per arm across two or more strata. The five passing tiles are 18 (G14), 35 (G24), 45 (G32), 61 (G42), and 63 (G43). The rank stage checks the exact staged files and q80 manifest by SHA-256.

From the repository root, recreate the ranks from the exact archived stage, with a fresh output path:

```bash
OPENBLAS_NUM_THREADS=1 python review/som-acc/enrichment/run_unmerged.py \
  --stage /path/to/staged \
  --manifest docs/assets/c104-som-acc.json \
  --out "$HOME/C104_ACC_q80_unmerged_ranks"
```

Run the existing `review/full-enrichment/run.py` with those ranks and a separate output directory such as `C104_ACC_q80_unmerged_enrichment`. Reuse the same MSigDB 2026.1 Hallmark/Canonical/GO BP GMTs, DevMap-CHD release, and DevMap-NCC asset as for the paired run. GSEApy 1.1.11, 5,000 permutations, seed 20261205. Expect 190 panel records, up to 50 with pathway results and 140 explicit insufficient support records. GSEA FDR is within one ranking and library; the Full and Comparable rankings are a same-section sensitivity check.

Archive the rank audit and results for review before any public export. Do not publish the original ranks, licensed GMTs or leading-edge gene lists.
