# devmapatlas
The public site is in `docs/` and uses GitHub Pages without Jekyll.
After regenerating or adding top-level pages, run `python scripts/sync_site_header.py`
to apply the shared header. Run it with `--check` to detect drift.


## Gene profiles

Homepage search and the functional collection links open a shareable gene profile
in a new tab. The static gene catalog covers approved HGNC symbols and HGNC
identifiers, plus symbols found in the published community pages and release lists.
The gene catalog contains public identifiers and community assignments only.
Missing tissue, age or disease evidence is explicitly labeled as not indexed.
Cranley detection reuses the existing published spot-count summaries on demand.

To refresh the checked-in catalog from the
[HGNC complete-set TSV](https://www.genenames.org/download/) (CC0) and current
community pages, run `python scripts/build_gene_catalog.py hgnc_complete_set.txt`.
The generated catalog records the SHA-256 of the input TSV.

### Gene locations

The gene profile distinguishes spot detection from gene community assignment.
Cranley uses the published DevMap niche-by-PCW aggregates. Leshem uses the
CELLxGENE spatial capture D1 only (12 PCW); source annotation categories are
shown as spatial annotations, not inferred anatomical niches. For Gopee face
and abdomen and the skin-focused subset of Zhang limb, a spot is counted in
a microenvironment only if its leading Gopee weight is greater than 1.25 times
its runner-up. For Zhang these are projected Gopee weights, not native Zhang
labels. Only groups and captures listed in the corresponding DevMap atlas
view are indexed. Detected means nonzero raw counts in a qualifying spot.
These are descriptive fractions, not tissue specificity tests.

To reproduce non-Cranley detection assets with Python, NumPy, SciPy and h5py:

```sh
python scripts/build_location_detection.py \
  --gopee-data /path/to/filtered-visium-files \
  --gopee-weights /path/to/matched-gopee-weights.tsv \
  --limb-data /path/to/zhang-raw-h5ad-files \
  --limb-join /path/to/audited-limb-barcode-join.tsv \
  --leshem-d1 /path/to/leshem-D1.h5ad
```

The output contains Ensembl IDs, annotation-level detection numerator and
denominator, and input hashes. No per-spot counts, source weights, barcodes
or coordinates are published. Lázár does not yet have a gene-by-niche
detection index. Results link to the corresponding atlas selection, not to
spot overlays.
