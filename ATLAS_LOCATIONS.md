# Atlas location data contract

This pilot separates gene identity, curated **gene-set membership**, and measured **atlas observations**. It does not publish the working atlas data or change the live search.

## Add an atlas release

Create a local input directory containing `dataset.json` and `observations.tsv`. Each release needs a stable dataset ID, source version and public source URL, reuse terms, species, assay, analysis version and method link. The schema admits human spatial and dissociated records tagged with the source assay; it does not convert ages, harmonize native regions automatically, or pool evidence across incompatible assays.

The TSV columns are defined in `COLS` in the builder. Use an authoritative HGNC or stable Ensembl gene ID and preserve the exact source symbol, original age label, tissue, native region or cell type, and observation scope. Fill an ontology ID only for a reviewed mapping. Source section is optional and must use a publicly defined identifier when provided. Multiple score types can coexist, but their values must not be compared across methods by default. Use separate nonnumeric states for detected, not detected, not scored, or not assayed; never turn missing into zero.

```sh
python3 -m unittest -v test_atlas_locations.py
python3 build_atlas_locations.py --dataset exports/cranley --dataset exports/lazar --out locations.json
```

The input paths above are examples; no observations are bundled. The builder validates before writing and replaces output atomically. Keep one active input version per dataset, and regenerate from the complete set of approved inputs when adding or refreshing one. An explicit `publication: approved` guard is checked at build time; it records a release decision and does not itself authorize public reuse. Final publishing should require an approved public source manifest plus a tested diff. The generated JSON is deterministic and keyed by gene ID so the UI can later fetch evidence independently of gene-set membership.

The prototype is not yet wired to Pages. For the first live release, validate the source export and data rights, check symbols and named evidence examples, and display a separate **Where it’s observed** section showing atlas, tissue, age, native region or cell type, and what was measured. Partition the index by gene if it outgrows an efficient single download.
