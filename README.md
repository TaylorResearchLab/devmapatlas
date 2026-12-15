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
