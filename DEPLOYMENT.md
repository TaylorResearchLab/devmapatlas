# DevMap front page

Open `docs/index.html` to preview the page locally. The page has no build
step, network dependency, account requirement or analytics. The gene search
indexes the two pinned public releases only. The full heart atlas is a
separate deployment and is not included in this preview.

## Public source files

- [DevMap-CHD 2026.09.08](https://doi.org/10.5281/zenodo.22934496):
  `genes.tsv` SHA-256 `523cd288c68608d4c1e277930685666895cfb5fd002ee99705e9a5b21caed43c`.
- [DevMap-NCC v1](https://doi.org/10.5281/zenodo.24971577):
  `DevMap-NCC_cardiac_atlas_subset.gmt` SHA-256 `6bc04cf7bf3b72d1431b0d75a3f9a6247d2df59cb5d17adcf4d427ec75b659ec`.
- Logo: project-provided PNG, the same design used by the DevMap Zenodo
  community. The supplied image bytes are unmodified.
- The search index includes derived CC0 gene identifiers from DevMap-CHD
  and CC BY 4.0 module memberships from DevMap-NCC. Keep the citations
  with the index. No claims of gene-disease validity are inferred.

```sh
python3 build_release_index.py --chd genes.tsv \
  --ncc DevMap-NCC_cardiac_atlas_subset.gmt --out docs/assets/releases.js
node test-home.cjs
```

The smoke test needs Playwright and Chromium. Optionally set CHROMIUM_BIN
if using an existing browser executable.

## GitHub Pages launch

This dedicated repository stages the static site in `docs/`. Once the project custom domain `devmapatlas.org` is ready, the branch publishing source is `main` and `/docs`. The existing TaylorResearchLab organization Pages site and its custom domain are separate; leave them unchanged.

Verify the new domain on the organization, set the project-level custom domain, then point the registrar’s DNS at GitHub Pages and enforce HTTPS. The repo does not yet configure Pages or a custom domain.
