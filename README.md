# FECD corneal deswelling

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25386688.svg)](https://doi.org/10.5281/zenodo.25386688)

Code and research data for *What limits corneal deswelling in Fuchs endothelial corneal dystrophy? A multiphasic analysis of stromal transport and endothelial fluid regulation*.

Authors: Yu Zhang, Yimeng Li, Shuting Wu, and Jieling Chen.

## Contents and evidence boundaries

- `src/cornea_model/`: constitutive laws, conservative FVM transient solver, independent steady BVP, eigenmode, sensitivity and identifiability tools.
- `data/`: frozen physical priors, literature-summary benchmarks and explicit mechanism study designs.
- `docs/`: mathematical specification and parameter provenance.
- `reports/`: archived aggregate outputs and independent Sobol replicate arrays; working PDE caches are excluded. Phase 2/3 directories retain historical concept protocols. **Final clinical protocol results are in `reports/phase3r/`**: Cieplucha 0/5/10/15/20 min; Wacker 2 h induction with 9% swelling anchor. The final corrected Sobol dataset is N=512, eight randomized replicates (20,480 archived PDE evaluations), identified by `corrected_sobol_N512_*.json` and `sobol_final.json`. Historical summaries and milestone status fields are retained verbatim, not current approval statements.
- `figures/` and `tables/`: final five figure sets and four tables, with their numerical source files.

Clinical curves were not digitized. Published summary statistics are distinguished from synthetic/mechanism parameters. Cieplucha's matched nonrandomized comparison is not interpreted as a causal drug effect. Third-party papers and extracted full text are not redistributed. This archive contains computational research outputs, not patient-level data or clinical treatment guidance.

## Install

Python >=3.11, NumPy >=2.0, SciPy, Matplotlib, pytest and Ruff are needed. From the repository root:

```sh
python -m venv .venv
.venv/bin/pip install -e .
```

The package metadata retains the original engineering version 0.0.0; the archival release is v1.0.0.

## Verify without rerunning simulations

```sh
FECD_ARCHIVE_ONLY=1 .venv/bin/pytest -v
.venv/bin/ruff check src tests
shasum -a 256 -c SHA256SUMS.txt
```

Archive mode runs algebraic and archived-output tests and explicitly skips numerical solver entry points. It is not a fresh validation of all historical numerical experiments. No PDE was rerun to prepare this release. The frozen prior SHA256 is `a3f1e01690414c25a305c31468c01870c6b3ab037b303dcef307229f31a2b511`.

To redraw the final figures directly from archived arrays (no PDE execution):

```sh
python reports/phase4r3/redraw.py
```

This overwrites figure exports and may change export timestamps/checksums. `reports/phase4r3/figure_source_hashes.json` specifies their complete numerical input closure. Table exports and their full-precision historical CSV sources are supplied alongside `reports/phase4r3/table_layout.json`.

## Optional numerical reproduction

The included original solver tests can be run without `FECD_ARCHIVE_ONLY`; they execute numerical integration. Scientific batch drivers in `reports/phase2r/run.py`, `reports/phase3/run.py` and `reports/phase3r/` expose the actual forward experiments. These are computationally expensive and create working caches; review their study designs and entry points before running. In particular, the corrected Sobol driver retains its original optional N=1024 branch, whereas the accepted archive stops at N=512. No claim of automatic one-command regeneration of excluded intermediate caches is made.

The original frozen prior and numerical JSON/NPZ files are byte-preserved; `SOURCE_INVENTORY.json` records source hashes. Only a local executable installation path in the provenance narrative has been replaced with a portable placeholder.

## License and citation

All original code and research data in this repository are licensed **CC BY 4.0**, as specified in `LICENSE`. Attribution is required. Literature citations identify third-party sources and do not relicense their articles. See `CITATION.cff` and the DOI-linked Zenodo archive associated with this release.

Version 1.0.0 archive: [10.5281/zenodo.25386688](https://doi.org/10.5281/zenodo.25386688). All versions: [10.5281/zenodo.25386687](https://doi.org/10.5281/zenodo.25386687). The v1.0.0 tag preserves the exact Zenodo snapshot; later citation-only changes on `main` do not alter that snapshot.
