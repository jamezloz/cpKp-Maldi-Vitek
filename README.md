# cpKp-Maldi-Vitek

Analysis code for *From routine identification to resistance prediction: reproducible MALDI-TOF MS biomarkers and machine learning classify carbapenemase-producing* Klebsiella pneumoniae *across spectral data types* (Martínez-Lozano et al.).

Spectra (peak lists, mzML files, manifest and processed matrices) are deposited in Zenodo: https://doi.org/10.5281/zenodo.22738864.

## Layout

```
00_paper1_metadata.R        data path and file-name parsing (edit DATA_BASE here)
annotate_biomarkers_uniprot.py   UniProt query used by the annotation (complete entries, ±10 Da)
annotate_candidates.py           annotation of Table 3 and Table S7 and decoy control, in one run
annotation/                      candidate masses annotated in Table S7
acquisition_confounder_control.py   acquisition period/configuration controls (Sections 2.6, 3.3)
scripts_txt/                peak-list (.txt) pipeline
scripts_raw/                mzML pipeline (MALDIquant, TopHat)
scripts_figures/            main-text and supplementary figures
scripts_supp/               CSV exports behind the supplementary tables
renv.lock, requirements.txt pinned R and Python environments
```

Scripts write to `resultados/TXT_modular/`, `resultados/RAW_modular/`, `resultados/PAPER_FIGURES/` and `resultados/PAPER_SUPP_TABLES/`, created on first run. Run everything from the repository root.

## Setup

1. Download and unzip the spectra from the Zenodo record, keeping the four folders `peaklists_siteA`, `peaklists_siteM`, `mzml_siteA`, `mzml_siteM`.
2. In `00_paper1_metadata.R` set `DATA_BASE` to the folder that contains those four folders. Strain, protocol, carbapenemase content, sequence type and replicate are parsed from the file names.
3. R: `renv::restore()` (R 4.5.2). Python: `pip install -r requirements.txt` (Python 3.13).

## Execution order

Peak-list dataset (`scripts_txt/`): `01` → `02` → `03`, `03b`, `03d` → `04` → `08` → `06c`, `06d`, `06e`, `06f` → `07d`, `07f` → `11` → `12` → `15` → `16` → `18` → `19` → `21` → `25` → `30`, `33` → `34` → `40` (needs the RAW objects as well) → `benchmark_conformal_txt.py`, `benchmark_dca_txt.py`.

RAW dataset (`scripts_raw/`): `17` → `01` → `02`, `02b` → `03` → `11` → `07` → `06d` → `24` → `23` → `13` → `12` → `15` → `26` → `28` → `31`, `32` → `35` → `benchmark_conformal_raw.py`, `benchmark_dca_raw.py`.

Then `annotate_candidates.py` (needs network access to the UniProt REST API), the `scripts_supp/build_*.R` exports, and the figures: `scripts_figures/32_fig_pcoa_main.R` (Figure 1), `36_fig2_final_hybrid.R` (Figure 2), `31_fig_shap_composite.R` (Figure 3), `genera_sfig_suplementario.R [N]` (Figures S1–S8).

`acquisition_confounder_control.py` reads the acquisition metadata stored in the spectra headers and runs directly on the unzipped Zenodo record: `python acquisition_confounder_control.py PATH_TO_SPECTRA`, where the folder holds the four spectra folders and `spectra_manifest.csv`.

`scripts_txt/30` and `33` repeat the CRKp/CSKp analyses within each site and test the acquisition period at Site M; `scripts_raw/31` covers charge-state pairs and `32` the strain-disjoint external validation (both use the pooled object written by `scripts_raw/15`).

`scripts_txt/11` gives the same-strain and between-strain distances of Section 3.3 at replicate level and `scripts_txt/34` repeats them at strain-protocol and strain level; `scripts_raw/35` gives the contrasts of the 11,184.7 Da peak against CSKp within each carbapenemase group (Section 3.4.1). and `scripts_txt/40` repeats the main analyses with partitions blocked by the base strain code (strains with a suffixed second entry, Sections 2.1 and 2.9).

Random seeds are fixed inside the scripts; the bootstrap and cross-validation loops (100–200 iterations) take from minutes to a few hours per script.

## Changes in v1.3.2

- `scripts_txt/34`: same-strain and between-strain cosine distances at the three aggregation levels of Section 2.6 (replicate, strain-protocol, strain). Its replicate level reproduces the corrected means of `scripts_txt/11`.
- `scripts_raw/35`: Cliff's delta of the 11,184.7 Da peak for each carbapenemase group against CSKp.
- The two acquisition sites are labelled `SITE_A` and `SITE_M` throughout, matching the `site` field of the Zenodo manifest; `scripts_raw/15` was renamed accordingly.

## Changes in v1.3.1

- `scripts_raw/15` and `scripts_txt/11`: spectra are indexed by site and file, not by file name alone. Several Site M files share their name with a Site A file, and indexing by name returned the Site A spectrum for them; the RAW external validation (`scripts_raw/31`, `32`) and the same-strain distances change accordingly.
- `annotate_biomarkers_uniprot.py`: only complete (non-fragment) UniProt entries are queried, with up to 500 results per window; `annotate_candidates.py` replaces `annotate_decoy_control.py`.
- `scripts_raw/26`: out-of-bag validation of the two-peak KPC panel.
- `scripts_txt/40`: sensitivity analysis for suffixed strain codes.

## Licence

MIT. Please cite the paper when using this code.
