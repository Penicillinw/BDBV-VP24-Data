# Tier-B Cross-Scale Flagship Upgrade Data & Code (`09_flagship_v2_202612/`)

- **Companion manuscript (*Scientific Reports*, Article v2, December 2026)**:
  *Cross-scale modelling of host interferon tone predicts cell-type-specific Bundibugyo virus VP24 antagonism costs*
- **Author**: Wenhao Huang (ORCID `0009-0005-7064-2038`), Nanning No.3 High School, Nanning, Guangxi, China
- **Release**: `v2.0.0` (2026-12-28) — additive extension preserving all 523 v1.1.0 files (`00_index_and_metadata/`–`08_out_of_scope_and_superseded/`) untouched
- **Companion software**: [`antagcost` v2.0.1](https://github.com/Penicillinw/antagcost/releases/tag/v2.0.1) · Zenodo version DOI [`10.5281/zenodo.25706314`](https://doi.org/10.5281/zenodo.25706314) · Concept DOI [`10.5281/zenodo.25439193`](https://doi.org/10.5281/zenodo.25439193)
- **Contents of this directory**: 372 derived tables, preregistration files, phylogenetic/surveillance/BOED outputs, and scripts (~24.66 MB)

## Directory Map

| Subdirectory | Contents & Provenance |
|---|---|
| `wp0_audit/` | Frozen preregistration plan (`WP3_PREREGISTRATION_FROZEN_v1_0.json`, `WP3_PREREGISTRATION_FROZEN_v1_0.md`) and append-only amendment (`WP3_PREREGISTRATION_AMENDMENT_v1_1.json`, `WP3_PREREGISTRATION_AMENDMENT_v1_1.md`), dataset audit matrix (`DATASET_AUDIT_MATRIX_WP0_2.md`), metadata summaries |
| `wp1_mechanistic_ode/` | 15-state ODE & 6-state QSS VP24–KPNA–STAT1 competition model (`wp1_1_ode_model.py`, `wp1_2_model.py`), 29-parameter spec, 10,000-draw LHS outputs, Saltelli Sobol indices (`N = 1,024`, 12,288 evaluations), M1/M2/M3 phase grids |
| `wp2_hierarchical_benchmark/` | 26-atlas hierarchical empirical-Bayes latent IFN-tone posteriors (`theta_EB`), leave-one-atlas-out (LOAO) cross-validation, 11-scorer fair benchmark (`DELTA6`, `theta_EB`, `ODE DeltaR`, `ssGSEA`, `GSVA`, `AUCell`, `PROGENy`, `CytoSig`, `OmniPath IFN-λ1`, `KPNA3`, `STAT_FB5`) and gene-overlap audit |
| `wp3_multivirus_validation/` | Preregistered `m = 9` three-layer validation derived tables (`layer1_ifn_multiomics/`, `layer2_filovirus/`, `layer3_crossvirus/`), Benjamini–Hochberg FDR summaries, `PXD022836` 8-line proteomics audit, Schoggins ISG screen derived summaries |
| `wp4_phylo_interface/` | Live December 2026 NCBI sequence census (`71` near-/complete genomes; `32` BDBV VP24 records), `PDB 4U2X` KPNA1/5/6 isoform contact geometry & 16-haplotype compatibility, **`iqtree_mafft_rerun_20261226/`** (`CHG-0044`: MAFFT 7.526 + IQ-TREE 2.4.0 ML/MFP/AU tests `T1–T5` + `--ancestral` marginal ASR), and **`lapis_refresh_20261227/`** (`CHG-0057`: Pathoplexus LAPIS `dataVersion 1798103657` aggregate-only surveillance summary) |
| `wp5_boed/` | Bayesian optimal experimental design (BOED) pairwise/multi-cell EIG, Pareto panels, and **`boed_fix_r01_20261227/`** (`CHG-0074` Option A corrected multi-cell noise covariance matching `antagcost v2.0.1`) |
| `tables/` | Publication-ready `Table_1.xlsx` (`m = 9` preregistered validation summary) and `Supplementary_Data_1.{csv,xlsx}` (154 HPA cell types, British spelling) |
| `figure_scripts/` | All 18 authoritative final figure-generation scripts (`Fig1_script.py`–`Fig7_script.py`, `FigS1_script.py`–`FigS11_script.py`) plus shared style/bootstrap helpers (`scirep_figstyle.py`, `compute_fig4c_cluster_boot.py`) |

## Random Seeds & Environment

- **Python / core packages**: Python `3.14.6`, `numpy 2.5.2`, `scipy 1.18.0`, `h5py 3.16.0`, `antagcost 2.0.1`
- **External phylogenetics tools**: `MAFFT 7.526`, `IQ-TREE 2.4.0`
- **Seeds**: `20261220` (benchmark, LHS, k-means, primary bootstrap), `20261221` (second BOED Monte Carlo seed), `20260930` (earlier score bootstrap intervals)

## Data Governance & Embargo Compliance

1. **No redistribution of third-party raw data**: Raw sequencing reads, raw proteomics archives (`PXD022836`, `PXD022868`, `PXD052223`, `PXD022906`), full third-party proteome tables, third-party `CELLxGENE` `.h5ad` / pseudobulk caches, and GEO raw downloads are **not** included here; all public datasets are cited by accession in the manuscript Data availability section.
2. **Pathoplexus embargo compliance**: Restricted Pathoplexus records (`2,105` non-revoked restricted sequences, including the two December 2026 singletons `S83L` and `A141V` embargoed until **21 May 2027**) were accessed solely via aggregate LAPIS endpoints; **zero** individual restricted sequence IDs or sequences appear in this archive.
3. **Integrity**: Verify every file in this directory with `CHECKSUMS_flagship_v2.sha256`.
