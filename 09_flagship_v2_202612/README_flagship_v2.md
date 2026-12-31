# Tier-B Cross-Scale Flagship Upgrade Data & Code (`09_flagship_v2_202612/`)

- **Companion manuscript (*Scientific Reports*, Article v2, December 2026)**:
  *Cross-scale modelling of host interferon tone predicts cell-type-specific Bundibugyo virus VP24 antagonism costs*
- **Author**: Wenhao Huang (ORCID `0009-0005-7064-2038`), Nanning No.3 High School, Nanning, Guangxi, China
- **Release**: `v2.0.2` (2026-12-31) — syncs all 12 nomenclature-unified and layout-polished figure scripts (`Fig. 2–7`, `Fig. S4`, `Fig. S7–S11`: `Static Δ6`, `KPNA-NPI1`, `17-ISG`, `15-ISG`, clean `Fig. 2b`/`6c`/`6d`/`S4` layout) and the redesigned 18-row `Table_1.xlsx` (tied zero rank `0.00* (146=)`) with the final *Scientific Reports* v2 manuscript (all 523 v1.1.0 files remain preserved untouched)
- **Companion software**: [`antagcost` v2.0.1](https://github.com/Penicillinw/antagcost/releases/tag/v2.0.2) · Zenodo version DOI [`10.5281/zenodo.25706314`](https://doi.org/10.5281/zenodo.25706314) · Concept DOI [`10.5281/zenodo.25439193`](https://doi.org/10.5281/zenodo.25439193)
- **Zenodo note**: `10.5281/zenodo.23125404` archives the `v1.1.0` baseline snapshot; all `v2.0.2` Tier-B flagship outputs, preregistration JSON files, and runnable figure scripts are hosted in this GitHub release (`releases/tag/v2.0.2`).
- **Contents of this directory**: 401 derived tables, preregistration files, phylogenetic/surveillance/BOED outputs, figure inputs, and scripts (~26.17 MB)

## Directory Map

| Subdirectory | Contents & Provenance |
|---|---|
| `wp0_audit/` | Frozen preregistration plan (`WP3_PREREGISTRATION_FROZEN_v1_0.json`, `WP3_PREREGISTRATION_FROZEN_v1_0.md`) and append-only amendment (`WP3_PREREGISTRATION_AMENDMENT_v1_1.json`, `WP3_PREREGISTRATION_AMENDMENT_v1_1.md`), dataset audit matrix, metadata summaries |
| `wp1_mechanistic_ode/` | 15-state ODE & 6-state QSS VP24–KPNA–STAT1 competition model, 29-parameter spec, 10,000-draw LHS outputs, Saltelli Sobol indices (`N = 1,024`, 12,288 evaluations), M1/M2/M3 phase grids |
| `wp2_hierarchical_benchmark/` | 26-atlas hierarchical empirical-Bayes latent IFN-tone posteriors (`theta_EB`), leave-one-atlas-out (LOAO) cross-validation, 11-scorer fair benchmark and gene-overlap audit |
| `wp3_multivirus_validation/` | Preregistered `m = 9` three-layer validation derived tables (`layer1_ifn_multiomics/`, `layer2_filovirus/`, `layer3_crossvirus/`), BH FDR summaries, `PXD022836` 8-line proteomics audit, Schoggins ISG screen derived summaries |
| `wp4_phylo_interface/` | Live December 2026 NCBI sequence census (`71` near-/complete genomes; `32` BDBV VP24 records), `PDB 4U2X` KPNA1/5/6 isoform contact geometry & 16-haplotype compatibility, `iqtree_mafft_rerun_20261226/` (`MAFFT 7.526` + `IQ-TREE 2.4.0` AU tests `T1–T5` + ASR), and `lapis_refresh_20261227/` (Pathoplexus LAPIS `dataVersion 1798103657`, aggregate-only) |
| `wp5_boed/` | Bayesian optimal experimental design (BOED) pairwise/multi-cell EIG, Pareto panels, and `boed_fix_r01_20261227/` (corrected multi-cell noise covariance matching `antagcost v2.0.1`) |
| `tables/` | Publication-ready `Table_1.xlsx` and `Supplementary_Data_1.{csv,xlsx}` (154 HPA cell types, British spelling) |
| `figure_inputs/` | Derived non-WP JSON/TSV inputs (`stats_supplement_20261227.json`, `fig4c_cluster_boot_20261227.json`, `Fig1b/1d_4U2X_*geometry.json`, `figS5_gse46599_per_cell_by_rule.json`, legacy derived tables) and author-rendered PyMOL `4U2X` PNG panels |
| `figure_scripts/` | All **18** corrected, standalone-runnable final figure scripts (`Fig1_script.py`–`Fig7_script.py`, `FigS1_script.py`–`FigS11_script.py`) + 5 portable helper modules (`scirep_figstyle.py`, `figstyle.py`, `mpl_ps_type42_fix.py`, `f4_exact_helpers.py`, `compute_fig4c_cluster_boot.py`) |

## Reproducing All 18 Figures Directly

From a fresh clone of this repository:

```bash
export BDBV_FIG_OUT=/tmp/bdbv_reproduced_figs   # optional; defaults to 09_flagship_v2_202612/_reproduced_figures
for s in 09_flagship_v2_202612/figure_scripts/Fig*_script.py; do
    python "$s"
done
```

Every script reads strictly from relative paths inside `09_flagship_v2_202612/` and requires no external workspace checkout.

## Data Governance & Embargo Compliance

1. **No redistribution of third-party raw data**: Raw sequencing reads, raw proteomics archives, full third-party proteome tables, third-party `CELLxGENE` caches, and GEO raw matrices (including `GSE46599` raw expression matrix, replaced here by compact derived 7-rule per-cell summary `figS5_gse46599_per_cell_by_rule.json`) are **not** included.
2. **Pathoplexus embargo compliance**: Restricted Pathoplexus records (`2,105` non-revoked restricted sequences, including `S83L` and `A141V` embargoed until **21 May 2027**) were accessed solely via aggregate LAPIS endpoints; **zero** individual restricted sequence IDs or sequences appear here.
3. **Integrity**: Verify every file in this directory with `CHECKSUMS_flagship_v2.sha256`.
