# Authoritative Final Figure Scripts (`投稿包_ScientificReports_v2_20261226/`, v2.0.2)

Every script below reproduces the exact final figure embedded in the *Scientific Reports* v2 manuscript using strictly relative paths inside `09_flagship_v2_202612/` (no external workspace required). Set `BDBV_FIG_OUT` to redirect output.

| Target | Script | Final revision provenance |
|---|---|---|
| `Fig1` | `Fig1_script.py` | `v2.0.1` (`fig1_cp3.py`, unchanged) |
| `Fig2` | `Fig2_script.py` | `v2.0.2` (`Fig2_v202.py`: `Δ6` notation + shifted `2b` legend) |
| `Fig3` | `Fig3_script.py` | `v2.0.2` (`Fig3_tierB.py`: `Static Δ6` nomenclature) |
| `Fig4` | `Fig4_script.py` | `v2.0.2` (`Fig4_v202.py`: `Static Δ6`, `KPNA-NPI1`, `15-ISG panel`) |
| `Fig5` | `Fig5_script.py` | `v2.0.2` (`Fig5_tierB.py`: `17-ISG` nomenclature) |
| `Fig6` | `Fig6_script.py` | `v2.0.2` (`Fig6_v202.py`: `17-ISG`, wrapped `6c` ticks, mathtext `10^-4`) |
| `Fig7` | `Fig7_script.py` | `v2.0.2` (`Fig7_tierB.py`: `KPNA-NPI1` y-axis) |
| `FigS1` | `FigS1_script.py` | `v2.0.1` (`figS1_cp4.py`, unchanged) |
| `FigS2` | `FigS2_script.py` | `v2.0.1` (`figS2_cp3.py`, unchanged) |
| `FigS3` | `FigS3_script.py` | `v2.0.1` (`figS7_scirep.py`, unchanged) |
| `FigS4` | `FigS4_script.py` | `v2.0.2` (`FigS4_v202.py`: `Static Δ6`, `KPNA-NPI1`, widened `d/e` gap) |
| `FigS5` | `FigS5_script.py` | `v2.0.1` (`figS5_cp4.py`, unchanged) |
| `FigS6` | `FigS6_script.py` | `v2.0.1` (`figS6_cp4.py`, unchanged) |
| `FigS7` | `FigS7_script.py` | `v2.0.2` (`FigS7_tierB.py`: `17-ISG panel`) |
| `FigS8` | `FigS8_script.py` | `v2.0.2` (`FigS8_tierB.py`: `17-ISG`) |
| `FigS9` | `FigS9_script.py` | `v2.0.2` (`FigS9_tierB.py`: `17-ISG`) |
| `FigS10` | `FigS10_script.py` | `v2.0.2` (`FigS10_tierB.py`: `Δ6`) |
| `FigS11` | `FigS11_script.py` | `v2.0.2` (`FigS11_tierB.py`: `Δ6`) |

## Helper Modules
- `scirep_figstyle.py` — Unified 6-hue *Scientific Reports* styling & Type 42 EPS/PDF export
- `figstyle.py` — Shared styling for `FigS5–S7` and `FigS11` (optional QA import made lazy)
- `mpl_ps_type42_fix.py` — Ensures 100% EPS `/CharStrings` TrueType Type 42 embedding
- `f4_exact_helpers.py` — Exact combinatorial permutation test reading `figure_inputs/figS5_gse46599_per_cell_by_rule.json`
- `compute_fig4c_cluster_boot.py` — Script that computed `figure_inputs/fig4c_cluster_boot_20261227.json` (requires external `atlas_pseudobulk.tsv` via `BDBV_B5_PSEUDOBULK` to regenerate from scratch)

## Updates in v2.0.2 (2026-12-31)
- Synchronised all 12 nomenclature-unified and visually polished figure scripts (`Fig. 2–7`, `Fig. S4`, `Fig. S7–S11`) with the final *Scientific Reports* v2 manuscript (`Static Δ6`, `KPNA-NPI1`, `17-ISG`, `15-ISG`, `Fig. 2b`/`6c`/`6d`/`S4` layout refinements).
- Updated `09_flagship_v2_202612/tables/Table_1.xlsx` to the final 18-row representative cell-type table with standard tied rank `0.00* (146=)` for the nine zero-penalty cells.
- Verified 18/18 scripts PASS in an isolated clean temporary directory with 100% EPS `/CharStrings` and zero Type 3 fonts.
r