# Authoritative Final Figure Scripts (`投稿包_ScientificReports_v2_20261226/`, v2.0.1)

Every script below reproduces the exact final figure embedded in the *Scientific Reports* v2 manuscript using strictly relative paths inside `09_flagship_v2_202612/` (no external workspace required). Set `BDBV_FIG_OUT` to redirect output.

| Target | Script | Original source provenance |
|---|---|---|
| `Fig1` | `Fig1_script.py` | `post_chg0067_fix_20261227/scripts/figs/fig1_cp3.py` |
| `Fig2` | `Fig2_script.py` | `post_chg0078_fix_20261228/scripts/figs/fig2_cp4.py` |
| `Fig3` | `Fig3_script.py` | `post_chg0067_fix_20261227/scripts/figs/fig3_cp3.py` |
| `Fig4` | `Fig4_script.py` | `post_chg0067_fix_20261227/scripts/figs/fig4_cp3.py` |
| `Fig5` | `Fig5_script.py` | `post_chg0078_fix_20261228/scripts/figs/fig5_cp4.py` |
| `Fig6` | `Fig6_script.py` | `post_chg0078_fix_20261228/scripts/figs/fig6_cp4.py` |
| `Fig7` | `Fig7_script.py` | `post_chg0078_fix_20261228/scripts/figs/fig7_cp4.py` |
| `FigS1` | `FigS1_script.py` | `post_chg0078_fix_20261228/scripts/figs/figS1_cp4.py` |
| `FigS2` | `FigS2_script.py` | `post_chg0067_fix_20261227/scripts/figs/figS2_cp3.py` |
| `FigS3` | `FigS3_script.py` | `figs/figures-1/figS7_scirep.py` |
| `FigS4` | `FigS4_script.py` | `polish_fix_20261227/scripts/figS4_v3.py` |
| `FigS5` | `FigS5_script.py` | `post_chg0078_fix_20261228/scripts/figs/figS5_cp4.py` |
| `FigS6` | `FigS6_script.py` | `post_chg0078_fix_20261228/scripts/figs/figS6_cp4.py` |
| `FigS7` | `FigS7_script.py` | `post_chg0067_fix_20261227/scripts/figs/figS7_cp3.py` |
| `FigS8` | `FigS8_script.py` | `figpolish_v2_20261227/scripts/figS9_v2.py` |
| `FigS9` | `FigS9_script.py` | `figpolish_v2_20261227/scripts/figS10_v2.py` |
| `FigS10` | `FigS10_script.py` | `post_chg0067_fix_20261227/scripts/figs/figS10_cp3.py` |
| `FigS11` | `FigS11_script.py` | `polish_fix_20261227/scripts/figS11_v3.py` |

## Helper Modules
- `scirep_figstyle.py` — Unified 6-hue *Scientific Reports* styling & Type 42 EPS/PDF export
- `figstyle.py` — Shared styling for `FigS5–S7` and `FigS11` (optional QA import made lazy)
- `mpl_ps_type42_fix.py` — Ensures 100% EPS `/CharStrings` TrueType Type 42 embedding
- `f4_exact_helpers.py` — Exact combinatorial permutation test reading `figure_inputs/figS5_gse46599_per_cell_by_rule.json`
- `compute_fig4c_cluster_boot.py` — Script that computed `figure_inputs/fig4c_cluster_boot_20261227.json` (requires external `atlas_pseudobulk.tsv` via `BDBV_B5_PSEUDOBULK` to regenerate from scratch)

## Fixes in v2.0.1 (resolves V02)
- Corrected `FigS3_script.py` (now `figS7_scirep.py`, true Fig. S3 ODE sensitivity), `FigS8_script.py` (now `figS9_v2.py`, true Fig. S8 exploratory L1/L2), and `FigS9_script.py` (now `figS10_v2.py`, true Fig. S9 Schoggins screens).
- Added `figure_inputs/` with all 4 previously missing Tier-B JSONs (`stats_supplement_20261227.json`, `fig4c_cluster_boot_20261227.json`, `Fig1b_4U2X_geometry.json`, `Fig1d_4U2X_shell_geometry.json`), author-rendered PyMOL `4U2X` PNGs, and derived legacy TSV/JSON inputs.
- Eliminated all `<WORKSPACE>`, `G:\`, and `_coord/` runtime paths across all 18 scripts.
