# WP2.1 规范（冻结团队契约）：跨图谱分层经验贝叶斯潜在 IFN-tone 模型

- **版本 / 日期**：`v1.0` / `2026-12-20`
- **所属计划**：`补充实验计划_纯计算旗舰升级_20261219.md` → WP2.1（4–5 天）
- **上游冻结件**（只读）：`analysis/t4_ifn_landscape_20260925/hpa_ifn_landscape_wide.tsv`、`投稿包_VirologyJournal_v2_20261212/Additional_file_2_Table_S1.csv`、`analysis/b5_harmonised_atlas_20260926/`（`raw/atlas_pseudobulk.tsv`、`raw/b5_matched_pairs.tsv`、`raw/atlas_celltype_inventory.tsv`、`label_mapping.tsv`）、`data/scRNAseq_raw/*.h5ad`（19 个 CELLxGENE 图谱）
- **科学边界**：全部输出为**无量纲潜在 IFN-tone 排序/水平**（不是病毒滴度、不是毒力、不是已验证限制）；**不得**把潜在得分写成绝对 IFN 活性测量；**不得**重开组织级/器官嗜性（D-024）、importin-α 排除（D-025）、机制证实（D-026）。

---

## 1. 数据层（Lead 已写，`wp2_1_common.py` + `wp2_1_prep.py` 产出，已落盘）

- `wp2_1_hpa_gene_z.tsv`：154 HPA 细胞类型 × 6 基因 z（`log10(nCPM+1)` 按 154 细胞总体标准化，ddof=0，**即冻结 Δ 的定义**）+ `delta_frozen` + `delta_recomputed`。
- `wp2_1_pair_gene_z.tsv`：140 条 `B5-hierarchy` 配对（38 HPA 细胞类型 × 18 CELLxGENE 图谱；`atlas_terms` 通过 `library-weighted` 池化重算 CPM，与 `b5_matched_pairs.atlas_delta` 一致到 `4.44e-16`）；`z_{gene}` 按**该图谱自身 `n_cells>=50` 的标签全集**（B5 `all_labels` 口径）标准化。
- `wp2_1_obs_long.tsv`：1764 行长表（`cell, atlas, gene, z, n_cells`）；HPA 924 行（n_cells=1e6 占位），图谱 840 行。
- `wp2_1_atlas_label_stats.tsv`、`wp2_1_atlas_labels_used.tsv`、`wp2_1_prep_summary.json`（含冻结 Δ 复算：**Spearman=1.0000, max|diff|=0.0**）。

---

## 2. 主模型（`wp2_1_model.py`，Lead 已实现并跑通；`wp2_1_run_model.py` → 产物）

$$z_{c,a,g} = \lambda_g\,\theta_c + u_{a,g} + \varepsilon_{c,a,g},\quad \theta_c\sim N(0,1),\quad u_{a,g}\sim N(0,\omega_g^2)$$
$$\mathrm{Var}(\varepsilon)=\sigma_g^2+\delta_g^2\,\mathbf 1[a\neq\mathrm{HPA}]+\tau_g^2/n_{c,a}$$

- 估计：EM（E 步为给定超参的精确高斯后验；M 步 λ、u 闭式，方差分量用矩估计回归；初值来自冻结 Δ，`theta_init=0` 同解已核）。
- 主拟合（`wp2_1_run_model.py`）：**收敛，6684 迭代**（`tol=1e-7`，`dtheta=9.9976e-8`）；`lam` = `IFNAR1 0.5769 / IFNAR2 0.5298 / IFNLR1 0.2616 / IL10RB 0.5523 / ISG15 0.5013 / MX1 0.6270`；`sigma2` 0.54–0.92；`delta2` 仅 IFNLR1 0.0409 / ISG15 0.1599（其余 0）；`tau2` 23.08–56.53；`omega2` 近 0（MX1 0.0454）。
- 产物：`wp2_1_theta_posterior_154.tsv`（`theta_mean/theta_sd/ci95_lo/ci95_hi/rank_theta/p_top20/p_bottom20` + 冻结 Δ 列）、`wp2_1_i2_per_cell.tsv`、`wp2_1_model_summary.json`。
- 关键结果：θ̂ 范围 [−3.2496, 2.6062]，均值 −0.0896，SD 0.8647，中位 95% CI 宽 2.1079；**Spearman(θ̂, Δ)=0.94393**（p=4.757e-75），**top-20 重叠 13/20、bottom-20 重叠 17/20**；**I² 汇总：20 个 k≥2 细胞类型，pooled I²=0.2284，中位 0，5 个 I²>0.5**（tuft cells 0.921、b-cells 0.716、lymphatic endothelial 0.702、mast cells 0.553、pericytes 0.516）。
- 注：`delta2`/`tau2` 为可选的“图谱观测额外离散度”和 `1/n` 采样方差项；`omega2≈0` 表示在 z 标准化后图谱基因水平偏移很小（须在报告中如实写）。

---

## 3. 待办子任务（并行；写范围互不重叠）

### 3.1 `wp2_1_donor_pseudobulk.py` + `wp2_1_donor_sensitivity.py`（analysis-wp21-donor）

**A. 供者级伪批量（donor pseudobulk）从 19 个 h5ad 提取**
- 输入：`data/scRNAseq_raw/*.h5ad`（19 个，合计 ~18 GB；用 **h5py 直接读**，不要 anndata）。
- 需要：`obs['donor_id']`（categorical group：`categories` + `codes`，需 decode 成 str）、`obs['cell_type_ontology_term_id']`；计数矩阵：有 `raw/X` 用 `raw/X`，否则 `X`（h5ad 的 CSR group：`data/indices/indptr` + `attrs['shape']`）；基因名取 `var['feature_name']`（或 `_index`），**同名取第一次出现**；只取 6 基因 `IFNAR1,IFNAR2,IFNLR1,IL10RB,ISG15,MX1`。
- 每个 (atlas, donor, cl_id)：`n_cells`、`lib_sum`（细胞总 count sum）、每基因 `cpm = 1e6*sum(count_g)/lib_sum`。**注意**：`n_cells` 必须用「该文件原始的细胞数」，行索引要对齐 obs 顺序。
- 产出 `wp2_1_donor_pseudobulk.tsv`（列：`atlas, donor, cl_id, n_cells, lib_sum, cpm_<gene>×6`）；`wp2_1_donor_qc.json`（每图谱的 donor 数、每 (donor) 的细胞数、是否有的图谱只有 1 donor；**注意有些图谱 donor 数很少**）。
- 参考实现：`analysis/b5_harmonised_atlas_20260926/b5_04_pseudobulk.py`（可参考其 CSR 扫描/BLOCK 逻辑，但不要改它）。

**B. 供者级方差分量 + 供者随机效应敏感性**
- 先读 `wp2_1_model_summary.json` 的 `hyper`（`lam/sigma2/delta2/tau2/omega2`）或 `wp2_1_theta_posterior_154.tsv`。
- 对 140 配对：用 `wp2_1_pair_gene_z.tsv` 的 `atlas_terms` 把供者级 pseudobulk 按 `library-weighted` 池化到 (atlas, donor, pair) → CPM → `log10(cpm+1)` → 用 **`wp2_1_atlas_label_stats.tsv` 的 per-atlas 均值/SD** 做 z（与主模型一致）。
- 对每个 (atlas, donor) 6 基因 z 用 `lam` 组合成供者级得分 `s_{d} = Σ_g λ_g z_g / Σ_g λ_g²`；对每配对、若有 `n_d≥2`：
  - 计算组内（差抽）方差 `between_donor_var = var(s_d)`；汇总（均值/加权）。
  - 同时算每基因 `phi_g²` = 跨配对平均的组内方差（供者随机效应方差分量，在 z 尺度）。
- **供者随机效应重拟合**：用 `wp2_1_model.fit_model_fixed_var(obs, sigma2, delta2, tau2, omega2, extra_var=...)`，其中对图谱观测 `extra_var = phi_g² / n_donors(cell,atlas)`（`n_donors` 来自 A 步；对无多供者的配对可用 1 或跳过；须显式记录）。
  - 对比：重拟合后的 `theta_sd` / `ci95 宽度` 与主模型（中位倍数、最大倍数）；θ̂ 与主模型 Spearman；top-20/bottom-20 重叠。
- 产出 `wp2_1_donor_variance.json`（`n_atlases`、`n_donors_per_atlas`、`phi2 per gene`、`n_pairs_with_nd_ge_2`、`donor_score_sd` 分布等）与 `wp2_1_donor_sensitivity.json`、`wp2_1_donor_sensitivity_theta.tsv`。
- 门禁自查：19 个图谱全部处理；`n_donors` 与 QC 一致；`phi_g²` ≥0；重拟合无 NaN；记录 `all_donor_pseudobulk_n_cells_match_atlas_pseudobulk`（对照 `wp2_1_pair_gene_z` 里 `n_cells` 的细胞总数，允许 0–0.1% 差异并注明；若差异明显要查清）。

### 3.2 `wp2_1_loao.py`（analysis-wp21-lao）

**LOAO 留图谱外预测校准度 + 95% 区间覆盖率**（18 折）：
- 对每个 atlas `a*`（18 个）：用 `wp2_1_obs_long.tsv` 过滤掉 `atlas==a*` 的观测 → 用 **`wp2_1_model.fit_model`** 重新拟合（初值用主模型的 θ 或冻结 Δ；收敛判据同主模型，如 `tol=1e-7, max_iter=30000`，记录每次迭代数）。得到训练后 `(theta_mean, theta_sd, lam, u, sigma2, delta2, tau2, omega2)`。
- 留出配对（`atlas==a*` 的 6 基因 z）：
  - 观测得分 `s_obs = Σ_g w_g z_g / Σ_g w_g`，`w_g = λ_g / v_g`，`v_g = σ_g² + δ_g² + τ_g²/n + ω_g²`（留出图谱的 u 设为 0 或不用；口径写清楚）。
  - 观测得分方差 `var_obs = 1/Σ_g λ_g²/v_g`；
  - 预测得分 = 训练 `theta_mean[cell]`；预测方差 = `theta_sd[cell]² + var_obs`；
  - **95% 覆盖率**：`|s_obs - theta_mean| <= 1.959964*sqrt(theta_sd²+var_obs)`；
  - 校准：`s_obs` 对 `theta_mean` 的加权 OLS 斜率/截距（或普通 OLS），以及 Pearson/Spearman。
  - 对照：用冻结 Δ（z 标准化，可 `wp2_1_hpa_gene_z` 的 `delta_frozen` 标准分）作预测，同一数据上算 Spearman / 覆盖率（取相同 var_obs 近似），比较。
- 汇总（`wp2_1_loao_summary.json`）：折数=18；覆盖总数/总对数（分母一律写清）；每折覆盖率与 Spearman；pooled 覆盖率、pooled Spearman（跨所有留出配对）、校准斜率；以及「预测 vs 冻结 Δ」的对照表。
- 逐配对小表 `wp2_1_loao_pairs.tsv`（fold, cell, atlas, s_obs, theta_pred, theta_sd, var_obs, covered, residual, delta_pred, ...）。
- 门禁自查：18 折全部跑完；每折有留出配对（`n_pairs_fold` 总和=140）；无 NaN；覆盖率与校准可复算。

### 3.3 图件（figures-wp21，待 task 完成）
4 组图（PNG 300dpi + PDF，英文标签 ≥8 pt，viridis/Okabe-Ito）：
1. `fig_wp2_1_theta_posterior`：154 细胞 θ̂ ± 95% CI（可按 θ̂ 排序显示全部 154；标注 top/bottom 20 与冻结 Δ 对比）。
2. `fig_wp2_1_i2_heterogeneity`：20 个 k≥2 细胞类型的 I² 条形图 + pooled I² 线；或 tuft cells/b-cells 的 per-atlas 得分。
3. `fig_wp2_1_loao_calibration`：留出 s_obs vs θ̂_pred 散点（18 折合并，标 95% 区间/覆盖），及校准斜率、Spearman、覆盖率。
4. `fig_wp2_1_donor_sensitivity`：主模型 vs 供者随机效应后的 CI 宽度对比（及 top-20 概率变化）。
- 产出 `wp2_1_figures.py`、`figures/*`、`fig_captions.md`。

### 3.4 独立复核（verify-wp21，待 task 完成）
- 只写 `_coord/round_FLAGSHIP_UPGRADE_20261219/verify_wp2_1/`：`verify_wp2_1.py` / `VERIFY_WP2_1.json` / `VERIFY_WP2_1_REPORT.md`。
- 独立复算：冻结 Δ（154/154 Spearman=1.0000）；`wp2_1_pair_gene_z` 重建（≤1e-12）；**用自写的 EM 版本**（可只做少量迭代或直接用 E 步 + 首阶条件）核对 λ/σ/hyper 与 θ̂ 的一致性；95% CI 宽度公式；Top-20 概率用独立 seed 复核；I² 从 per-cell 表复算；LOAO 从 pairs 表复算覆盖率/Spearman；供者级 pseudobulk 细胞数对账与 φ² 复算；禁用词扫描；哈希/保护区核验（`log_change.py --verify` 与 WP1.1 六文件）。
- 门禁总表写入 `VERIFY_WP2_1.json`（`n_pass/n_fail/n_note`，`all_gates_pass`）。

---

## 4. 验收门禁（WP2.1）

1. `gate_frozen_delta`：冻结 Δ 复算 Spearman=**1.0000**（154/154），max|diff|=0.0。
2. `gate_pair_reconstruct`：pair 级 `atlas_delta` 与 CPM 重算一致（max|diff| ≤1e-12）。
3. `gate_model_converged`：EM 收敛（`dtheta<1e-7`），且零初值/冻结 Δ 初值同解（max|Δθ| ≤1e-6）。
4. `gate_theta_ci`：154 细胞 `ci95_lo ≤ theta_mean ≤ ci95_hi`，`theta_sd>0`，HPA-only 细胞的 `theta_sd` 与解析式 `1/sqrt(1+Σ_g λ_g²/σ_g²)` 一致（≤1e-9）。
5. `gate_membership_prob`：`Σ_c p_top20 = 20 ± 0.5`、`Σ_c p_bottom20 = 20 ± 0.5`（Monte Carlo 20000 次，seed=20261220），`p_top20+p_bottom20 ≤ 1`。
6. `gate_i2`：`wp2_1_i2_per_cell.tsv` 可复算 pooled I²=0.2284（`sum_Q=132.1863, sum_df=102`，容差 1e-6），每细胞 I²∈[0,1]；`n_cells_with_k_ge_2=20`。
7. `gate_loao`：18 折全部完成，留出配对合计 140；pooled 覆盖率、校准斜率、pooled Spearman 均写出（无 NaN）。
8. `gate_donor`：19 图谱 donor pseudobulk 全处理；`phi_g²` 写成；供者随机效应重拟合完成且无 NaN；CI 宽度变化写出。
9. `gate_figures`：4 组 PNG+PDF 存在、非零字节、300 dpi、英文标签；`fig_captions.md` 数字溯源。
10. `gate_no_forbidden_claims`：文本扫描 `viral titer` / `virulence` / `proven restriction` / `验证限制` / `毒力`（只作 NOTE 报告；否定性边界声明允许）。

---

## 5. 写范围与禁止

- **只写**：`analysis/flagship_v2_20261219/wp2_hierarchical_benchmark/` 下**新文件**（含 `figures/`）；`_coord/round_FLAGSHIP_UPGRADE_20261219/verify_wp2_1/`（verify）。
- **禁止**：改 `wp2_1_common.py`、`wp2_1_model.py`、`wp2_1_run_model.py`、已落盘的 `wp2_1_*` 主产物（Lead 已冻结）；改 WP1.x、`analysis/b5_*`、`analysis/t4_*`、`投稿包_*`、`manuscript/`、`data/`（`data/scRNAseq_raw` 只读）、`研究进展与计划.md`、`补充实验改动存档_*.md`、`补充实验计划_*.md`；**不得写 CHG 存档**（Lead 统一写）。
- 所有脚本需能从 `analysis/flagship_v2_20261219/wp2_hierarchical_benchmark/` 目录一键重跑；确定性（固定 seed）。
- 环境：系统 `python` = `E:\Miniconda\python.exe`（3.14.6 / numpy 2.5.2 / scipy 1.18.0 / pandas / h5py）；`bio_python` 为另一环境（缺 h5py，默认 60 s 超时可传 `timeoutMs`）。长任务用系统 python 重定向日志。
