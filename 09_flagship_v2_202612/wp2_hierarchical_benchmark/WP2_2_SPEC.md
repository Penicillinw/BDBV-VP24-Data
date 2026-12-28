# WP2.2 规范（冻结契约）：CELLxGENE 低端缺口图谱补齐 + 上游修复 + 严格外部留出与 LOAO 验证

- **版本 / 日期**：`v1.0` / `2026-12-20`
- **所属计划**：`补充实验计划_纯计算旗舰升级_20261219.md` → `WP2.2`（3–4 天）
- **科学边界（D-023 至 D-026）**：全部输出为**无量纲相对潜在 IFN-tone 排序与统计不确定性**；不等于 IFN 绝对活性、病毒滴度、毒力或已验证丝状病毒限制。

## 1. 上游只读输入（零改动）
1. **WP2.1 冻结层**（`wp2_hierarchical_benchmark/`）：`wp2_1_hpa_gene_z.tsv`、`wp2_1_pair_gene_z.tsv`、`wp2_1_obs_long.tsv`、`wp2_1_atlas_label_stats.tsv`、`wp2_1_model_summary.json`、`wp2_1_theta_posterior_154.tsv`、`wp2_1_loao_summary.json`、`wp2_1_donor_pseudobulk.tsv`。
2. **本地 H2 低端区室 7 套 `.h5ad`**（`analysis/h2_lowend_atlas_hunt_20260926/raw/atlas_h5ad/`）：
   - `2adb1f8a`（Human Cell Landscape, 599,926 细胞, 44 标签, `raw/X`）
   - `3e524d45`（Adult ureter, 30,942 细胞, 13 标签, `raw/X` — 尿路上皮 `CL:0000731` 及 3 亚型）
   - `43dc52cb`（Embryonic male gonad, 31,749 细胞, 6 标签, `raw/X` — **胎儿组织，显式标注**）
   - `7b75b2c4`（Fovea/periphery photoreceptors, 9,070 细胞, **2 标签**, `raw/X` — **退化 `k=2`，仅作顺序校验 `cone < rod`**）
   - `8e5978bd`（Adult bladder urothelial subset, 14,776 细胞, **3 标签全属 `CL:0000731` 子类**, `raw/X` — 若全池化为单一 HPA 类型，则显式注记）
   - `cfa755c1`（HBCA Supercluster: Choroid plexus, 7,689 细胞, **1 标签**, 整数 `X` — **退化 `k=1`, `z≡0`，排除出 z 建模**）
   - `e6dad530`（All cell types of human eye, 100,055 细胞, 11 标签, `raw/X` — RPE + 视杆/视锥 + RGC + 中间神经元 + Müller 胶质）
3. **新增健康多标签脉络丛 `CL:0000706` 图谱**（`downloads/*_HBCA_choroid.h5ad`，源自 `cellxgene_dataset_details.tsv` 中 `disease == 'normal'`、`n_cell_types >= 20` 的 HBCA v1.0 解剖区）。
4. **Cell Ontology**：`analysis/b5_harmonised_atlas_20260926/raw/cl.obo` 与 `label_mapping.tsv`。

## 2. 本阶段修复的四项上游/WP2.1 问题
1. **OBO 限定符修复**：解析 `is_a:` / `relationship: part_of` 时采用 `line.split()[1]`，不再因 `{is_inferred="true"}` 静默丢边（修复 `b5_common.parse_obo` 缺陷）。
2. **`h2c` 视网膜 6 条一对一 CL 修复（分臂报告）**：
   - **Arm A (`frozen_B5`)**：仅用冻结 `label_mapping.tsv`（97 HPA 类型）；
   - **Arm B (`B5_plus_h2c_retina`)**：在 Arm A 上叠加 `rod→CL:0000604`、`cone→CL:0000573`、`retinal amacrine→CL:0000561`、`retinal bipolar→CL:0000748`、`retinal horizontal→CL:0000745`、`müller glia→CL:0000636`（逐条做无串扰审计）。
3. **WP2.1 `i2_per_cell()` 修复**：按主模型残差方差 $\sigma_g^2 + \delta_g^2 + \tau_g^2/n$ 计算 `I²`（并列输出 `no_d2` 与 `d2_plus_o2` 三口径对照）。
4. **唯一池去重 + 近零 SD 质控 + `median-φ²` 主敏感性**：
   - 同步输出全量配对与去重唯一 `(atlas, z_6genes)` 池结果；
   - 自动标记任何 `n_labels < 5` 或 `sd < 0.05` 的 `(atlas, gene)` 组合（防止如 `HLiCA_cholangiocyte` `MX1 SD=0.006` 的分母爆炸）；
   - 供者随机效应敏感性以 **`median-φ²`** 为稳健主口径，并列 `mean-φ²`。

## 3. 核心分析与验证步骤
1. **伪批量与供者级提取（`wp2_2_extract_atlases.py`）**：用 `h5py` 直接扫描 7 套 H2 + 新增健康多标签脉络丛 `.h5ad`，输出 `wp2_2_new_atlas_pseudobulk.tsv`、`wp2_2_new_donor_pseudobulk.tsv`、`wp2_2_new_atlas_qc.json`（核验整数 counts、库大小、`n_cells` 精确对账、与 H2 冻结 `new_atlas_pseudobulk.tsv` 对账）。
2. **外部零样本留出检验（`wp2_2_run_analysis.py`）**：**不重新拟合 WP2.1 模型**，用 WP2.1 冻结的 `θ̂_154`（及 `theta_sd`、`lam/sigma2/delta2/tau2/omega2`）直接预测新图谱配对，与冻结 `Δ` 公平对比（Arm A 与 Arm B 分列；含 RPE/视杆/视锥/尿路上皮/Sertoli/脉络丛低端/缺口点对点核查；另报 `2adb1f8a` 留一敏感性与 `7b75b2c4` 顺序检验 `cone < rod`）。
3. **扩展分层模型拟合 + 全图谱严格 LOAO**：合并 B5 18 套 + 所有有效新图谱（`n_labels_ge50 >= 3` 且无 `all-pooled` 退化；记录剔除规则），运行 EM（验证零初值 vs 热启动同解）、修复版 $I^2$、严格留一图谱外交叉验证（全量 + 唯一池去重 + 新旧图谱分层覆盖率/校准斜率/Spearman）、以及扩展供者级 `median-φ²` 敏感性。
4. **图件（`wp2_2_figures.py`）**：4 组 300 dpi PNG+PDF + `fig_captions.md`：
   - `fig_wp2_2_zero_shot_holdout`：WP2.1 冻结 `θ̂` vs `Δ` 对全新低端图谱的零样本留出散点与逐区室残差；
   - `fig_wp2_2_gap_compartments`：RPE、视杆、视锥、尿路上皮、Sertoli（成人 vs 胚胎）、脉络丛（新多标签 HBCA vs `cfa755c1` 退化注记）参考 `θ̂`/`Δ` 与独立图谱 z 对照；
   - `fig_wp2_2_expanded_loao`：扩展图谱集严格 LOAO 校准与覆盖率（全量 + 唯一池去重）；
   - `fig_wp2_2_i2_and_donor_audit`：修复版 `I²` 三口径对比 + 低标签 SD 分母质控 / `median-φ²` 稳定性。
5. **独立复核与存档**：`verify_wp2_2.py` 全门禁校验 + `WP2_2_REPORT.md` + `CHG-0006` + `log_change.py --verify`。
