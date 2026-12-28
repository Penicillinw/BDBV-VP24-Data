# WP2.1 结果报告：跨图谱分层经验贝叶斯潜在 IFN-tone 模型（95% 可信区间 + I² + LOAO + 供者级敏感性）

- **版本 / 日期**：`v1.0` / `2026-12-20`
- **所属计划**：`补充实验计划_纯计算旗舰升级_20261219.md` → WP2.1（WP2 首子任务）
- **团队契约**：`WP2_1_SPEC.md`（`analysis/flagship_v2_20261219/wp2_hierarchical_benchmark/`）
- **上游只读**：`analysis/t4_ifn_landscape_20260925/`、`投稿包_VirologyJournal_v2_20261212/Additional_file_2_Table_S1.csv`、`analysis/b5_harmonised_atlas_20260926/`、`data/scRNAseq_raw/`（19 个 CELLxGENE h5ad）

> **科学边界（D-023/24/25/26 继续有效）**：θ 是**无量纲潜在 IFN-tone 排序/水平**，一种相对读数，**不是 IFN 活性绝对测量，不是病毒滴度，不是毒力，不是已验证限制代理**；不重开组织级、器官嗜性、importin-α 排除或机制证实。

---

## 0. 一句话结论

在 **154 类 HPA 细胞（6 基因）+ 19 个 CELLxGENE 图谱的 140 条 CL-harmonised 配对（38 类细胞 × 18 图谱）** 上，用一条带图谱随机效应与异方差观测误差的分层潜变量模型
$z_{c,a,g}=\lambda_g\theta_c+u_{a,g}+\varepsilon_{c,a,g}$ 拟合了跨图谱潜在 IFN-tone：**EM 收敛（6684 迭代，`max|Δθ|=9.9976e-8`）**；**θ̂ 与冻结 Δ 的 Spearman = 0.9439**（top-20 重叠 13/20、bottom-20 重叠 17/20）；**跨图谱异质性 pooled I² = 0.2284**（20 个 k≥2 细胞类型，5 个 I²>0.5）；**LOAO 留图谱外 95% 覆盖率 133/140 = 0.9500**、校准斜率 0.4818、Spearman 0.5262（均优于冻结 Δ 的 0.4788 / 覆盖率 0.8000）；**供者随机效应**把 38 个图谱关联细胞的 CI 中位放大 1.23–1.26×（三个 φ² 口径：mean 1.262、n≥10 filtered 1.229、median 1.054），排名 Spearman 0.982–0.999、top-20 重叠 17–20/20。

---

## 1. 数据层与冻结 Δ 复核（`wp2_1_common.py` → `wp2_1_prep_summary.json`）

- **HPA**：154 类 × 6 基因；z 按 `log10(nCPM+1)` 在 154 类总体标准化（ddof=0）——**即冻结 Δ 定义**：Δ = 6 个 z 的等权均值（= 3 个 pair 均值的均值）。
- **图谱**：`atlas_pseudobulk.tsv` 333 个 (atlas, CL) pseudobulk；**配对 = B5-hierarchy route**（`b5_matched_pairs.tsv`）**140 对 / 38 类 HPA 细胞 / 18 图谱**；配对 CPM 由 `atlas_terms` library-weighted 池化重算，与 `atlas_delta` 一致到 **4.44e-16**；图谱 z 按 **该图谱 `n_cells≥50` 标签全集（B5 `all_labels`）** 标准化。
- **观测长表**：1764 行 = HPA 924 + 图谱 840（`wp2_1_obs_long.tsv`）。
- **冻结 Δ 复核**：**Spearman = 1.0000（154/154）**，p=0.0，max|Δ_recomputed−Δ_frozen|=0.0（逐细胞 4 位小数相等）——**门禁 PASS**。

---

## 2. 主模型（`wp2_1_model.py` / `wp2_1_run_model.py`）

$$z_{c,a,g}=\lambda_g\theta_c+u_{a,g}+\varepsilon_{c,a,g},\quad \theta_c\sim N(0,1),\quad u_{a,g}\sim N(0,\omega_g^2)$$
$$\mathrm{Var}(\varepsilon)=\sigma_g^2+\delta_g^2\mathbf{1}[a\neq\text{HPA}]+\tau_g^2/n_{c,a}$$

- **估计**：EM（E 步精确高斯后验；M 步 λ、u 闭式、方差分量矩估计回归）；**收敛**（`n_iter=6684`，`tol=1e-7`，`dtheta=9.9976e-8`）；**冻结 Δ 初值 与 零初值同解**（max|Δθ|=0.0）。
- **超参数**（`wp2_1_model_summary.json → hyper`）：

| 参数 | IFNAR1 | IFNAR2 | IFNLR1 | IL10RB | ISG15 | MX1 |
|---|---:|---:|---:|---:|---:|---:|
| λ_g | 0.5769 | 0.5298 | **0.2616** | 0.5523 | 0.5013 | 0.6270 |
| σ²_g | 0.6829 | 0.8033 | 0.9181 | 0.7029 | 0.6535 | 0.5396 |
| δ²_g（图谱） | 0 | 0 | 0.0409 | 0 | 0.1599 | 0 |
| τ²_g | 44.17 | 36.17 | 38.90 | 56.53 | 23.08 | 53.27 |
| ω²_g（图谱随机） | 2.97e-5 | 2.65e-5 | 1.42e-4 | 8.35e-5 | 7.68e-4 | **0.0454** |

→ `IFNLR1` 的载荷只有其余基因的一半（0.26 vs 0.50–0.63）——与"IFNLR1 在多数细胞低表达/离散"一致；`ω²≈0`（MX1 除外）意味着 z 标准化后图谱特异基因偏移很小，**跨图谱差异主要落在观测残差方差而非 u 上**（须如实写，不当成"无批次"）。

- **θ 后验（`wp2_1_theta_posterior_154.tsv`）**：θ̂ ∈ **[−3.2496, 2.6062]**，mean −0.0896，SD 0.8647；**中位 95% CI 宽度 2.1079**（`theta_sd` 中位 0.5377；116 个 HPA-only 细胞 sd 恒 =0.5377；38 个图谱关联细胞 sd 0.190–0.464，mean 0.345）。
- **Top-5 θ̂**：extravillous trophoblasts **2.606**（P_top20=0.9991）、esophageal apical cells **1.870**（0.952）、pdcs **1.853**（0.974）、hofbauer cells **1.743**（0.925）、kupffer cells **1.490**（0.889）；urothelial cells 1.429（0.803）。
- **Bottom-5**：erythrocytes **−3.250**（P_bottom20=1.000）、cone photoreceptor cells −1.937（0.903）、retinal ganglion cells −1.832（0.866）、erythrocyte progenitors −1.619（0.823）、retinal pigment epithelial cells −1.617（0.764）。
- **与冻结 Δ 的排序一致性**：**Spearman 0.94393（p=4.757e-75）**；**top-20 重叠 13/20、bottom-20 重叠 17/20**——潜变量模型的载荷重加权（尤其 IFNLR1 降权）使中段排名重排，但两端基本一致。
- **后验归属概率**：Σ P_top20 = **20.000**、Σ P_bottom20 = **20.000**（20,000 次独立 MC，seed 20261220）。

---

## 3. 跨图谱异质性 I²（`wp2_1_i2_per_cell.tsv`）

对每个有多图谱配对的细胞类型，用 GLS（6 基因，扣 u_{a,g}）算 atlas 级潜在得分 $s_{c,a}$ 与方差，$Q_c=\sum_a(s_{c,a}-\bar s)^2/\mathrm{var}$，$I^2_c=\max(0,(Q_c-df)/Q_c)$。

- 有图谱配对的 38 类细胞中 **20 类 k≥2（可估 I²）**、18 类 k=1。
- **pooled I² = 0.2284**（冻结表 `wp2_1_i2_per_cell.tsv`：`sum Q = 132.186, sum df = 102`，逐细胞中位 `0`、mean `0.218`，**5 个细胞 I²>0.5**：tuft cells **0.921** [k=2]、b-cells **0.716** [k=8]、lymphatic endothelial cells **0.702** [k=5]、mast cells **0.553** [k=6]、pericytes **0.516** [k=5]；次高 enterocytes 0.492 [k=2]）。
- **审计注记（三口径透明并列）**：冻结脚本 `wp2_1_model.py:233` 未计入 `delta2`（`IFNLR1=0.0409, ISG15=0.1599`）。独立复核实算：① `d2_only`（`σ²+δ²+τ²/n`）得 `sum Q=127.4132`、**`pooled I²=0.1995`**、**4 个细胞 `>0.5`**（`pericytes` 落至 `<0.5`）；② `d2_plus_o2`（再加 `ω²`，与 LOAO 同方差）得 `sum Q=125.2952`、**`pooled I²=0.1859`**、**5 个细胞 `>0.5`**（`enterocytes=0.5090`）。不改动冻结脚本，WP2.2 起修复为含 `delta2` 口径。
- **解读（须写进正文口径）**：**多数细胞类型的 atlas 间得分差异不超出抽样误差**（I²=0），但**少数细胞类型（尤其 tuft/b 细胞/淋巴管内皮/肥大细胞/外周细胞）存在实质跨图谱异质性**——这些类型的"单点排名"在跨图谱意义下最不可靠，**必须在 WP2.3/WP3 中以带区间的形式报告**；pooled I² 0.23 属"低–中度"。

---

## 4. LOAO 留图谱外预测校准与 95% 覆盖率（`wp2_1_loao.py`）

18 折（每折留出一个 atlas，其余 17 图谱 + HPA 重拟合；**18/18 converged**，`n_iter` 2974–7400）；留出配对 **140/140**。

| 指标 | 分层模型 θ̂ | 冻结 Δ（对照） |
|---|---:|---:|
| Spearman（留出 s_obs vs 预测） | **0.5262**（p=2.44e-11） | 0.4788（p=2.18e-9） |
| Pearson r | **0.6428**（p=1.10e-17） | 0.5894 |
| OLS 校准斜率（s_obs ~ pred） | **0.4818**（SE 0.0489） | 0.3797 |
| OLS 截距 | −0.1410 | −0.2466 |
| OLS R² | 0.4132 | 0.3474 |
| 未校准残差 RMSE / MAE | **0.7440 / 0.5783** | 1.0428 / 0.8093 |
| **95% 覆盖率**（`|s_obs−pred| ≤ 1.96·sqrt(θ_sd²+var_obs)`） | **133/140 = 0.9500** | 112/140 = 0.8000（固定预测子 var_obs）/ 116/140 = 0.8286（同宽 θ_sd²+var_obs） |

- **覆盖率校准良好（0.9500）**，但**斜率 0.48 < 1**（收缩型：留出观测 `s_obs` 的离散度小于 θ̂）；z 残差均值 **−0.347**、SD 0.862、范围 [−3.044, 2.528]——**存在系统性中心偏移**（留出 `s_obs` 均值 `−0.0244` vs `θ_pred` 均值 `+0.2420`、`delta_pred` 均值 **`+0.5852`**；即 **140 个匹配图谱配对富集于高 Δ 细胞类型，产生选择偏移**，直接解释了 `δ` 对照 `−0.610` 与 `θ̂` `−0.266` 原始均值残差）。
- **去重唯一图谱池核验（122/140）**：18 组共 36 条配对因本体祖先共享完全相同的 `(atlas, z_6genes)`。按唯一池去重（`n=122`）后，`θ̂` 覆盖 **`115/122 = 0.9426`**（`Spearman ρ = 0.5547`），冻结 `Δ` 固定覆盖 **`100/122 = 0.8197`**（`ρ = 0.5008`）——结论稳健。
- 7 个未覆盖配对（z 残差）：b-cells@TS_uterus −3.044、erythrocytes@TS_muscle +2.528、microglia@HBCA_microglia −2.336、lymphatic endothelial@HLiCA_endothelial −2.147、enterocytes@TS_large_intestine −2.085、monocytes@HLiCA_myeloid −2.079、tuft cells@TS_large_intestine −2.075。
- 区间构成：θ_sd mean 0.298 / var_obs mean 0.544 / 预测总 SD mean 0.796 → **覆盖率主要由观测方差（图谱 6 基因读出）决定**。
- **判读**：相对冻结 Δ，分层 θ̂ 的留出外推在排序（0.526 vs 0.479）、误差（RMSE 0.744 vs 1.043）与区间覆盖（0.950 vs 0.800–0.829）上均更好，但**外推校准斜率 <1、且有 −0.35 SD 的中心偏移**——报告必须注明"分层 θ̂ 可用作带区间的相对排序，但跨图谱外推时绝对水平需校准"。

---

## 5. 供者级 pseudobulk 与供者随机效应敏感性（`wp2_1_donor_pseudobulk.py` / `wp2_1_donor_sensitivity.py`）

- **供者级 pseudobulk**：h5py 直接扫 19 个 h5ad（145.3 s；counts = `raw/X` 或 `X`；2.12e9 nnz）；得到 **3,604 个 (atlas, donor, CL) 组 / 497 个 (atlas, donor) 对**；**140 个配对中 128 个 n_donors≥2、12 个 =1**；每对供者数 median 4（min 1, max 106）；每图谱供者数 1–107（**TS_kidney、TS_testis 仅 1 个供者**）。
- **供者方差分量 φ²_g**（z 尺度，跨配对平均组内方差）：
  - mean-φ²：IFNAR1 11.005、IFNAR2 5.087、IFNLR1 1.599、IL10RB 5.586、ISG15 2.489、**MX1 126.786**；
  - median-φ²：0.676 / 0.859 / 0.396 / 0.619 / 0.860 / 0.705；
  - **n_cells≥10 过滤 φ²**：4.182 / 2.608 / 1.387 / 4.850 / 2.136 / 77.897。
  - **审计修正诊断**：`mean-φ²` 与 `filtered-φ²` 中 `MX1` 极端放大主因并非单纯小细胞数供者，而是 **`HLiCA_cholangiocyte.h5ad` 仅含 `n_labels=3` 且 `MX1` 标签间 SD=`0.005996`**，将供者间表达差除以近零 SD 使 `cholangiocytes` 单对 `z²` 方差爆炸至 **`15,965.07`**（`n_cells≥10` 过滤后单对最大仍达 **`9,622.10`**）；次级贡献包括 `hepatocytes` `IFNAR1`（`710.9`）与小样本供者（1334 个 `(pair, donor)` 行中 15.7% `<5` 细胞、24.1% `<10` 细胞）。因此 **`median-φ²`（MX1=`0.705`）是唯一不受分母爆炸主导的稳健主敏感性读数**。
- **重拟合（`fit_model_fixed_var`，主模型超参固定 + extra_var = φ²_g/n_donors）**：

| 变体 | θ_sd 比（38 atlas 关联细胞） | θ_sd 比（全 154 中位） | Spearman θ̂ vs 主 | top20 重叠 | bottom20 重叠 |
|---|---:|---:|---:|---:|---:|
| mean-φ²（保守/被极值主导） | **1.262**（1.059–1.622） | 0.9925 | 0.9816 | 17 | 18 |
| n≥10 filtered φ² | **1.229**（1.047–1.532） | 0.9921 | 0.9864 | 17 | 18 |
| median-φ²（稳健） | **1.054**（1.003–1.111） | 1.0006 | 0.9989 | 20 | 19 |

- **结论**：显式引入供者级随机效应后，**38 个图谱关联细胞的 95% CI 中位加宽 5–26%**（取决于 φ² 口径；HPA-only 细胞基本不变，其 sd 比 0.992–1.001 来自 λ 的轻微更新）；**θ̂ 排序高度稳定**（Spearman 0.982–0.999，top20 重叠 17–20/20）。mean-φ² 下最大抖动：microglia rank 83→31、pericytes 97→61、plasma cells 42→14、enterocytes 31→10；这些是**重估计本身**（因 λ 也更新）导致的，报告应写成"对 φ² 口径敏感的中段排名"。
- **口径说明**：供者方差分量混合了生物学供者差异与供者级抽样噪声（小 n 供者极端）；因此**filtered/median 口径更宜作为主敏感性**，mean-φ² 作为上界。

---

## 6. 图件（`wp2_1_figures.py` → `figures/`）

| 图 | 文件 | 内容 |
|---|---|---|
| Fig 1 | `fig_wp2_1_theta_posterior.png/.pdf` | 154 细胞 θ̂ ± 95% CI（按 θ̂ 排序；top/bottom-20 高亮；标注冻结 Δ 对比） |
| Fig 2 | `fig_wp2_1_i2_heterogeneity.png/.pdf` | 20 个 k≥2 细胞 I² 条形 + pooled I²=0.228 参考线（5 个 I²>0.5 高亮） |
| Fig 3 | `fig_wp2_1_loao_calibration.png/.pdf` | 140 留出对 s_obs vs θ̂_pred + 校准线 + 95% 覆盖 133/140 + Δ 对照 |
| Fig 4 | `fig_wp2_1_donor_sensitivity.png/.pdf` | 主模型 vs 三个供者方差口径的 θ_sd 比 / CI 宽度比 |

图注与数字溯源见 `fig_captions.md`；英文标签、≥8 pt、300 dpi、viridis/Okabe-Ito。

---

## 7. 独立只读复核（`verify_wp2_1/`）

独立复核已完成：**`10 PASS / 0 FAIL / 1 NOTE`**（`all_gates_pass=true`，`21.6 s`；`gate10_no_forbidden_claims` 为合规 `NOTE`，肯定性禁用主张 = 0）。详见 `_coord/round_FLAGSHIP_UPGRADE_20261219/verify_wp2_1/VERIFY_WP2_1_REPORT.md` 与 `VERIFY_WP2_1.json`（含 `delta2`/`omega2` I² 三口径、`HLiCA_cholangiocyte` `MX1` 分母爆炸、`122/140` 唯一池去重、LOAO 选择偏移与 `%.8g`/EM 滞后说明）。

---

## 8. 复现命令

```powershell
cd <WORKSPACE>\analysis\flagship_v2_20261219\wp2_hierarchical_benchmark
# 数据准备（已冻结）：python -c "import wp2_1_common as C; C.prep_and_write()"
python wp2_1_run_model.py  > _run_model.log 2>&1
python wp2_1_loao.py --workers 3 > _loao_run.log 2>&1
python wp2_1_donor_pseudobulk.py  > _donor_pseudobulk_run.log 2>&1
python wp2_1_donor_sensitivity.py > _donor_sensitivity_run.log 2>&1
python wp2_1_figures.py > _figures_run.log 2>&1
```
系统 `python` = `E:\Miniconda\python.exe`（3.14.6 / numpy 2.5.2 / scipy 1.18.0 / pandas / h5py 3.16.0）。

---

## 9. 未闭合风险 / 下一步

1. **LOAO 校准斜率 0.48 与 −0.35 SD 中心偏移**：θ̂ 绝对水平不宜直接当"外推期望"，只能作带区间相对排序；若需绝对外推需校准/再标准化（WP2.2 新图谱 LOAO 需预登记该口径）。
2. **`ω²≈0`**（5/6 基因 <0.001）表明 z 标准化后图谱基因偏移极小——**这不等于不存在批次效应**，而是被 z 标准化吸收/折入残差项；报告不得写成"无批次异质性"。
3. **I² 仅 20 个细胞类型可估（k≥2）**，中位 0、pooled 0.228、5 个 >0.5；18 个 k=1 的细胞类型无法估 I²；不得把 I² 当全 154 类属性。
4. **供者 φ² 口径敏感**（mean 1.262 vs median 1.054）：mean-φ² 被单细胞供者主导；已给 filtered(n≥10) 与 median 两个稳健变体；论文引用时须写清口径。
5. **θ 的 95% CI 条件于经验贝叶斯超参点估计**（未传播超参不确定性）；比完全贝叶斯后验更窄，须在方法里明说。
6. **θ 与冻结 Δ Spearman 0.944，但 top-20 重叠 13/20**：θ 不是 Δ 的同义反复，二者在中段与 top 边界有实质差异——WP2.3 盲测必须同时评估两者，不能只报其一。
7. **下一步**：WP2.2（CELLxGENE 缺口图谱：脉络丛/尿路上皮/RPE/视杆视锥/睾丸 + 严格 LOAO，需新下载并预注册）；WP2.3（6 类基线方法盲测基准）；WP3（三层公开实验验证，m=9）。本轮结果记入 `CHG-0005`。

---

## 10. 文件清单

- 数据层：`wp2_1_common.py`、`wp2_1_hpa_gene_z.tsv`、`wp2_1_pair_gene_z.tsv`、`wp2_1_atlas_label_stats.tsv`、`wp2_1_atlas_labels_used.tsv`、`wp2_1_obs_long.tsv`、`wp2_1_prep_summary.json`
- 主模型：`wp2_1_model.py`、`wp2_1_run_model.py`、`wp2_1_theta_posterior_154.tsv`、`wp2_1_i2_per_cell.tsv`、`wp2_1_model_summary.json`
- LOAO：`wp2_1_loao.py`、`wp2_1_loao_pairs.tsv`、`wp2_1_loao_summary.json`
- 供者：`wp2_1_donor_pseudobulk.py`、`wp2_1_donor_pseudobulk.tsv`、`wp2_1_donor_qc.json`、`wp2_1_donor_sensitivity.py`、`wp2_1_donor_variance.json`、`wp2_1_donor_sensitivity.json`、`wp2_1_donor_sensitivity_theta.tsv`、`wp2_1_donor_sensitivity_filtered.json`
- 图件：`wp2_1_figures.py`、`fig_captions.md`、`figures/fig_wp2_1_*`（4 组 PNG+PDF）
- 规范/报告：`WP2_1_SPEC.md`、本文件 `WP2_1_REPORT.md`
- 复核：`_coord/round_FLAGSHIP_UPGRADE_20261219/verify_wp2_1/`
