# WP1.2 结果报告：文献实测亲和力标定 + 10,000 组 LHS/Sobol + HPA 零计数敏感性 + M1/M2/M3 相图

- **版本 / 日期**：`v1.0` / `2026-12-20`
- **所属计划**：`补充实验计划_纯计算旗舰升级_20261219.md` → WP1.2（WP1 门禁）
- **上游冻结件**：WP1.1（`MODEL_SPECIFICATION_WP1_1.md`、`wp1_1_ode_model.py` 等 6 文件，**本轮零改动**）
- **团队契约**：`WP1_2_SPEC.md` v1.0（`analysis/flagship_v2_20261219/wp1_mechanistic_ode/`）
- **独立只读复核**：`_coord/round_FLAGSHIP_UPGRADE_20261219/verify_wp1_2/VERIFY_REPORT.md`（10 门禁 → **9 PASS / 0 FAIL / 1 NOTE**，`all_gates_pass=true`）

> **科学边界（D-026 继续有效）**：本 WP 全部输出为**无量纲相对抗病毒 ISG 暴露指标** $L(c,v)$、$\Delta R(c)=L(c,\text{BDBV})-L(c,\text{EBOV})$ 与 $\Delta R_{rel}=\Delta R/L(c,\text{mock})$，以及机制分类（M1/M2/M3）。**不是病毒滴度、不是人体毒力、不是已验证限制**；不重开组织级/器官嗜性/进入组合/结构能量排序。

---

## 0. 一句话结论

WP1.1 的 6 状态 QSS ODE 被重实现为快速求解器（与冻结参考 QSS 最大相对差 **1.63e-9**，容差门禁 ≤1e-8），并完成了 WP1 门禁要求的 **10,000 组 29 维 LHS 全局敏感性 + Saltelli/Sobol 一阶/总阶（12,288 次模型评估，Ishigami 自检 max 偏差 S1 0.00452 / ST 0.01453）+ M1/M2/M3 机制相图 + 47 类 Q2 细胞定位 + HPA 零计数异二聚体敏感性 + Schwarz 2017 文献实测 $K_d$ 误差传播标定**。主要实质结论：① 模型输出 $\Delta R$ 在 29 维不确定空间中 **99.99% 样本为正**（唯一负值为 $−6.5\times10^{-8}$ 数值零）；② 方差分解由 **host STAT1 池、KPNA 池、VP24 合成/降解（$\sigma_V,\delta_{V,f}$）与 $k_{\rm phos}$** 主导（ST 0.35–0.53），**$\eta_{SOCS1}/\eta_{USP18}$ 虽接近 0 但存在强交互（ΣST=2.56）**，且 `kpna_pool_scale` 呈非单调（PRCC 秩 19、Sobol ST 秩 2）——PRCC 不能当方差分解；③ 相图中 **M1 主导区占据绝大多数**（G1 529/625、G2 625/625、154 细胞 140/154），**M2 仅在高 KPNA 且任意 $\kappa$ 的窄带**（G1 63 点；细胞层 3 个：neutrophils、b-cells、epicardial cells），**M3 吞没区限于低 $\kappa$ 且低 KPNA**（G1 33 点；细胞层 11 个 = 9 个双零受体 + megakaryocytes/oocytes）；④ 反馈强度扫描给出 **28 个 M2→M1 翻转细胞**（无单调 M1→M2 翻转；限定语见 §4.3）；⑤ 47 类 `Q2_highD_lowK` 细胞**全部位于 M1**、**不富集于临界带**（critical 46.8% vs 其余 51.4%，Fisher p=0.7266；flip 4.26% vs 24.3%，OR=0.1385，p=0.002626 提示 Q2 反而更稳健）；⑥ HPA 零计数使 9 个细胞在 `sqrt` 规则下 $\Delta R\equiv0$，伪计数/算术平均规则可恢复为正值（如 RPE：0 → 3.749(pc0.05) → 28.567(pc1.0) → 44.232(arithmetic)），但四规则间排序仅中等相关（与 sqrt 的 Spearman 0.990/0.929/0.869）；⑦ Schwarz $K_d\pm$SD 传播对 $\Delta R$ 影响温和（median cell 中位 170.32，名义 171.99），但 **$\kappa_{KPNA6}>\kappa_{KPNA1}>\kappa_{KPNA5}$ 的严格排序概率仅 0.5729**（$P(\kappa_6\ \text{最大})=0.8786$），且 $K_{d,S}$ 一阶扫描（1–10 µM）对 $\Delta R$ 的影响可达 −52%..+131%——**$\Pi_4$ 是当前最需实测约束的方向**。

---

## 1. 共享模型层（`wp1_2_model.py` / `wp1_2_workers.py`）

- 快速 QSS 求解器 `solve_qss_fast`：把 WP1.1 的二维不动点代数平衡换成纯标量 2×2 Newton（40 次上限，失败回退原 `qss_equilibrium_Vf_Sf`），LSODA 求解 6 状态 ODE；生产容差 `rtol=1e-9, atol=1e-11, n_eval=145`（与参考 QSS 同网格）。
- 参数空间 `PARAM_SPECS`（29 维，`apply_vector` / `apply_vector_full` / `nominal_unit_vector` / `phi_of`）；**`apply_vector_full` 把 `kpna_pool_scale`、`stat1_pool_scale`、`baseline_priming_scale` 传播到 cell 的 `kpna_tot_nM`/`stat1_tot_nM`/`g_base`**（否则这三个参数不进入 ODE，属结构性 zero）。
- 4 个异二聚体受体灵敏度规则（`load_hpa_cell_profiles_variant`）：`sqrt`（名义）、`pseudocount_0.05`、`pseudocount_1.0`、`arithmetic`；`sqrt` 变体与 WP1.1 `load_hpa_cell_profiles` 的逐细胞分量差 = **0.0**。
- 合成“中位细胞” `median_cell_154`：154 类 HPA 细胞各特征中位数（`r_i=0.8244`, `r_iii=0.8737`, `g_base=0.9994`, KPNA `(40.86,16.12,19.78)` nM, STAT1 200 nM）。
- `apply_phase_axes(cell, params, kappa_scale, kpna_scale, tone_scale, feedback_scale)`：四相位轴的唯一实现（tone 同时缩放 `r_i`,`r_iii`,`g_base`；feedback 同时缩放 `eta_socs1`,`eta_usp18`）。
- 数值验证（见证 `verify_wp1_2/VERIFY_REPORT.md` §A–B）：
  - fast QSS vs WP1.1 参考 QSS（8 细胞 × 3 病毒）：**max rel diff L_isg = 1.632614e-09**（阈值 1e-8，余量 6.1×）；
  - 生产容差 vs 收紧容差（3 细胞 × 3 病毒）：**4.3030e-10**。

**结构零敏感性（必须显式写，不能当采样噪声）**：
1. `kon_vp24` 在精确 QSS 后不出现（只通过 $K_{d,V}$ 进入），不在 29 维空间；
2. `baseline_priming_scale`（缩放 `g_base`）对 $\Delta R$ 解析恒为 0（`g_base` 只给 $G(t)$ 加常数偏移，差分抵消；probe |ΔΔR|=1.46e-7 属 solver 容差），但对 $\Delta R_{rel}$ 有效（名义 0.28331 → u=1 0.13708）。

---

## 2. 文献实测亲和力标定（`wp1_2_affinity_calibration.py`）

**输入**：Schwarz et al. *J Virol* 2017（`PMID 27974555`, `PMC5286879`）实测 $K_d$ ± SD（nM）——
eVP24：KPNA1 `13.3±3.9`、KPNA5 `9.77±1.2`、KPNA6 `5.33±1.5`；bVP24：KPNA1 `69.7±11.0`、KPNA5 `43.3±7.1`、KPNA6 `49.0±4.2`；Xu et al. *Cell Host Microbe* 2014（`PMID 25121748`, `PMC4188415`）：PY-STAT1 与 KPNA 约 `1–10 µM`（名义 5 µM）。

**解析名义值**（`analytic_nominal`）：$\kappa=[5.2406, 4.4319, 9.1932]$（KPNA1/5/6），$\max\Delta\phi=[0.3920, 0.3559, 0.5040]$。

**Monte Carlo（n=10,000，截断正态 >0，seed=20261220）**：

| 亚型 | $\kappa$ 中位 [2.5%, 97.5%] | $\max\Delta\phi$ 中位 [2.5%, 97.5%] |
|---|---|---|
| KPNA1 | 5.290 [2.915, 13.586] | 0.3939 [0.2613, 0.5732] |
| KPNA5 | 4.414 [2.843, 6.506] | 0.3550 [0.2555, 0.4367] |
| KPNA6 | 9.240 [5.675, 20.640] | 0.5049 [0.4087, 0.6392] |

- **排序稳定性**：$P(\kappa_6>\kappa_1>\kappa_5)=0.5729$；$P(\kappa_6\ \text{最大})=0.8786$；$P(\kappa_6>\kappa_5)=0.9911$；$P(\kappa_5\ \text{最小})=0.6854$。严格序概率（降序）：`6>1>5` 0.5729、`6>5>1` 0.3057、`1>6>5` 0.1125、其余 3 序合计 0.0089。
- **Kd 误差传播到模型**（5 细胞 × 1,000 抽样，`cell_kd_propagation.per_cell`）：
  - `median_cell_154`：ΔR 名义 171.985 → 中位 **170.322** [138.329, 202.189]，$P(\Delta R>0)=1.0$，rel_dev 中位 −0.0097；
  - `pdcs`：583.371 → **585.147** [490.420, 689.944]，$P=1.0$；
  - `enterocytes`：358.817 → **356.141** [289.316, 415.478]，$P=1.0$；
  - `urothelial cells`：549.358 → **548.242** [437.657, 681.907]，$P=1.0$；
  - `retinal pigment epithelial cells`：**0（退化细胞：双零受体，ΔR 与 Kd 无关）**。
- **$K_{d,S}$ 序扫描**（`kd_pstat1_scan`，名义 5,000 nM；相对变化）：
  - `median_cell_154`：1,000 nM **+131.181%**、2,500 **+65.513%**、10,000 **−52.214%**；
  - `enterocytes`：+87.090% / +65.348% / −57.713%；
  - `pdcs`：−37.002% / −3.308% / −24.886%；`urothelial cells`：−35.045% / −1.611% / −27.270%。
  - 结论：$K_{d,S}$（$\Pi_4$）**不是可忽略参数**，其对 $\Delta R$ 的方向依细胞/$\kappa$ 区间而异（非单调），需实测约束。

**输出**：`wp1_2_affinity_calibration.json`、`wp1_2_affinity_calibration_cells.tsv`（门禁 `gates.*=true`，`all_gates_pass=true`）。

---

## 3. 10,000 组 LHS + Sobol（`wp1_2_lhs_sobol.py`）

### 3.1 LHS 10,000（29 维，seed=20261220，`median_cell_154`，失败 0 / 非有限 0）

| 输出 | 中位 | 95% 区间 [2.5%, 97.5%] | mean | min | max |
|---|---:|---|---:|---:|---:|
| $\Delta R$ | **4.92124** | **[4.0832e-05, 1823.2689]** | 203.6372 | −6.4999e-08 | 26196.3975 |
| $\Delta R_{rel}$ | **0.0185037** | **[2.2258e-07, 0.407133]** | 0.0768943 | −6.8122e-11 | 0.767533 |

- **$P(\Delta R>0)=0.9999$（9999/10000）**；唯一负值 sample_id 9491 = −6.50e-08（`L_ebov` 954.155210562 vs `L_bdbv` 954.155210497，数值零；|ΔR|<1e-6 共 92 例、<1e-3 共 625 例——近零样本符号不具机制含义）。
- 名义参考：`L_mock` 607.0502 / `L_ebov` 154.3152 / `L_bdbv` 326.3002 / $\Delta R$ **171.9850** / $\Delta R_{rel}$ **0.28331**（名义点位于 LHS 分布高位）。
- 设计诊断：unit-space 均匀性 max KS D=1.0e-4；列间 max|Spearman|=0.03141。

### 3.2 PRCC（Spearman 秩偏相关，控其余 28 参数，df=9970）

- **ΔR top-8**：`beta_g_scale` **+0.39859**（t=43.40，p double 下溢记 0.0）→ `k_g_nM_scale` −0.30973（p=1.1821e-220）→ `delta_g_scale` −0.29344（p=3.1197e-197）→ `stat1_pool_scale` +0.26969（p=9.7241e-166）→ `n_hill` −0.25277（p=3.5729e-145）→ `k_dephos_nuc_scale` −0.25160（p=8.5051e-144）→ `k_phos_scale` +0.20387（p=4.8913e-94）→ `sigma_v_scale` +0.16736（p=1.4864e-63）。
- **ΔR_rel top-8**：`n_hill` −0.22859 → `beta_g_scale` +0.21060 → `baseline_priming_scale` −0.19780 → `k_g_nM_scale` −0.18309 → `stat1_pool_scale` +0.17964 → `sigma_v_scale` +0.17266 → `kpna_pool_scale` −0.17013 → `k_dephos_nuc_scale` −0.14797（全部 p<1e-49）。
- **不能把 PRCC 当方差分解**：`kpna_pool_scale` 对 ΔR 的 PRCC=−0.0489（秩 19）但 Sobol ST=0.4975（秩 2）——ΔR 对其呈**非单调**（0.1×/1×/10× 端点：5.1141 / 171.9850 / 23.7188）；`delta_v_free_scale` PRCC=−0.1528（秩 10）但 S1≈−0.0022、ST=0.3849（纯交互）。

### 3.3 Sobol（Saltelli 2010；N=1024，D=10 预声明 Π 群参数；12,288 评估；bootstrap 1000）

**ΔR**（V=25709.5237）按 ST 排名：

| 秩 | 参数 | S1 [95% CI] | ST [95% CI] |
|---:|---|---|---|
| 1 | `stat1_pool_scale` | 0.2342 [0.1676, 0.3101] | **0.5334** [0.4624, 0.6195] |
| 2 | `kpna_pool_scale` | 0.0811 [0.0171, 0.1514] | **0.4975** [0.4263, 0.5757] |
| 3 | `sigma_v_scale` | 0.1038 [0.0426, 0.1733] | **0.4907** [0.4140, 0.5720] |
| 4 | `delta_v_free_scale` | −0.0022 [−0.0453, 0.0401] | **0.3849** [0.3202, 0.4606] |
| 5 | `k_phos_scale` | 0.0763 [0.0297, 0.1286] | **0.3474** [0.2926, 0.4083] |
| 6 | `kd_pstat1_scale` | 0.0470 [0.0046, 0.0922] | 0.1564 [0.1270, 0.1900] |
| 7 | `kd_bdbv_scale` | 0.0141 [−0.0066, 0.0342] | 0.0793 [0.0617, 0.0972] |
| 8 | `rho_stab` | 0.0144 [−0.0110, 0.0383] | 0.0478 [0.0337, 0.0652] |
| 9 | `eta_socs1` | −3.24e-05 | 0.0180 [0.0140, 0.0231] |
| 10 | `eta_usp18` | 0.00185 | 0.0068 [0.0051, 0.0087] |

**ΔR_rel**（V=0.0163788）按 ST：`sigma_v_scale` **0.5704** > `kpna_pool_scale` **0.5671** > `delta_v_free_scale` **0.4776** > `stat1_pool_scale` **0.4137** > `k_phos_scale` 0.2132 > `kd_pstat1_scale` 0.1314 > `kd_bdbv_scale` 0.1160 > `rho_stab` 0.0708 > `eta_socs1` 0.0065 > `eta_usp18` 0.0036。

- **强交互**：$\sum S_1(\Delta R)=0.5706$、$\sum S_T(\Delta R)=2.562$（ΔR_rel：0.5932 / 2.570）——参数效应高度非可加，单参数"重要性"须以 ST 报告。
- **条件性**：Sobol 是**条件方差分解**（其余 19 参数固定在名义值、10 参数在各自 [lo,hi] 先验内）；与 29 维 LHS 边际分布（median 4.92 远低于名义 171.99）不可混读——后者是"全不确定空间"的结果。
- **Ishigami 自检（N=4096，同估计量实现）**：实测 S1=[0.31272, 0.44134, −0.00452]、ST=[0.54462, 0.42787, 0.24710]；max|dev| **S1 0.00452 / ST 0.01453**（门禁 ≤0.05）。复核方用同一实现/记录种子复算 **bit-exact（差 0.0）**，独立种子亦 ≤0.012。

**输出**：`wp1_2_lhs_10k_samples.tsv`（10,000×30）、`wp1_2_lhs_10k_outputs.tsv`（10,000×6）、`wp1_2_lhs_prcc.tsv`（58 行）、`wp1_2_sobol_indices.tsv`（20 行）、`wp1_2_sobol_validator.json`、`wp1_2_lhs_sobol_summary.json`。

---

## 4. M1/M2/M3 机制相图 + 47 类 Q2 定位（`wp1_2_phase_map.py`）

判定规则（冻结在 SPEC §3.3）：`tone_lo=tone/1.25`、`tone_hi=tone×1.25`；`slope=ΔR(hi)−ΔR(lo)`；`sign>0→M1`、`sign<0→M2`、`=0→flat`；**M3（优先）= max(ΔR_rel_lo, ΔR_rel_hi) < 0.02**。

### 4.1 网格相位（grid cell = `median_cell_154`，25×25）

| 网格 | 轴 | M1 | M2 | M3 | flat |
|---|---|---:|---:|---:|---:|
| **G1** | `kappa_scale` (0.3–3) × `kpna_scale` (0.1–10)，tone=1, feedback=1 | **529** | **63** | **33** | 0 |
| **G2** | `tone_scale` (0.1–10) × `feedback_scale` (0–2)，kappa=1, kpna=1 | **625** | **0** | **0** | 0 |
| 合计 | — | 1154 | 63 | 33 | 0 |

- **G1**：M3 集中于低 $\kappa$（0.3–0.862），M2 集中于高 KPNA（5.62–10）× 任意 $\kappa$；G1 存在相邻符号翻转（沿 kappa 1 处、沿 kpna 25 处，1 行同时含正负号）；max ΔR_rel 范围 [0.00488, 0.510]。
- **G2**：**全平面 M1**（slope 7.18–103.2），无 M1/M2 边界、无 M3（max ΔR_rel 0.173–0.373 ≥0.02）。这是**真实结果**，不是漏算；说明在 kappa=kpna=1 的横切面上，**"tone × feedback" 平面内看不到 M2 翻转**——M2 需要高 KPNA 或高 $\kappa$ 的配合（见 G1 与细胞层）。
- 判据鲁棒性：1250 网格点中 `min|maxΔR_rel−0.02|=8.12e-5`、`min|slope|=0.0773`，无贴阈值临界行（复核方独立复算 0 mismatch）。

### 4.2 154 细胞逐细胞相位（名义参数）

- `phase_counts`：**M1 140 / M2 3 / M3 11 / flat 0**；`phase_M1M2_nominal`：M1 142 / M2 3 / flat 9（9 个 flat 恰为双零受体细胞，ΔR≡0）。
- **M2（3）**：`neutrophils`、`b-cells`、`epicardial cells`。
- **M3（11）**：`adrenal medulla cells`、`cone photoreceptor cells`、`erythrocytes`、`hepatic stellate cells`、`megakaryocytes`、`myosatellite cells`、`oocytes`、`respiratory ionocytes`、`retinal ganglion cells`、`retinal pigment epithelial cells`、`thymic myoid cells`（= 9 个双零受体 + `megakaryocytes`/`oocytes`（仅 R_III=0，ΔR 0.19097 / 0.053438 但 ΔR_rel<0.02，ΔR 非零））。
- `phase_critical`（阈值 `median_154(|slope_rel|)=0.279215`，跑前冻结）：**77**。

### 4.3 反馈翻转（显式标出，绝不隐藏）与"M1→M2 翻转"

- 反馈 5 水平 `fb ∈ {0, 0.5, 1.0, 1.5, 2.0}` 的 slope 符号序列：`feedback_flip` = **28 个细胞**，符号序列三型：
  - `-++++` 21 个；`--+++` 5 个（microglia, ocular epithelial cells, thymocytes, mesothelial cells, myonuclei）；`---++` 2 个（b-cells, epicardial cells）；
  - **28/28 方向均为 M2→M1**（反馈增强把 M2 翻回 M1）；**非单调翻转 0**。
- **严格限定语（复核 NOTE-2）**：**"无 M1→M2 单调翻转"仅成立于反馈扫描 fb 0→2 的单调方向**。若以 nominal(fb=1) 为锚：**26 个**细胞 nominal-M1 但在某个反馈水平降到 M2，**2 个**（b-cells、epicardial cells）nominal-M2 但在某水平升到 M1。**不得**写成"不存在任何 M2 状态"。逐条记录见 `wp1_2_phase_summary.json → cells_154.m1_to_m2_flip_records`（28 条，`flip_direction` 全为 `M2->M1`）。

### 4.4 47 类 `Q2_highD_lowK` 定位（关键回答）

- **47/47 全部在 M1**（M1 47 / M2 0 / M3 0 / flat 0）；`feedback_flip` **2**（`cdc`、`endometrial glandular cells`）；`phase_critical` **22**。
- 其余 107 类：M1 93 / M2 3 / M3 11；flip 26；critical 55。
- **Fisher 精确检验（two-sided）**：
  - `feedback_flip`：[[2,45],[26,81]]，**OR=0.13846，p=0.0026265**（Q2 4.26% vs 其余 24.30%）；
  - `phase_critical`：[[22,25],[55,52]]，**OR=0.832，p=0.72658**（Q2 46.8% vs 其余 51.4%）；
  - 次要（描述性）：M3 Q2 vs other [[0,47],[11,96]] OR=0.0，p=0.01895；非 M3 中 M1 vs M2 [[47,0],[93,3]] p=0.55087。
- **解读**：47 类 Q2 **不落在相变临界敏感带内**（critical 无富集，p=0.727）；相反，它们**显著更少**在反馈扫描中翻转（p=0.00263）——即 Q2（高 Δ/低 KPNA）在当前参数空间内是**相位稳定的 M1 区**，不是临界带细胞。这一结果否证了"Q2 分歧细胞=相变临界带"的猜测（应以数据为准，不得改口）。

### 4.5 名义对账（两个口径分开列）

- vs **WP1.1 参考 QSS**（`solve_qss_ode`, rtol=1e-10, atol=1e-12, n_eval=145；12 细胞 × 3 病毒）：max rel diff L_mock 1.63e-9、L_ebov 7.90e-10、L_bdbv 5.18e-10、**ΔR 1.03e-9**（≤1e-8 通过）。
- vs **WP1.1 冻结名义 TSV**：max|ΔΔR|=16.4675（max rel 4.607%，ΔR_rel 4.593%，L_mock 1.282e-4）——该 TSV 由 **15 状态 full ODE** 生成，与 6 状态 QSS 的约化差同源（WP1.1 记录 `full_vs_qss_L_isg_rel_diff.nominal_kon=5.066e-3`），**非容差误差**（pdcs full-ODE 复算与 TSV ΔR 差 0.0 已核）。任何混引 WP1.1 名义 ΔR 与 WP1.2 QSS ΔR 的场合必须标注口径。

**输出**：`wp1_2_phase_grid_G1.tsv`、`wp1_2_phase_grid_G2.tsv`、`wp1_2_phase_cells_154.tsv`、`wp1_2_phase_summary.json`。

---

## 5. HPA 零计数异二聚体敏感性（`wp1_2_heterodimer_sensitivity.py`）

- **零计数结构**（从原始 HPA 宽表独立复核）：`R_I=0` **20** 个（IFNAR2=0 → 20；IFNAR1=0 → 0）、`R_III=0` **18** 个（IFNLR1=0 → 11、IL10RB=0 → 10，并集 18）、**双零 9** 个。
- 四变体 × 154 细胞（616 行）：

| 变体 | ΔR>0 | ΔR=0 | ΔR 中位 | ΔR max | ρ vs frozen Δ | ρ vs sqrt | top20 Jaccard | bottom20 Jaccard |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `sqrt`（名义） | 145 | **9** | 178.529 | 583.371 | **0.5109**（p=1.28e-11） | 1.000 | 1.000 | 1.000 |
| `pseudocount_0.05` | 154 | 0 | 197.713 | 597.809 | **0.4788**（p=3.37e-10） | 0.9899 | 0.905 | 0.818 |
| `pseudocount_1.0` | 154 | 0 | 202.460 | 579.867 | **0.3624**（p=3.88e-6） | 0.9287 | 1.000 | 0.481 |
| `arithmetic` | 154 | 0 | 212.154 | 625.558 | **0.2985**（p=1.69e-4） | 0.8687 | 0.538 | 0.429 |

- **关键零计数细胞 ΔR（sqrt / pc0.05 / pc1.0 / arithmetic）**：
  - `retinal pigment epithelial cells`：**0 / 3.749 / 28.567 / 44.232**（rank 153→151→146→138）；
  - `retinal ganglion cells`：**0 / 123.424 / 370.075 / 468.145**（rank 152→102→27→11）；
  - `cone photoreceptor cells`：**0 / 124.404 / 323.924 / 426.793**（rank 147→100→40→15）；
  - `adrenal medulla cells`：0 / 26.985 / 124.325 / 157.700；`erythrocytes`：0 / 0.000693 / 0.0111 / 0.00242；`hepatic stellate cells`：0 / 10.906 / 70.438 / 85.872。
- **解读**：`sqrt` 规则把单亚基零计数（HPA mRNA dropout）硬判为受体灵敏度 0 → 9 个细胞 $\Delta R\equiv0$、18 个 R_III=0 细胞被压低；改用伪计数或算术平均后全部恢复为正并产生可观 $\Delta R$（如 RPE 0→28.6~44.2），但**排序稳定性中等**（与 sqrt 的 ρ 0.87–0.99，bottom-20 Jaccard 低至 0.43）。**结论**：零计数处理的规则选择对"低端"排名影响实质（尤其 RPE/视网膜/生殖系细胞——恰是 WP1 预测的关键细胞类型），必须作为敏感性报告并作为 WP3 一致性检查的预登记边界；**不得**把 RPE 的 ΔR=0 写成"模型预测无限制"。

**输出**：`wp1_2_heterodimer_cells.tsv`、`wp1_2_heterodimer_summary.json`。

---

## 6. 图件（`wp1_2_figures.py` → `figures/`）

| 图 | PNG/PDF | 主内容 |
|---|---|---|
| `fig_wp1_2_sobol_indices` | 2659×1411 @300dpi | ΔR / ΔR_rel 的 S1/ST 条形 + bootstrap 95% CI（ST 数值标注） |
| `fig_wp1_2_phase_map` | 2801×1191 @300dpi | (a) G1 相位热图+边界 (b) G2（全 M1）(c) 154 细胞 nominal ΔR–ΔR_rel 散点（Q2 菱形叠加，M3/M2/M1 配色） |
| `fig_wp1_2_heterodimer_sensitivity` | 2675×2197 @300dpi | (a–c) 三变体 vs sqrt 散点（双零细胞高亮） (d) 9 个关键细胞四变体热图 |
| `fig_wp1_2_lhs_uncertainty` | 2672×1171 @300dpi | ΔR / ΔR_rel 的 LHS 分布（log 轴，2.5/50/97.5 分位 + 名义值 + P>0） |

图注与数字溯源见 `fig_captions.md`；所有图英文字母标注、≥8 pt、300 dpi、viridis/Okabe-Ito；可用 `python wp1_2_figures.py` 一键重出。

---

## 7. 独立复核结论（verify-wp12，只写 `verify_wp1_2/`）

`VERIFY_REPORT.md` 判定：**10 门禁 → 9 PASS / 0 FAIL / 1 NOTE**（gate10 为"仅报告扫查"项，NOTE 即合规）；`VERIFY_RESULTS.json → all_gates_pass=true`。

| 门禁 | 结果 |
|---|---|
| 1 fast vs 参考 QSS | PASS（8 细胞×3 病毒，max rel 1.6326e-9） |
| 2 生产容差 vs 收紧 | PASS（4.3030e-10） |
| 3 Ishigami 自检 | PASS（记录种子复算 bit-exact；max 偏差 0.00452 / 0.01453） |
| 4 LHS n/范围/NaN/抽查 | PASS（n=10000、越界 0/29、20 行独立重算 max|ΔΔR|=1.4884e-7） |
| 5 Sobol 记账 | PASS（12,288 评估；ST≥S1−0.05；另独立重算 3072 样本，V 位级一致） |
| 6 零计数四变体 | PASS（616 行；profile max|Δ|=0.0；sqrt ΔR 154 细胞独立重算 max|Δ|=0.0） |
| 7 相图覆盖 | PASS（G1/G2 625 行；1250 行 label 复算 0 mismatch；M1→M2=0、M2→M1=28） |
| 8 Q2 覆盖 | PASS（47/47） |
| 9 亲和力 MC | PASS（n_mc=10000；5×1000；κ 独立复算 max|Δ|=0.0；P(κ6>κ1>κ5)=0.5729） |
| 10 禁用词扫查 | NOTE（25 命中：23 否定边界 + 2 SPEC 原文，无夸大主张） |

**复核方 NOTE（需保留）**：① `manuscript/`、`data/`、`研究进展与计划.md` 无登记基线 SHA-256，仅 mtime（早于本轮起点）证据；② "M1→M2=0" 的限定语（见 §4.3）；③ full-ODE vs QSS ~4.6% 层级差未重跑 15 状态 ODE 独立确认（不影响门禁）；④ 图件在复核窗口重出一次（01:13→01:16），K 节结论只对 01:16 版本（sha256 已记）；⑤ RPE 双零退化；⑥ gate10 两条非否定命中为 SPEC 词表原文。

**保护区**：`log_change.py --verify` = ALL CHECKS PASSED（VJ v2 **39/39**、v20 **44/44**、台账 30/30 drift=0）；WP1.1 六文件 vs CHG-0003 **6/6 匹配**。

---

## 8. 复现命令

```powershell
# 系统 python = E:\Miniconda\python.exe (3.14.6 / numpy 2.5.2 / scipy 1.18.0)
cd <WORKSPACE>\analysis\flagship_v2_20261219\wp1_mechanistic_ode
python wp1_2_lhs_sobol.py            *> _lhs_sobol_run.log      # ~1740 s，4 workers
python wp1_2_phase_map.py            *> _phase_run.log         # ~355 s，3 workers
python wp1_2_affinity_calibration.py *> _affinity_run.log      # ~420 s
python wp1_2_heterodimer_sensitivity.py *> _heterodimer_run.log # ~255 s
python wp1_2_figures.py              *> _figures_run.log       # ~10 s
# 独立复核（113 s + 可选 370 s）
cd <WORKSPACE>\_coord\round_FLAGSHIP_UPGRADE_20261219\verify_wp1_2
python verify_wp1_2.py *> _verify_run.log
python <WORKSPACE>\_coord\round_FLAGSHIP_UPGRADE_20261219\log_change.py --verify
```

---

## 9. 未闭合风险 / 下一步

1. **$K_{d,S}$（$\Pi_4$）未实测约束**：一阶扫描 1–10 µM 使 ΔR 变化 −52%..+131% 且方向依细胞而异；需文献实测 $K_{d,S}$ 或作为 WP4/实验设计的目标参数。
2. **$\kappa$ 亚型排序非确定**：P(κ6>κ1>κ5)=0.5729；不能把"KPNA6 效应最大"写成确定事实，只能写"点估计排序 + 95% 区间重叠"。
3. **零计数规则依赖**：sqrt 下 9 细胞 ΔR≡0；伪计数/算术规则恢复但排序变化中等（ρ 0.87–0.99）；WP3 需预登记"不依赖零计数规则"的敏感性/主分析集合。
4. **Sobol 为条件分解**（10 参数、其余固定名义）；29 维边际下 ΔR 中位 4.92 远低于名义 171.99，报告不得混淆两口径。
5. **PRCC 与 Sobol 排序不一致**（非单调/强交互）：报告须以 Sobol ST 为主、PRCC 为辅。
6. **M2 区的参数条件**：G2 全 M1，但 G1 高 KPNA 带出现 M2（63 点）；154 细胞仅 3 个 M2，28 个随反馈由 M2→M1；不得把"tone×feedback 平面无翻转"推广为"任何参数下无 M2"。
7. **Q2=稳定 M1 区**（非临界带）——需在 WP2/WP3 以层间/外部数据检验，不能仅靠模型重述。
8. **full-ODE vs QSS 4.6% 层级差**：本 WP 全部 QSS 内部一致；若论文需引用 full-ODE 名义值，需另排 full-ODE 抽检。
9. **下一步**：**WP2.1**（跨图谱分层经验贝叶斯/拉普拉斯潜在 IFN-tone 模型 + 95% CI + $I^2$），随后 WP2.2/WP2.3；本次结果记入 `CHG-0004`。

---

## 10. 文件清单（本轮新增/修改，详见 CHG-0004）

- 共享层：`wp1_2_model.py`、`wp1_2_workers.py`、`WP1_2_SPEC.md`
- LHS/Sobol：`wp1_2_lhs_sobol.py`、`wp1_2_lhs_10k_samples.tsv`、`wp1_2_lhs_10k_outputs.tsv`、`wp1_2_lhs_prcc.tsv`、`wp1_2_sobol_indices.tsv`、`wp1_2_sobol_validator.json`、`wp1_2_lhs_sobol_summary.json`
- 相图：`wp1_2_phase_map.py`、`wp1_2_phase_grid_G1.tsv`、`wp1_2_phase_grid_G2.tsv`、`wp1_2_phase_cells_154.tsv`、`wp1_2_phase_summary.json`
- 亲和力标定：`wp1_2_affinity_calibration.py`、`wp1_2_affinity_calibration.json`、`wp1_2_affinity_calibration_cells.tsv`
- 零计数：`wp1_2_heterodimer_sensitivity.py`、`wp1_2_heterodimer_cells.tsv`、`wp1_2_heterodimer_summary.json`
- 图件：`wp1_2_figures.py`、`fig_captions.md`、`figures/fig_wp1_2_*`（4 组 PNG+PDF）
- 辅助：`bench_wp1_2_fast_solver.py`、`_mp_probe.py`、`_*.log`
- 复核：`_coord/round_FLAGSHIP_UPGRADE_20261219/verify_wp1_2/`（`verify_wp1_2.py`、`VERIFY_RESULTS.json`、`VERIFY_REPORT.md`、`verify_gate_rows.json`、`_sobol_repro_cache.json`）
- 文档/协调：本文件 `WP1_2_REPORT.md`、计划 `v1.3`、`_coord/INDEX.md`、`CHG-0004`
