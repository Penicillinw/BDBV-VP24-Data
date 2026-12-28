# WP1.2 规范（冻结团队契约）：文献实测亲和力标定 + 10,000 LHS/Sobol + HPA 零计数敏感性 + M1/M2/M3 相图

- **版本 / 日期**：`v1.0` / `2026-12-20`
- **所属计划**：`补充实验计划_纯计算旗舰升级_20261219.md`（WP1.2）
- **上游冻结件**：WP1.1 `MODEL_SPECIFICATION_WP1_1.md`、`wp1_1_ode_model.py`（只读，**禁止修改**）
- **新增共享模块**：`wp1_2_model.py`（本 WP 的模型层契约；除 Lead 外只读）
- **科学边界**：本 WP 全部输出为**无量纲相对抗病毒 ISG 暴露指标**（$L(c,v)$、$\Delta R(c)$）与机制分类，**不是病毒滴度、不是人体毒力**（D-026 继续有效）；不重开组织级/器官嗜性/进入组合/结构能量排序。

---

## 1. 共享模型层 `wp1_2_model.py`（已实现，逐项校验通过后冻结）

1. `qss_equilibrium_fast(V_tot, Sca, k_tot, kd_v, kd_s_eff, virus)`：WP1.1 `qss_equilibrium_Vf_Sf` 的 2×2 Newton 精确重实现（同一方程组、同一 mock 分支），失败自动回退原函数。
2. `solve_qss_fast(cell, virus, params, rtol=1e-9, atol=1e-11, n_eval=145, method="LSODA")`：6 状态 QSS ODE 快速求解器，返回 `L_isg/L_sn/G_end/Vtot_end/Sn_peak`。
3. `delta_r_of(cell, params, rtol, atol, n_eval, need_mock=True)`：一次算 `L_ebov/L_bdbv/L_mock`、`DeltaR = L_bdbv - L_ebov`、`DeltaR_rel = DeltaR / L_mock`。
4. `PARAM_SPECS`：29 维参数空间（unit hypercube → `ModelParams`），`apply_vector(u, names)` 将 0–1 向量映射为 `ModelParams`，`apply_vector_full(u, names, cell) -> (cell2, params)` 额外把 `kpna_pool_scale`/`stat1_pool_scale`/`baseline_priming_scale` 传播到 cell 的 `kpna_tot_nM`/`stat1_tot_nM`/`g_base`（**LHS/Sobol 必须用 apply_vector_full**；`worker_unit_vectors` 已改用）；`nominal_unit_vector(names)` 给出复现 `ModelParams()` 名义值的 unit 向量；`phi_of` 返回物理值。`ALL_PARAM_NAMES` 给出顺序。
5. `load_hpa_cell_profiles_variant(params, receptor_variant)`：四个异二聚体受体灵敏度规则：
   - `sqrt`（WP1.1 名义：`sqrt(R1*R2)/median(nonzero)`）
   - `pseudocount_0.05`、`pseudocount_1.0`（先加伪计数再几何平均，再用各自 nonzero 中位数归一）
   - `arithmetic`（`(R1+R2)/2 / median(nonzero)`）
   `sqrt` 变体输出必须与 WP1.1 的 `load_hpa_cell_profiles` 逐细胞一致（与 WP1.1 名义 TSV 不重算，只核 cell profile 分量）。
6. `make_median_cell(profiles)`：154 类细胞各特征取中位数构成的合成“中位细胞”`median_cell_154`，作为全局敏感性主输出模型（次级robustness cell：`pdcs`、`enterocytes`、`retinal pigment epithelial cells`）。
7. 生产容差：**`rtol=1e-9, atol=1e-11, n_eval=145`**（`method="LSODA"`，已与 WP1.1 参考 QSS 在 n_eval=145 下对齐，实测相对差 ~1e-10）（写死在各脚本中；`verify_wp1_2.py` 用随机子样本对照 `rtol=1e-12` 与 WP1.1 参考 QSS 检验相对差 ≤ `1e-8`）。
8. 4 核并行：脚本用 `concurrent.futures.ProcessPoolExecutor(max_workers=4)`，worker 必须是**可 import 的模块级函数**（本环境 `bio_python` exec 命名空间不可 pickle）。运行时命令用系统 `python`（`E:\Miniconda`，Python 3.14.6）。

---

## 2. 参数空间（29 维；`PARAM_SPECS`）

| 组 | 参数 | 变换 | 范围 | 名义 |
|---|---|---|---|---|
| affinity | `kd_bdbv_scale` | log（乘 BDBV 三个 $K_d$） | `0.5–2.0` | 1.0 |
| affinity | `kd_pstat1_scale` | log | `0.2–2.0` | 1.0 |
| affinity | `kon_pstat1_scale` | log | `0.1–10` | 1.0 |
| transport | `k_imp_scale` | log | `0.1–10` | 1.0 |
| transport | `k_dephos_nuc_scale` | log | `0.1–10` | 1.0 |
| transport | `k_dephos_cyto_scale` | log | `0.1–10` | 1.0 |
| transport | `k_phos_scale` | log | `0.1–10` | 1.0 |
| transport | `r_nc` | loglin | `0.1–1.0` | 0.25 |
| pool | `kpna_pool_scale` | log | `0.1–10` | 1.0 |
| pool | `stat1_pool_scale` | log | `0.1–10` | 1.0 |
| vp24 | `sigma_v_scale` | log | `0.1–10` | 1.0 |
| vp24 | `t_v_rise_h` | loglin | `1–24 h` | 6.0 |
| vp24 | `delta_v_free_scale` | log | `0.1–10` | 1.0 |
| vp24 | `rho_stab` | lin | `0.05–1.0` | 0.30 |
| ifn | `u_ifn_i_scale` | log | `0.1–10` | 1.0 |
| ifn | `u_ifn_iii_scale` | log | `0.1–10` | 1.0 |
| isg | `beta_g_scale` | log | `0.1–10` | 1.0 |
| isg | `delta_g_scale` | log | `0.1–10` | 1.0 |
| isg | `k_g_nM_scale` | log | `0.1–10` | 1.0 |
| isg | `n_hill` | lin | `1–3` | 2.0 |
| feedback | `eta_socs1` | lin | `0–1.5` | 0.6 |
| feedback | `eta_usp18` | lin | `0–1.5` | 0.8 |
| feedback | `beta_socs1_scale` | log | `0.1–10` | 1.0 |
| feedback | `delta_socs1_scale` | log | `0.1–10` | 1.0 |
| feedback | `beta_usp18_scale` | log | `0.1–10` | 1.0 |
| feedback | `delta_usp18_scale` | log | `0.1–10` | 1.0 |
| feedback | `k_socs1_nM_scale` | log | `0.1–10` | 1.0 |
| feedback | `k_usp18_nM_scale` | log | `0.1–10` | 1.0 |
| isg | `baseline_priming_scale` | log | `0.1–10` | 1.0 |

> **权威范围以 `wp1_2_model.PARAM_SPECS` 为准**（`ALL_PARAM_NAMES` 给出 29 维顺序；`apply_vector(u, names)` 把 unit-hypercube 向量映射为 `ModelParams`）。

> 说明：`kon_vp24` 在精确 QSS 约化后**不出现**（只通过 $K_{d,V}$ 进入平衡），故不纳入 LHS；`kon_pstat1` 通过 $K_{d,S}^{eff}=K_{d,S}+k_{imp}/k_{on,S}$ 进入。此点在报告中显式说明，并作为一个“结构性零敏感性”的解析注记。**另一个结构性零敏感性**：`baseline_priming_scale`（缩放 `g_base`）只给 $G(t)$ 加常数偏移，$\Delta R=L_{\rm bdbv}-L_{\rm ebol}$ 对其恒为 0（$\Delta R_{rel}$ 仍依赖它，因 $L_{mock}$ 随之改变）——报告中须显式写明，不得当作采样噪声。

---

## 3. 四个子任务（并行，写范围互不重叠）

### 3.1 `wp1_2_affinity_calibration.py` → 文献实测亲和力标定与不确定性传播
- 输入：`parameters_wp1_1.json` 中 Schwarz 2017 六个 $K_d \pm$ 误差（eVP24: 13.3±3.9 / 9.77±1.2 / 5.33±1.5 nM；bVP24: 69.7±11.0 / 43.3±7.1 / 49.0±4.2 nM）、Xu 2014 $K_{d,S}\sim1$–10 µM。
- 做法：
  1. 10,000 次 Monte-Carlo 抽样（截断正态，正值截断；`seed=20261220`）→ 每亚型 $\kappa_i=K_{d,b,i}/K_{d,e,i}$ 与 $\max \Delta\phi_i=(\sqrt{\kappa_i}-1)/(\sqrt{\kappa_i}+1)$ 的分布（中位数、95% 区间）、排序稳定性 $P(\kappa_{KPNA6}>\kappa_{KPNA1}>\kappa_{KPNA5})$。
  2. 将 $K_d$ 测量误差传播到模型：对 `median_cell_154` 与 4 个锚细胞（`pdcs`、`enterocytes`、`retinal pigment epithelial cells`、`urothelial cells`）各做 1,000 组 $K_d$ 抽样 → $\Delta R$ / $\Delta R_{rel}$ 的分布；报告 $P(\Delta R>0)$。
  3. $K_{d,S}$ 序扫描：`1, 2.5, 5, 10 µM`（`use_celltype_stat1` 名义）→ $\Delta R$ 相对名义变化。
- 输出：`wp1_2_affinity_calibration.json`、`wp1_2_affinity_calibration_cells.tsv`。
- 门禁：$K_d$ 抽样数=10,000；细胞层抽样=1,000/cell；排序稳定性数值与解析 $\max\Delta\phi$ 一致性（同一 $\kappa$ 下解析式精确）。

### 3.2 `wp1_2_lhs_sobol.py` → 10,000 组 LHS + Sobol 一阶/总阶
- **LHS 10,000**：29 维 unit hypercube，`numpy` 自实现 LHS（每维分层置换），`seed=20261220`；主输出对象 `median_cell_154`；每样本算 `L_mock,L_ebov,L_bdbv,DeltaR,DeltaR_rel`。
  - 汇总：分布（median, 2.5%/97.5% 分位, min/max）、$\overline{\Delta R}$、`P(DeltaR>0)`。
  - **PRCC**（Spearman 秩偏相关，控制其余 28 参数）+ p 值（用 t 近似，报告精确到 4 位有效数字）。
- **Sobol（Saltelli 2010）**：预先声明 10 个“$\Pi$ 群”参数：
  `kd_bdbv_scale, kpna_pool_scale, sigma_v_scale, kd_pstat1_scale, rho_stab, k_phos_scale, eta_socs1, eta_usp18, delta_v_free_scale, stat1_pool_scale`。
  - A/B 独立 LHS 设计 `N=1024`（每维均匀）；`AB_i = A 的第 i 列换成 B 的第 i 列`；总评估 `N*(D+2)=12,288`。
  - 估计量：$S_i=\overline{f(B)(f(AB_i)-f(A))}/V$，$S_{T_i}=\overline{(f(A)-f(AB_i))^2}/(2V)$，$V=\mathrm{Var}([f(A),f(B)])$。
  - Bootstrap 1000 次（seed 固定）给出 95% 区间。
  - **估计量自检**：同一实现在 Ishigami 函数（$S_1=[0.3139,0.4424,0]$，$S_T=[0.5576,0.4424,0.2439]$）上复现；**自检用 N=4096**（与模型 Sobol 的 N=1024 不同的分辨率，仅作估计量正确性检验，见 §4 门禁 3），误差写入 `wp1_2_sobol_validator.json`。
- 输出：`wp1_2_lhs_10k_samples.tsv`（物理参数值）、`wp1_2_lhs_10k_outputs.tsv`、`wp1_2_lhs_prcc.tsv`、`wp1_2_sobol_indices.tsv`、`wp1_2_sobol_validator.json`、`wp1_2_lhs_sobol_summary.json`。

### 3.3 `wp1_2_phase_map.py` → M1/M2/M3 相图 + 47 类 Q2 定位
- 相轴（四维，名义点在中心）：
  1. `kappa_scale`：乘 BDBV $K_d$ 向量（0.3×–3×，log 网格）；
  2. `kpna_scale`：乘 KPNA 池（0.1×–10×，log 网格）；
  3. `tone_scale`：乘该细胞 `r_i`,`r_iii`,`g_base`（0.1×–10×，log 网格）；
  4. `feedback_scale`：乘 `eta_socs1` 与 `eta_usp18`（0–2，线性网格，0 表示无反馈）。
- **M1/M2 判定**：在网格点两侧 `tone × 1.25` 与 `tone ÷ 1.25` 分别求 $\Delta R$，记 `slope_sign = sign(ΔR(high) − ΔR(low))`；`slope_sign>0 → M1`，`<0 → M2`，`=0 → flat`。
- **M3 判定**：`max_{tone_lo,hi} (ΔR_rel) < 0.02`（相对 mock ISG 积分 <2%，即 VP24 结合差异被吞没）。阈值在规范里冻结，不得看结果后改。`tone_lo = tone/1.25`，`tone_hi = tone*1.25`。
- 网格：两张 2D 相位图（每张 `25×25`）：
  - G1：`kappa_scale × kpna_scale`（固定 `tone=1, feedback=1`）→ 同时给 `ΔR_rel` 与 M1/M2/M3 分类；
  - G2：`tone_scale × feedback_scale`（固定 `kappa=1, kpna=1`）。
  落盘 `wp1_2_phase_grid_G1.tsv`、`wp1_2_phase_grid_G2.tsv`。
- **154 细胞定位**（含 47 类 `Q2_highD_lowK`）：每细胞在名义参数下求 `ΔR`、`ΔR_rel`、M1/M2 斜率符号；
  - 负反馈翻转检查：`feedback_scale ∈ {0, 0.5, 1.0, 1.5, 2.0}` 各求一次斜率符号 → 若符号跨度包含正负，记 `feedback_flip=True`（显式标出，绝不隐藏）。
  - 临界带：`phase_critical = feedback_flip OR |slope_rel| < median(|slope_rel|)`（其中 `slope_rel = (ΔR_hi−ΔR_lo)/(0.5·(ΔR_hi+ΔR_lo)+1e-12)`，即斜率相对名义水平）。阈值在跑数据前冻结在此。
  - 报告 47 类 Q2 的 M1/M2/M3/flip/critical 计数与名单，与其余 107 类对比（Fisher 精确检验，报告 p 与 OR）。
- 输出：`wp1_2_phase_grid_G1.tsv`、`wp1_2_phase_grid_G2.tsv`、`wp1_2_phase_cells_154.tsv`、`wp1_2_phase_summary.json`。

### 3.4 `wp1_2_heterodimer_sensitivity.py` → HPA 零计数异二聚体敏感性
- 四个变体：`sqrt`、`pseudocount_0.05`、`pseudocount_1.0`、`arithmetic`。
- 每变体对 154 细胞在名义参数下求 `ΔR`、`ΔR_rel`、`L_mock`。
- 汇总：
  - 每变体 154 细胞的 `DeltaR`、`ΔR_rel`、与冻结 `delta_frozen` 的 Spearman（ρ, p）；与 `sqrt` 的 Spearman；
  - 零计数细胞清单：`n(R_I=0)`、`n(R_III=0)`、`n(双零)`；每变体 `ΔR=0` 细胞数；
  - 关键细胞（`retinal pigment epithelial cells`、`retinal ganglion cells`、`cone photoreceptor cells`、`adrenal medulla cells`、`erythrocytes` 等）逐变体 `ΔR`；
  - 排名变化：`ΔR` top-20 与 bottom-20 的 set 重叠（report Jaccard）。
- 输出：`wp1_2_heterodimer_cells.tsv`（cell × variant 长表）、`wp1_2_heterodimer_summary.json`。

### 3.5 图件（`wp1_2_figures.py`，由 figures-wp12 在以上输出完成后执行）
- 输出目录：`analysis/flagship_v2_20261219/wp1_mechanistic_ode/figures/`
- 至少 4 张 PNG（300 dpi）+ 对应 PDF：
  1. `fig_wp1_2_sobol_indices.png`：S1/ST 条形图（带 bootstrap 95% CI）。
  2. `fig_wp1_2_phase_map.png`：G1/G2 相位图热图 + M1/M2/M3 边界 + Q2 细胞叠加（以图例标注）。
  3. `fig_wp1_2_heterodimer_sensitivity.png`：四变体 ΔR 对比（关键零计数细胞高亮）。
  4. `fig_wp1_2_lhs_uncertainty.png`：LHS ΔR/ΔR_rel 分布 + 95% 带。
- 图件须英文标签/图例（避免 CJK 字体缺字）；不自造数字（全部取自已落盘 JSON/TSV）。

---

## 4. 验收门禁（`verify_wp1_2.py`，`all_gates_pass`）

1. `gate_fast_solver_match`：fast QSS vs WP1.1 参考 QSS 的 `L_isg` 最大相对差 ≤ `1e-8`（≥8 细胞 × 3 病毒，含 154 中位细胞与零计数细胞）。
2. `gate_production_tol`：生产容差 `rtol=1e-9, atol=1e-11` 对照 `rtol=1e-12` 最大相对差 ≤ `1e-8`。
3. `gate_sobol_estimator`：Ishigami 自检（N=4096，同一估计量实现）|S1−真值| ≤ 0.05、|ST−真值| ≤ 0.05。
4. `gate_lhs_n`：LHS 样本数 == 10,000，sampled 参数全部落在 [lo,hi]，无 NaN/failed solve。
5. `gate_sobol_n`：Sobol 评估数 == 12,288（N=1024, D=10），S1/ST 在 [−0.1, 1.1] 且 ST ≥ S1 − 0.05（数值噪声容差）。
6. `gate_heterodimer`：四变体均 154 细胞；`sqrt` 变体与 WP1.1 `load_hpa_cell_profiles` 的 cell-profile 分量最大绝对差 ≤ `1e-12`，且 `sqrt` 变体的 `DeltaR` 与“用同一 fast-QSS 求解器重算的名义参数 154 细胞”最大绝对差 ≤ `1e-6`。**注**：WP1.1 `wp1_1_nominal_154cells.tsv` 的 `DeltaR` 由 15-state full ODE (`solve_full_ode`) 生成，与 QSS 约化本身存在 ~0.5–4.6% 的模型层级差（WP1.1 已记录 full-vs-QSS `≈5.1e-3` 相对差，差分放大），因此与旧名义 TSV 的对比（max rel≈0.046, rho≈0.99994，见 `_heterodimer_run.log`）作为**已记录的方法学注记**，不作为 FAIL 判据。
7. `gate_phase_coverage`：G1/G2 网格完整（25×25）；M1、M2、M3 至少各出现一次；`feedback_flip` 细胞名单写入。
8. `gate_q2_coverage`：47 类 `Q2_highD_lowK` 全部在 `wp1_2_phase_cells_154.tsv`（47/47）。
9. `gate_affinity_calib`：亲和力 MC 抽样 10,000；报告 κ 排序概率与解析式一致；细胞层无 NaN。
10. `gate_no_forbidden_claims`：输出文本中禁止出现“viral titer”“virulence”“验证限制”等词（审计词表；只做报告扫查，不改数据）。

---

## 5. 写范围与禁止

- **允许写**：`analysis/flagship_v2_20261219/wp1_mechanistic_ode/` 下的**新文件**（含 `figures/` 子目录）；`_coord/round_FLAGSHIP_UPGRADE_20261219/verify_wp1_2/`（verify teammate）。
- **禁止改**：`wp1_1_ode_model.py`、`verify_wp1_1_ode.py`、`parameters_wp1_1.json`、`wp1_1_nominal_154cells.tsv`、`wp1_1_verification_report.json`、`MODEL_SPECIFICATION_WP1_1.md`（均已在 CHG-0003 冻结并受哈希追踪）；`投稿包_*`、`manuscript/`、`data/`、既有冻结 `analysis/`、`研究进展与计划.md`。
- 任何新增/修改文件必须在本轮最终 `CHG-0004` 中逐项登记 SHA-256（Lead 负责），团队内不得自行改动存档文件。
