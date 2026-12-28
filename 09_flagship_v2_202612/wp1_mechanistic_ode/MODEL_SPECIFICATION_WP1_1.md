# WP1.1 形式化动力学模型规范：VP24–KPNA1/5/6–PY-STAT1 竞争结合与 IFN-I/III–ISG–SOCS1/USP18 耦合 ODE

- **版本 / 日期**：`v1.0` / `2026-12-19`
- **锚定基线**：`投稿包_VirologyJournal_v2_20261212/`（Eq. 1–2、`Additional_file_2_Table_S1.csv`、`4U2X` 晶体界面与 Refs. 4–6）
- **科学边界**：本模型输出 $L(c, v)$ 与 $\Delta R(c)$ 为**无量纲相对抗病毒 ISG 暴露惩罚预测值**，严格用于定量刻画 M1 / M2 / M3 竞争机制的动力学条件与参数敏感性，**不等同于已实测的 BDBV/EBOV 病毒滴度或人体毒力**（D-026 继续有效）。

---

## 1. 参数溯源分级约定

每个参数在代码 `parameters_wp1_1.json` 中显式携带来源标签：
- **`[LIT]`**：直接取自经核验的一手实验文献（标注精确 PMID/PMCID 与测量误差）；
- **`[OBS]`**：直接取自项目冻结的 HPA 154 类人细胞参考表（`analysis/t4_ifn_landscape_20260925/hpa_ifn_landscape_wide.tsv` + `VJ v2 Table S1`）；
- **`[ASSUMED-SENSITIVITY]`**：文献未给出绝对胞内浓度或细胞类型特异值时的名义尺度参数（**必须在 WP1.2 的 10,000 组 LHS + Sobol 全局敏感性分析中跨越 ≥1–2 个数量级扫描**）。

### 已核验文献参数（`[LIT]`）

| 参数 | 物种/亚型 | 实测值 | 来源 |
|---|---|---:|---|
| $K_{d,V}$ (`eVP24`–`KPNA1`) | EBOV / KPNA1 | `13.3 ± 3.9 nM` | Schwarz et al., *J Virol* 2017 (`PMID 27974555`, `PMC5286879`) |
| $K_{d,V}$ (`eVP24`–`KPNA5`) | EBOV / KPNA5 | `9.77 ± 1.2 nM` | 同上（与 Xu 2014 `1–10 nM` 一致） |
| $K_{d,V}$ (`eVP24`–`KPNA6`) | EBOV / KPNA6 | `5.33 ± 1.5 nM` | 同上 |
| $K_{d,V}$ (`bVP24`–`KPNA1`) | BDBV / KPNA1 | `69.7 ± 11.0 nM` (`5.24×` 弱化) | 同上 |
| $K_{d,V}$ (`bVP24`–`KPNA5`) | BDBV / KPNA5 | `43.3 ± 7.1 nM` (`4.43×` 弱化) | 同上 |
| $K_{d,V}$ (`bVP24`–`KPNA6`) | BDBV / KPNA6 | `49.0 ± 4.2 nM` (`9.19×` 弱化) | 同上 |
| $K_{d,S}$ (`PY-STAT1`–`KPNA5`) | 宿主 cargo | `~1–10 µM`（名义 `5,000 nM`，较 eVP24 弱 ~`10³×`） | Xu et al., *Cell Host Microbe* 2014 (`PMID 25121748`, `PMC4188415`) |
| KPNA 依赖稳定化效应 | EBOV/BDBV | 敲低 KPNA1/5/6 缩短 eVP24 半衰期（CHX 8h 追踪）；bVP24 半衰期更短 | Schwarz et al., *J Virol* 2017 (`PMC5286879`) |

> **关键生物物理洞察**：相对 EBOV，BDBV VP24 对三个 NPI-1 亚型的削弱倍数**并非均匀**（`KPNA5: 4.43×` < `KPNA1: 5.24×` < `KPNA6: 9.19×`）。因此亚型分辨的竞争平衡在 `KPNA6`-富集与 `KPNA5`-富集细胞类型之间会产生内源差异；此外，KPNA 结合对 VP24 的降解保护（$\rho_{\text{stab}} = \delta_{V,b}/\delta_{V,f} < 1$）在低 KPNA 细胞中会进一步加速 bVP24 清除，形成**非线性耦合**。

---

## 2. 模块 A & B：完整 15 状态质量作用 ODE 系统

时间单位：`h`；浓度单位：`nM`（胞质参考体积 $V_c$，核质体积比 $r_{nc} = V_n / V_c$）。
下标 $i \in \{1, 5, 6\}$ 对应 `KPNA1`、`KPNA5`、`KPNA6`；病毒株 $v \in \{\text{mock}, \text{EBOV}, \text{BDBV}\}$。

### 2.1 状态变量（15 个非负状态）
1. 游离核转运蛋白（3）：$K_1, K_5, K_6$
2. 病毒–KPNA 复合物（3）：$C_{V,1}, C_{V,5}, C_{V,6}$
3. PY-STAT1–KPNA 复合物（3）：$C_{S,1}, C_{S,5}, C_{S,6}$
4. 游离胞质 VP24 与游离胞质 PY-STAT1（2）：$V_f, S_f$
5. 核内活性 PY-STAT1（1）：$S_n$
6. 双重负反馈蛋白（2）：$F_{\text{SOCS1}}, F_{\text{USP18}}$（分别代表 `SOCS1` 近端 JAK 阻尼与 `USP18` 特异 I 型 IFN 受体脱敏）
7. 整合抗病毒 ISG 效应状态（1）：$G_{\text{ISG}}$

### 2.2 控制方程

**（1）亚型分辨可逆竞争结合（$i \in \{1,5,6\}$）**
$$J_{V,i} = k_{\text{on},V} V_f K_i - k_{\text{off},V,i}(v) C_{V,i}, \qquad k_{\text{off},V,i}(v) = k_{\text{on},V} K_{d,V,i}(v)$$
$$J_{S,i} = k_{\text{on},S} S_f K_i - k_{\text{off},S} C_{S,i}, \qquad k_{\text{off},S} = k_{\text{on},S} K_{d,S}$$
核输入通量与核内去磷酸化回流：
$$J_{\text{imp},i} = k_{\text{imp}} C_{S,i}, \qquad J_{\text{exp}} = k_{\text{dephos}} S_n$$

**（2）KPNA 总量守恒方程**
$$\frac{dK_i}{dt} = -J_{V,i} - J_{S,i} + J_{\text{imp},i}$$
$$\frac{dC_{V,i}}{dt} = J_{V,i} - \delta_{V,b} C_{V,i}$$
$$\frac{dC_{S,i}}{dt} = J_{S,i} - J_{\text{imp},i}$$
*(注：为严格满足 KPNA 池精确守恒，复合物解离后 $K_i$ 释放回池；若启用 VP24 结合态降解 $\delta_{V,b} C_{V,i}$，则同步将 $+\delta_{V,b} C_{V,i}$ 回流至 $dK_i/dt$，代表 VP24 被泛素–蛋白酶体降解后释放载体 KPNA！)*

因此，**精确逐亚型守恒律**成立：
$$\frac{d}{dt}\bigl(K_i + C_{V,i} + C_{S,i}\bigr) \equiv 0 \implies K_i(t) + C_{V,i}(t) + C_{S,i}(t) = K_{i,\text{tot}}(c)$$

**（3）VP24 合成与 KPNA 保护性周转（Schwarz 2017）**
$$\frac{dV_f}{dt} = \sigma_V(v,t) - \sum_{i\in\{1,5,6\}} J_{V,i} - \delta_{V,f} V_f$$
总 VP24 动态质量守恒恒等式（供数值验收误差 $\le 10^{-10}$ 核查）：
$$V_{\text{tot}}(t) = V_f(t) + \sum_i C_{V,i}(t) = V_{\text{tot}}(0) + \int_0^t \Bigl[\sigma_V(v,\tau) - \delta_{V,f} V_f(\tau) - \delta_{V,b}\sum_i C_{V,i}(\tau)\Bigr] d\tau$$
当 $\alpha_{\text{stab}} = 0$ 时 $\delta_{V,b} = \delta_{V,f}$；当 $\alpha_{\text{stab}} = 1$ 时 $\delta_{V,b} = \rho_{\text{stab}} \delta_{V,f}$ with $\rho_{\text{stab}} < 1$（KPNA 结合保护 VP24）。

**（4）IFN-I / IFN-III 双通路受体磷酸化、STAT1 池守恒与核转位**
细胞类型 $c$ 的受体敏感度取异二聚体几何平均（符合受体配对形成质量作用）：
$$R_I(c) = \frac{\sqrt{\text{IFNAR1}(c)\cdot \text{IFNAR2}(c)}}{\bar{R}_I}, \qquad R_{III}(c) = \frac{\sqrt{\text{IFNLR1}(c)\cdot \text{IL10RB}(c)}}{\bar{R}_{III}}$$
考虑 `SOCS1` 对双通路 JAK 活化的广谱阻尼与 `USP18` 对 Type I 受体的选择性脱敏（经典生物学机制）：
$$\phi_{\text{act}}(c, t) = \frac{1}{1 + \eta_S F_{\text{SOCS1}}} \left[ \frac{u_I(t) R_I(c)}{1 + \eta_U F_{\text{USP18}}} + u_{III}(t) R_{III}(c) \right]$$
未结合胞质 STAT1 池记为 $S_0(t) = S_{\text{tot}}(c) - S_f(t) - \sum_i C_{S,i}(t) - r_{nc} S_n(t)$（**严格质量守恒**，由代数约束自动消除冗余状态，或显式积分校验误差 $\le 10^{-10}$！）：
$$\frac{dS_f}{dt} = k_{\text{phos}} \phi_{\text{act}}(c,t) S_0(t) - \sum_{i\in\{1,5,6\}} J_{S,i} - k_{\text{dephos,c}} S_f$$
$$\frac{dS_n}{dt} = \frac{1}{r_{nc}} \sum_{i\in\{1,5,6\}} J_{\text{imp},i} - k_{\text{dephos}} S_n$$
*(若包含胞质去磷酸化 $k_{\text{dephos,c}} S_f$，STAT1 仍严格守恒于 $S_{\text{tot}}(c)$！)*

**（5）ISG 效应程序与双负反馈动力学**
$$\frac{dG_{\text{ISG}}}{dt} = \beta_{G,0}(c) + \beta_G \frac{S_n^{n_H}}{K_G^{n_H} + S_n^{n_H}} - \delta_G G_{\text{ISG}}$$
$$\frac{dF_{\text{SOCS1}}}{dt} = \beta_{S,0} + \beta_S \frac{S_n^{n_H}}{K_S^{n_H} + S_n^{n_H}} - \delta_S F_{\text{SOCS1}}$$
$$\frac{dF_{\text{USP18}}}{dt} = \beta_{U,0} + \beta_U \frac{S_n^{n_H}}{K_U^{n_H} + S_n^{n_H}} - \delta_U F_{\text{USP18}}$$
其中 $\beta_{G,0}(c) = \delta_G G_{\text{base}}(c)$ 由 HPA 基线 `ISG15/MX1` priming 读数标定。

### 2.3 累计抗病毒暴露与衰减惩罚指标
在评估窗口 $t \in [0, T]$（默认 $T = 72\text{ h}$）内：
$$L(c, v) = \int_0^T G_{\text{ISG}}(t; c, v)\,dt, \qquad \Delta R(c) = L(c, \text{BDBV}) - L(c, \text{EBOV})$$
同时定义**归一化相对惩罚** $\Delta R_{\text{rel}}(c) = \Delta R(c) / L(c, \text{mock})$ 与 **PY-STAT1 核输入逃逸比** $\psi(c, v) = \frac{\int_0^T S_n(t;c,v)\,dt}{\int_0^T S_n(t;c,\text{mock})\,dt}$。

---

## 3. 模块 C：准稳态（QSS）约化与无量纲控制参数（Buckingham $\Pi$）

当结合/解离速率远快于转录/降解速率（$\epsilon = \delta_G / k_{\text{off},S} \ll 1$）时，三个复合物满足精确代数平衡：
$$C_{V,i} = \frac{V_f K_i}{K_{d,V,i}(v)}, \qquad C_{S,i} = \frac{S_f K_i}{K_{d,S}^{\text{eff}}}, \qquad K_{d,S}^{\text{eff}} = K_{d,S} + \frac{k_{\text{imp}}}{k_{\text{on},S}}$$
代入亚型守恒 $K_i + C_{V,i} + C_{S,i} = K_{i,\text{tot}}(c)$ 得精确游离载体分布：
$$K_i = \frac{K_{i,\text{tot}}(c)}{1 + \frac{V_f}{K_{d,V,i}(v)} + \frac{S_f}{K_{d,S}^{\text{eff}}}}$$
进而将 15 状态系统严格压缩为 **6 状态 QSS ODE**：$(V_{\text{tot}}, S_{ca}, S_n, F_{\text{SOCS1}}, F_{\text{USP18}}, G_{\text{ISG}})$（其中 $S_{ca} = S_f + \sum_i C_{S,i}$ 为胞质活性 PY-STAT1 总量，$V_f, S_f$ 由二维不动点在每步求解至残差 $\le 10^{-13}$，完整保留 $k_{\text{dephos,c}}$ 动力学精度）。

### 3.1 七个无量纲 $\Pi$ 群（缩放 $\tau = \delta_G t$，参考浓度 $K_{\text{ref}} = K_{d,V,\text{EBOV},5}$）
1. **$\Pi_1 = \boldsymbol{\kappa}_v = K_{d,V,i}(v)/K_{d,V,i}(\text{EBOV})$**：BDBV 实测矢量 `[5.24, 4.43, 9.19]`（`[LIT]` Schwarz 2017）；
2. **$\Pi_2 = \tilde{K}_{\text{tot}}(c) = \sum_i K_{i,\text{tot}}(c) / K_{\text{ref}}$**：宿主 KPNA 缓冲容量；
3. **$\Pi_3 = \tilde{V} = (\sigma_V / \delta_{V,f}) / K_{\text{ref}}$**：病毒 VP24 表达负荷（决定是否饱和宿主 KPNA 池）；
4. **$\Pi_4 = \gamma_S = K_{\text{ref}} / K_{d,S}^{\text{eff}}$**：VP24 相对 PY-STAT1 的竞争优势（$\sim 2\times 10^{-3}$，`[LIT]` Xu 2014）；
5. **$\Pi_5 = \rho_{\text{stab}} = \delta_{V,b}/\delta_{V,f} \in (0, 1]$**：KPNA 结合对 VP24 的降解保护因子；
6. **$\Pi_6 = \pi_{\text{IFN}}(c) = \frac{k_{\text{phos}}}{\delta_G}\bigl(u_I R_I(c) + u_{III} R_{III}(c)\bigr)$**：宿主基线 IFN 传感驱动；
7. **$\Pi_7 = (\eta_S, \eta_U)$**：负反馈阻尼强度（`SOCS1` 与 `USP18`）。

### 3.2 M1 / M2 / M3 机制涌现解析判据（无需手调！）
在弱 cargo 占有近似下（$S_f \ll K_{d,S}^{\text{eff}}$），游离 KPNA 逃逸分数为：
$$\phi_i(V_f, v) = \frac{1}{1 + V_f / K_{d,V,i}(v)}$$
对 EBOV vs BDBV 的**结合逃逸差** $\Delta \phi_i(V_f) = \phi_i(V_f, \text{BDBV}) - \phi_i(V_f, \text{EBOV})$ 关于 $V_f$ 在几何均值处 $V_f^* = \sqrt{K_{d,V,i}(\text{EBOV})\cdot K_{d,V,i}(\text{BDBV})}$ 取得极大值：
$$\max_{V_f} \Delta \phi_i = \frac{\sqrt{\kappa_{v,i}} - 1}{\sqrt{\kappa_{v,i}} + 1}$$
对实测 `Schwarz 2017` 亲和力比：
- `KPNA5` ($\kappa = 4.43$): 理论最大逃逸差 `0.356`；
- `KPNA1` ($\kappa = 5.24$): 理论最大逃逸差 `0.392`；
- `KPNA6` ($\kappa = 9.19$): 理论最大逃逸差 **`0.504`**（比 KPNA5 高 41.6%！）。

**三机制符号解析判定**：
- **M1（IFN-tone 单调放大区）**：当负反馈未饱和且 Hill 响应处于斜率递增/线性段（$\eta_S, \eta_U$ 中低、$\pi_{\text{IFN}}$ 未达平台），$\frac{\partial \Delta R}{\partial \pi_{\text{IFN}}} > 0$，高 `Δ` 细胞承受更大 $\Delta R(c)$；
- **M2（负反馈/平台翻转区）**：当高 $\pi_{\text{IFN}}$ 与强 $\eta_S, \eta_U$ 使 BDBV 下 $S_n$ 提前触及 Hill 饱和平台并诱发更强 `SOCS1`/`USP18` 回压时，额外逃逸的边际 ISG 增益被压缩甚至反转，$\frac{\partial \Delta R}{\partial \pi_{\text{IFN}}} < 0$；
- **M3（KPNA 稀缺/过剩吞没区）**：当 $\tilde{K}_{\text{tot}}(c) \ll \tilde{V}$（低 KPNA 且受 $\rho_{\text{stab}}$ 放大）导致总转运通量 $\sum_i K_{i,\text{tot}} \to 0$，或 $\tilde{K}_{\text{tot}}(c) \gg \tilde{V}$ 导致 VP24 无法耗尽游离 KPNA（两种病毒均 $\phi_i \to 1$）时，$\Delta R(c) \to 0$。

---

## 4. 数值验收门禁（WP1.1）

1. **守恒精度**：全 154 细胞 × 3 病毒条件，KPNA1/5/6、STAT1、VP24 动态质量守恒最大相对误差 $\le 10^{-10}$；
2. **求解精度**：`Radau` vs `BDF` 及 `rtol=1e-10` vs `1e-12` 对 $L(c,v)$ 与 $\Delta R(c)$ 的最大相对误差 $\le 10^{-8}$；
3. **极限解析一致性**：`V=0`、`κ=1`、`K_tot→0`、`fast-binding → QSS`、`non-negativity` 5 项全通过；
4. **基线对齐**：重算 154 细胞 `DELTA6` 与 `VJ v2 Additional_file_2_Table_S1.csv` 满足 `Spearman ρ = 1.0000`（154/154 一致）。
