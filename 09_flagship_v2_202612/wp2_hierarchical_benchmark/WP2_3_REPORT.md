# WP2.3 报告：全转录组多方法公平基准对比（26 套图谱 / 154 种 HPA 细胞）

- **日期**：`2026-12-20`
- **基线与隔离**：锚定只读 `投稿包_VirologyJournal_v2_20261212/` 与 WP2.2 扩展后 26 套信息量充足图谱（`213` 对、`188` 个去重 unique pools）；全产物写入 `analysis/flagship_v2_20261219/wp2_hierarchical_benchmark/`。
- **核心原则**：所有 11 个打分器在**完全一致的预处理**（HPA `18,399` 全完备基因无零插补；26 套图谱 `full_pb_cache/*_full_cpm.parquet` 全基因 `log2(CPM+1)`，面板最大偏差 `5.496e-05` float32 舍入；`DDX58` 仅在缺失时按 HGNC 官更解析至 `RIGI`）下零调参运行。**全部胜出、持平与落后结果如实同表呈现。**

---

## 1. 数据质控与前置门控

1. **HPA 全基因完备集质控**：原始 `data/hpa/rna_single_cell_type.tsv` 透视矩阵为 `(20151, 154)`，但含 `17,746` 个缺失单元格（来源于 10 类脑细胞 `19,580` 基因与 8 类肾细胞 `18,656` 基因的旧版构建子集）。本基准剔除任何细胞类型缺失的 `1,752` 个基因，保留 **`18,399` 全完备基因**（零人工插补 `0.0`），`DELTA6`、`KPNA3`、`ISG15_NON_DELTA6`（含 `DDX58→RIGI`）、`HALLMARK_IFNA_97` 与 `CytoSig`（`496/496`）保持 100% 覆盖，`PROGENy_JAKSTAT_500` 保持 `488/491`。
2. **冻结锚复核**：`DELTA6_frozen` 与 `VJ v2 Additional_file_2_Table_S1.csv` 跨 154 类细胞 Spearman `ρ = 1.00000000`。
3. **26 套图谱全基因缓存**：`wp2_3_full_pb_qc.json` 确认 `26/26` 图谱完成 Parquet 导出，与冻结面板 `CPM` 最大绝对差 **`5.496e-05`**，且零 `NaN/Inf`。
4. **OmniPath `CytoSig` 覆盖限制（诚实披露）**：本地获取的 OmniPath `CytoSig` 41 细胞因子子集含 `Q8IU54`（`IFNL1`）与 `P01579`（`IFNG`），**不含 I 型干扰素（`IFNA`/`IFNB`）**，因此 I 型特征由 `MSigDB Hallmark INTERFERON_ALPHA_RESPONSE`（97 基因）+ `PROGENy JAK-STAT`（499 加权基因）共同承担。

---

## 2. 主基准结果（全部 26 套图谱，`n = 213` 对；`B = 4,000` 配对自助法）

> **注意**：`p_two_vs_DELTA6 = 0` 表示 `4,000` 次配对 bootstrap 中无一次反号，对应报告下界 **`p < 2.5e-4`**（`1/4000`）。

| 方法 | 基因/模型来源 | 同法自洽 `ρ` | `ISG15_nonD6` `ρ` [95% CI] | vs `DELTA6` BH `q` | `HALL_IFNA_nonD6` `ρ` | vs `DELTA6` BH `q` | Top-25% AUC |
|---|---|---:|---:|---:|---:|---:|---:|
| **`PROGENy_JAKSTAT`** | 499 加权基因（ULM） | **0.651** | 0.522 [0.422, 0.617] | `<2.5e-4` | 0.528 | `<2.5e-4` | **0.816** |
| **`GSVA_HallIFNA`** | 97 基因（GSVA） | 0.541 | **0.530** [0.433, 0.619] | `<2.5e-4` | **0.554** | `<2.5e-4` | 0.805 |
| **`ssGSEA_HallIFNA`** | 97 基因（ssGSEA） | 0.500 | 0.485 [0.383, 0.580] | `0.0058` | 0.503 | `<2.5e-4` | 0.797 |
| **`theta_EB_LOAO`** | **6 基因 + 25 图谱折外 EB** | 0.592 | 0.483 [0.371, 0.588] | `<2.5e-4` | 0.464 | `<2.5e-4` | 0.790 |
| `CytoSig_IFNL1` | 500 加权基因（ULM） | 0.460 | 0.405 [0.289, 0.512] | `0.190` | 0.390 | `0.120` | 0.721 |
| `CytoSig_IFNG` | 500 加权基因（ULM） | 0.566 | 0.399 [0.278, 0.511] | `0.203` | 0.404 | `0.072` | 0.709 |
| **`DELTA6_frozen`** | 6 基因等权 z 均值 | 0.576 | 0.328 [0.188, 0.459] | ref | 0.295 | ref | 0.681 |
| `DeltaR_ODE_sqrt` | 6 基因 + 零样本竞争 ODE | 0.535 | 0.304 [0.168, 0.433] | `0.724` | 0.336 | `0.441` | 0.674 |
| `AUCell_HallIFNA` | 97 基因（AUCell） | 0.413 | 0.306 [0.168, 0.434] | `0.732` | 0.275 | `0.709` | 0.672 |
| `KPNA3_equal` | 3 基因（竞争轴） | 0.197 | -0.091 [-0.246, 0.062] | `<2.5e-4` | 0.065 | `0.029` | 0.426 |
| `KPNA3_kappa_wt` | 3 基因（`κ` 加权竞争轴） | 0.115 | -0.123 [-0.275, 0.029] | `<2.5e-4` | 0.031 | `0.012` | 0.404 |

分层稳健性（详见 `wp2_3_benchmark_summary.tsv`）：
- **去重 unique pools（`n = 188`）**：`PROGENy` `0.560`（AUC `0.844`）≈ `GSVA` `0.553`（AUC `0.840`）> `ssGSEA` `0.513` > `CytoSig_IFNG` `0.509` > `theta_EB_LOAO` `0.476`（vs `DELTA6` `0.382`，`q = 0.041`）。
- **新增 8 套图谱（`n = 73`）**：`PROGENy` `0.732`（AUC `0.900`）> `CytoSig_IFNL1` `0.718` > `ssGSEA` `0.697` > `GSVA` `0.691` > `theta_EB_LOAO` `0.618`（AUC `0.899`）> `DELTA6` `0.581`（AUC `0.856`）。

---

## 3. 基因重叠审计与严格零重叠敏感性检验（防审稿质疑）

| 签名 | 规范符号数 | 与 `ISG15_nonD6` (15) 重叠 | 与 `HALL_IFNA_nonD6` (95) 重叠 |
|---|---:|---:|---:|
| **`DELTA6`** | 6 | **0** | **0** |
| **`KPNA3`** | 3 | **0** | **0** |
| `HALLMARK_IFNA_97` | 97 | 9 | **95** |
| `PROGENY_JAKSTAT_500` | 499 | **15** | **87** |
| `CytoSig_IFNL1` | 500 | 6 | 32 |
| `CytoSig_IFNG` | 500 | 6 | 33 |

> 虽然 `HPA` 与 `CELLxGENE` 属不同测序平台（无同一样本泄漏），但 **`PROGENy_JAKSTAT` 与 `GSVA/ssGSEA` 与两个目标集共享 9–15/15 或 87–95/95 个同名基因**，而 `DELTA6`/`theta_EB_LOAO` 执行的是严格得多的**跨基因零重叠泛化**（`0/15`, `0/95`）。

为此追加了**严格零重叠目标 `HALLMARK_IFNG_NON_ALL`**（从 `HALLMARK_IFNG_200` 剔除上述所有方法用过的全部基因，剩 **`67` 个完全不相交基因**，各图谱表达 `64–66` 个，`wp2_3_overlap_and_disjoint.json`）：
- `PROGENy_JAKSTAT`：`0.610`（dedup `0.599`, `p = 4.10e-23`）
- `GSVA_HallIFNA`：`0.598`（dedup `0.598`, `p = 4.41e-22`）
- `ssGSEA_HallIFNA`：`0.594`（dedup `0.577`, `p = 1.03e-21`）
- **`DeltaR_ODE_sqrt`（6 基因零样本 ODE）：`0.560`（dedup `0.551`, `p = 5.89e-19`）** —— 跃升至第 4 位，反超 `DELTA6`、`theta_EB_LOAO`、`CytoSig_IFNG/IFNL1` 与 `AUCell`！
- `CytoSig_IFNG`：`0.542`（dedup `0.593`） / `CytoSig_IFNL1`：`0.500`
- `theta_EB_LOAO`：`0.489`（dedup `0.490`） / `DELTA6_frozen`：`0.482`（dedup `0.484`）
- `AUCell_HallIFNA`：`0.357` / `KPNA3_kappa_wt`：`0.357` / `KPNA3_equal`：`0.346`

---

## 4. 关键科学结论与边界

1. **如实报告方法定位**：在**仅看“基线 IFN/ISG 转录状态预测”**时，97–499 基因的 `PROGENy_JAKSTAT` 与 `GSVA_HallIFNA` 在跨平台 `ρ` 与 `AUC` 上显著胜出 6 基因静态面板 `DELTA6_frozen`（如 `0.52–0.53` vs `0.33`；严格零重叠集 `0.60–0.61` vs `0.48`）。因此，**不得再把静态 6 基因 `Δ` 宣称为“最优跨转录组 IFN 打分器”**。
2. **`theta_EB_LOAO` 的真实增量价值**：在不增加任何基因的前提下，仅通过分层贝叶斯经验收缩（25 图谱折外），`theta_EB_LOAO` 将 6 基因面板的跨基因泛化从 `0.328 → 0.483`（`+0.155`, `q < 2.5e-4`），`AUC` 从 `0.681 → 0.790`，**逼近 97 基因 `ssGSEA`（`0.485`/`0.797`）**，且附带可校准的不确定度 `SD`（供 WP5 BOED 使用）。
3. **双轴正交性与机制整合**：`KPNA3` 在 154 类 HPA 细胞上与全部 IFN 打分器呈弱负相关（`-0.26..-0.51`），证实其为**独立竞争轴**；而 `DeltaR_ODE_sqrt` 是唯一同时与 `DELTA6`（`+0.51`）与 `KPNA3`（`+0.30`）正相关的机械论读数，且在广谱炎症/IFN-γ 零重叠集上跃至 `0.560`。
4. **科学边界**：所有结果均系**稳态转录组基准**，不等于病毒滴度、蛋白丰度或 BDBV 限制证实；`AUCell` 针对稀疏单细胞设计，在稠密 pseudobulk CPM 上表现偏弱（`0.306–0.357`）。

## 5. 产物与复现命令

- 脚本：`wp2_3_extract_full_pb.py`、`wp2_3_run_benchmark.py`、`wp2_3_overlap_audit.py`、`wp2_3_figures.py`
- 主表：`wp2_3_hpa_154_scores.tsv`、`wp2_3_benchmark_pairs.tsv`、`wp2_3_benchmark_summary.tsv`、`wp2_3_hpa_method_corr.tsv`、`wp2_3_gene_overlap_audit.tsv`、`wp2_3_summary.json`、`wp2_3_overlap_and_disjoint.json`、`wp2_3_full_pb_qc.json`
- 图件（300 dpi PNG + PDF）：`figures/fig_wp2_3_{benchmark_forest,method_heatmap,stratified_auc}.{png,pdf}` + `wp2_3_fig_captions.md`
- 复现：依次运行上述 4 个 Python 脚本即可完整复现（固定种子 `20261220`）。
