# WP3 预注册统计检验方案（v1.0 — FROZEN）

- **冻结日期**：`2026-12-19`（**在读取任何 `NAIVE` 验证集表达数值、计算任何组间差异或相关性之前冻结！**）
- **锚定基线**：`投稿包_VirologyJournal_v2_20261212/`（39/39 磁盘快照哈希锁定）+ `补充实验计划_纯计算旗舰升级_20261219.md`
- **机器可读锁文件**：`analysis/flagship_v2_20261219/wp0_audit/WP3_PREREGISTRATION_FROZEN_v1_0.json`（SHA-256 写入 `CHG-0002`）
- **防作弊原则**：本方案一旦经 `CHG-0002` 存档锁定，**禁止**因后续检验不显著或方向相反而事后修改主假设、增删样本、翻转检验方向、替换基因集合或剔除阴性/反向数据集。任何必要的技术偏差（如某数据集缺基因或格式异常）必须另起修订案 `v1.1` 并写入新的 `CHG-XXXX`，同时保留 `v1.0` 结果并列呈现。

---

## 1. 冻结特征基因集与预处理口径（与 `VJ v2` 严格一致）

| 集合名 | 精确 HGNC 基因列表 | 来源依据 |
|---|---|---|
| **`DELTA6`** | `IFNAR1`, `IFNAR2`, `IFNLR1`, `IL10RB`, `ISG15`, `MX1`（三组等权：`TYPE_I` / `TYPE_III` / `PRIMING` 各 2 基因） | `VJ v2` Eq. 1 |
| **`KPNA3`** | `KPNA1`, `KPNA5`, `KPNA6`（竞争模型轴，**严禁并入 `Δ`**，遵循 D-025） | `VJ v2` Eq. 2 |
| **`STAT_FB5`** | `STAT1`, `STAT2`, `IRF9`, `SOCS1`, `USP18`（WP1 动力学/负反馈状态观测轴） | `VJ v2` Eq. 2 + WP1 |
| **`ISG17`** | `ISG15`, `MX1`, `MX2`, `OAS1`, `OAS2`, `IFIT1`, `IFIT2`, `IFIT3`, `BST2`, `RSAD2`, `USP18`, `STAT1`, `IRF7`, `IFI27`, `IFI6`, `DDX58`, `IFIH1` | `VJ v2` Additional file 1 / `gapd_rpe_ebov.py` |

**统一预处理与映射铁律**：
1. 计数型矩阵（`GSE163949`、`GSE243730`、`GSE213759`）：统一转为 `CPM` 后取 `log2(CPM + 1)`；全基因空间计算分母，不先按组间差异预筛选基因。
2. 转录本级 Salmon `quant.sf.gz`（`GSE312754`、`GSE312753`）：按**固定并存档哈希的 Ensembl GTF/BioMart 映射表**按基因求和 `NumReads`（及 `TPM`）后再按全基因 `CPM` 归一；多转录本/多 Ensembl 映射同一 HGNC 时，counts 求和、TPM 求和、标准化表格取均值前显式记录冲突数。
3. **`GSE267610` 符号方向锁定**：edgeR CSV 中 `CPM1` 为 IFN-α 处理组、`CPM2` 为 Mock 组，故 `logFC_IFN_vs_Mock = -logFC_raw`（**负值取反**）；验证锚为 `CPM1` vs `CPM2` 均值差符号必须与 `logFC_IFN_vs_Mock` 符号 100% 一致。
4. **基因缺失处置**：某数据集若缺失某集合中个别基因，主评分仅在**全部可用成员**上计算并显式标明分母 `k/m`；若 `DELTA6` 缺失 ≥2 个基因（`< 4/6`）或 `ISG17` `< 12/17`，该数据集不得用于该指标的主检验。
5. **供者/批次结构**：多重复多供者数据（`GSE312754` 3 供者×2 技重、`GSE213759` 多实验批 `UK4–8/NY3`）必须按供者聚合或引入供者/批次固定或随机效应，**严禁把供者内技术重复当作独立生物学样本**（防伪重复）。
6. **蛋白组映射（`PXD052223`/`PXD022868`/`PXD022836`/`PXD022906`）**：在 WP3.1 下载论文附表（`mmc7–mmc12.xlsx`、`s001.zip`）时记录文件 SHA-256、定量单位（LFQ/iBAQ/TMT ratio）与缺失率，使用 HGNC/UniProt 主键一对一或中位数聚合映射。

---

## 2. 主检验假设族（Confirmatory Primary Family，`m = 8`，统一 BH-FDR 控制 `q < 0.05`）

> 所有主检验均为**双侧（two-sided）**检验并预先声明预期方向（`expected_sign`）；**报告必须包含精确效应量、95% 置信区间（bootstrap 10,000 次或解析/精确区间）、原始双侧 p 值与 BH-FDR q 值**。不满足预期方向时必须标 `CONTRADICTORY / REVERSE`，严禁事后改单侧或删项。

| 假设 ID | 数据集（盲态） | 主检验科学问题 | 统计量与单元 | 预期方向 | 备择/失效边界解读 |
|---|---|---|---|---|---|
| **`H1_L1_mRNA_prot_267610`** | `GSE267610` + `PMC12136899` Table S2 (`NAIVE`) | HEK293 在 IFN-α 4h 与 20h 诱导态下，`ISG17` 及 `DELTA6` 成员的 mRNA 诱导量（`-logFC_raw`）与配对蛋白组 log2FC 是否正相关？（直接回应“mRNA ≠ 蛋白”边界） | 基因级配对 Spearman `ρ`（报告 4h、20h；主检取 `20h` 稳态蛋白响应，`ISG17` + 全交集双报） | `ρ > 0` | 若 `ρ` 接近 0 或 `IFN/KPNA` 受体蛋白未检出，明确报告 mRNA→蛋白解耦边界。 |
| **`H2_L1_panel_level_166877`** | `GSE166877` + `PXD022868` (`NAIVE`) | HOS 与 DBTRG-05MG ± IFN-α2b 24h 中，较高基线 `DELTA6` 的细胞系是否达到更高的 IFN 诱导后绝对 `ISG17` 水平（level）及更高蛋白层 ISG 丰度？ | 细胞系配对差（3 vs 3 重复，双细胞系，报告精确均值差 + Welch/置换 + 蛋白层一致方向；**注：n_cell=2，仅作效应方向与量级检验，不夸大跨细胞系 p 值**） | 同向（`high_baseline → higher_post_IFN_level`） | 若低基线株反而在 IFN 后绝对 `ISG17` 反超（类似 M2 headroom 翻转），明确记为支持 M2。 |
| **`H3_L1_primary_4lines_163949`** | `GSE163949` (`NAIVE`, 4 原代 GBM × ±IFN × 3 重复) | 在 4 株人原代 GBM 培养物中，未处理基线 `DELTA6` 是否与 IFN-α2b 24h 后**绝对 `ISG17` 水平**正相关（并对比基线 vs **倍数变化 fold induction**）？ | 4 株细胞均值 Spearman `ρ`（辅以重复级分层自助 CI 与混合效应斜率；同时双报 `level` vs `fold`） | `ρ(baseline, post_IFN_level) > 0` | `n_lines=4` 精确置换最小双侧 p = `0.083`（`2/24`），主报告须以精确效应量 + 混合模型斜率 CI + 与 `GSE46599` 元汇总呈现。 |
| **`H4_L2_vp35m_mddc_312754`** | `GSE312754` (`NAIVE`, 原代 MDDC, 3 供者 × 8/24hpi) | 同一丝状病毒科内，拮抗缺陷株 `EBOV/VP35m` 相对 WT `EBOV` 在高基线原代人 MDDC 中是否引发显著更高的 `ISG17` 诱导惩罚（供者内配对差）？ | 供者内配对差 `ΔISG17 = ISG17(VP35m) - ISG17(WT)`（按 24 hpi 为主时间点、8 hpi 辅报；`n=3` 供者均值 + 供者内混合效应模型 t/CI） | `ΔISG17 > 0` | 检验“丝状病毒拮抗缺陷在人原代髓系中产生正向 ISG 惩罚”的机制前提（注意这是 VP35 IID 缺陷，非 VP24 缺陷！）。 |
| **`H5_L2_vp35m_a549_vs_mddc`** | `GSE312753` WT A549 + `GSE312754` MDDC (`NAIVE`) | 对比高 `DELTA6` 原代 MDDC 与较低 `DELTA6` 肺上皮 A549（24 hpi），`EBOV/VP35m - EBOV` 的 `ISG17` 惩罚幅度及 `KPNA3` 协变量方向是否符合 WP1 动力学预期（M1 vs M2 vs M3）？ | 跨细胞类型双重差分 `DID = [ISG17(VP35m)-ISG17(WT)]_MDDC - [ISG17(VP35m)-ISG17(WT)]_A549`（交互项模型 + 分层 bootstrap 95% CI） | 按 **M1**：`DID > 0`（M2/M3 可为 `≤ 0`；**双侧报告**） | **核心机制判别锚！** 注意批次/供者/实验平台混杂（均属 `GSE312819` SuperSeries，须报告基线批次偏移并做 z 标准化敏感性）。 |
| **`H6_L3_iav_ns1_gradient_243730`** | `GSE243730` bulk + IFN 时间序列 (`NAIVE`, NHBE, `n=28` 列) | 流感 NS1 梯度衰减（`IAV-WT` → `IAV-NS1-T [30T]` → `IAV-dNS1`）是否在原代 NHBE 中呈现**单调递增**的 `ISG17` 宿主惩罚，且该惩罚谱与同实验内生 `IFN 4/6/12h` 应答特征正相关？ | 3 级有序趋势 Jonckheere–Terpstra 检验（WT < 30T < dNS1, 4 重复/级）+ 诱导谱 vs `IFN 12h` Spearman `ρ` | 单调递增（`WT < NS1-T < dNS1`）且 `ρ > 0` | 明确标定：NS1 为趋同 IFN 拮抗类比（非 BDBV VP24），检验“拮抗强度梯度 → 宿主 ISG 惩罚梯度”普遍性。 |
| **`H7_L3_scRNA_iav_tone_243730`** | `GSE243730` scRNA-seq (`NAIVE`, 10,342 NHBE 细胞) | 在单细胞分辨率下（NHBE 各上皮亚群），细胞类型基线 `DELTA6`（或 `WP2` 潜在得分）是否预测 `IAV-dNS1` 相对 `IAV-WT` 的病毒转录惩罚或细胞类型 `ISG17` 绝对响应水平？ | 亚群/pseudobulk 级 Spearman `ρ`（跨 ≥4 个可注释 NHBE 亚群；报告 `DELTA6` 与 `KPNA3` 双账户对比） | `ρ > 0`（按 M1 预测） | 若高 `DELTA6` 亚群承受更小惩罚或受 `KPNA3` / MOI 混杂主导，必须如实报道并作为 M2/M3 失效边界证据。 |
| **`H8_L3_orf6ko_rux_213759`** | `GSE213759` (`NAIVE`, `n=340`, 锁定 `UK5` 同批配对：`Calu3 Alpha WT` vs `AlphaOrf6KO` vs `AlphaOrf9bKO` @10/24h；辅 `Ruxolitinib` JAK 阻断) | 靶向同一核输入通路的 SARS-CoV-2 `ORF6` 缺失（`AlphaOrf6KO` vs `Alpha WT`）是否特异提升 `ISG17` 绝对响应，且 **`Ruxolitinib`（JAK1/2 抑制）** 是否显著消融该 `ISG17` 轴？（通路因果阴性/阳性对照） | 同批（`UK5`）24h `Orf6KO - WT` 均值差（双侧 t/置换 + 95% CI），对比 `Orf9bKO - WT` 及 `Ruxolitinib - untreated` | `Orf6KO > WT` 且 `Ruxolitinib < untreated` | `Primary HAE` 21 例与多 VOC 扩展作跨细胞系/跨变异株敏感性副分析（按批次调整）。 |

---

## 3. 探索性 / 条件性 / 非盲副轨清单（与主检验族 `m=8` 严格隔离，不混计 FDR）

1. **条件项 S1（`GSE330155`）**：WP3.1 Step 0 拉取 `pseudobulk.xlsx`（21.63 MB）后，若确认内含未刺激 Mock 对照，立即补充登记修订案 **`v1.1`** 将“原代人 HAE 亚群基线 `DELTA6` → IFN-β 绝对 `ISG17` 水平”升级为正式盲测检验 `H9`；若无 Mock，则仅报 IFN-β 刺激后跨供者（A/B/C/E）与跨亚群一致性。
2. **探索项 S2（`GSE249500`, `n=4` THP-1 ORF6）**：仅报告 `EV` vs `ORF6` 描述性 `ISG17` 均值差与 `DELTA5/6`（缺 `IFNLR1`），不做显著性声明。
3. **探索项 S3（`PMC13056009`, Ashander 2026 原代 RPE VP24）**：仅提取文中已发布 RT-qPCR/ELISA 汇总表/数据作为低 Δ RPE 靶向机制参照，明确标注非全转录组、无法计算 `Δ6`/`ISG17`。
4. **探索项 S4（`GSE312753` 6 株 A549 CRISPR KO）**：报告各 KO（`AXL`/`CXCL11`/`IDO1`/`IL-27`/`LRRC25`/`TRAC`）对 `EBOV/VP35m` `ISG17` 惩罚的调节幅度（次级机制注释）。
5. **探索项 S5（Schoggins 2011 / 2014 跨病毒 ISG 筛选表）**：WP3.3 若成功从 *Nature* 官网取得机读表，检验 `ISG17` 与 `DELTA6` 成员在跨病毒家族抗病毒效应中的富集排名。
6. **非盲复现对照（`NON-NAIVE`）**：`GSE46599`（HIV-1 面板）、`GSE342661`（原代鼻上皮 I vs III IFN）、`GSE100839`（ARPE-19 EBOV）、`GSE327707`、`GSE306664`、`GSE114905`、`GSE226106` —— 仅用于 **WP2 6 方法公平基准对比**与一致性对表，**严禁标称“新独立盲测验证”**。
7. **禁用隔离项（`EXCLUDE`）**：`GSE300073`/`GSE298600` 现有 CSV（无孔位对照）与 `GSE215433`（仅病毒 sgRNA）。仅在未来从 SRA FASTQ 完成可复核定量时才可单开 `v1.x` 副轨。

---

## 4. 公平基准对比接口（供 WP2.3 统一调用）

在全部纳入定量验证集中，同步盲评以下 7 套打分器（完全一致的预处理、基因映射与样本划分，不针对任何数据集单独调参）：
1. 冻结 `DELTA6`（`VJ v2` Eq. 1）；
2. WP2 分层贝叶斯潜在 IFN-tone 得分 $\hat{\theta}_c$；
3. WP1 动力学模型预测复制惩罚 $\Delta R(c)$；
4. `ssGSEA` / `GSVA`（MSigDB Hallmark `INTERFERON_ALPHA_RESPONSE`）；
5. `AUCell`（单细胞秩打分，针对 scRNA 集）；
6. `PROGENy`（JAK-STAT 通路权重）/ `CytoSig`（IFN1/IFNL 信号特征）；
7. 纯 `KPNA3` 竞争轴（含 `KPNA1/5/6` 亚型加权版）。

报告指标：Spearman `ρ`、分层 bootstrap 95% CI、配对 `ΔAUC`（含 DeLong/置换 p）、校准误差与简约性对比；**无论哪种方法胜出均如实报告**。

---

## 5. 绝对红线重申（延续 D-021 至 D-026 与 `VJ v2`）

- 禁止将 `GSE312754`/`312753`（VP35m）、`GSE243730`（NS1）、`GSE213759`（ORF6）结果写成“已证实 BDBV VP24 限制梯度”；
- 禁止声称公共计算验证可替代 BSL-4 BDBV–EBOV 同细胞配对实验；
- 禁止重开组织级 0/45（`GSE226106`）、GP–NPC1 进入路线、1 ns 隐式溶剂 MD 或种内协变叙事；
- 所有阳性、零效应与反向结果必须同表呈现。
