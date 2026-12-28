# WP0.2 公开验证数据集下载尽调与准入裁定矩阵

- **审计日期**：`2026-12-19`（UTC 查询时间戳见 `wp0_2_metadata_audit.json`、`wp0_2_matrix_inspection.json`、`wp0_2_stage2b_inspection.json`）
- **活跃旗舰基线**：`投稿包_VirologyJournal_v2_20261212/`（39/39 磁盘 SHA-256 快照锁定于 `_coord/round_FLAGSHIP_UPGRADE_20261219/vj_v2_baseline_snapshot.sha256`；注记其内部 `SHA256SUMS.txt` 存在 2/39 建包后编辑失配：`Cover_Letter_VirologyJournal.docx` 与 `Manuscript_VirologyJournal_Research_v2_20261212.docx`，本轮未作任何改动）
- **历史冻结归档**：`投稿包_Virology_v20_20261024/`（44/44 SHA-256 零变动）
- **审计边界**：本阶段**仅核验**元数据、样本分组、重复数、供者结构、下载路径/字节/魔数、矩阵列名与基因覆盖（`Δ6` / `KPNA3` / `STAT_FB5` / `ISG17` 是否存在）；**零计算**任何生物学分组差异、相关系数或检验 p 值（严格预注册纪律）。

---

## 1. 逐资源尽调与准入裁定（15 项独立核查对象）

> 盲态分级定义：
> - **`NAIVE`**：在 `投稿包_VirologyJournal_v2_20261212/` 正文、补充材料及 `研究进展与计划.md` 中均**未引用、未分析**的全新盲测集；
> - **`NON-NAIVE`**：已在 `VJ v2` 中引用或历史目录中分析过，仅作**一致性对照/复现参考**，不得充当样本外盲测。

| 层级 | 资源编号 / 文献 | 物种 / 体系 / 样本量 `n` | 盲态 | 实际可用矩阵 / 附件与校验状态 | 核心基因覆盖（`Δ6` / `KPNA3` / `STAT_FB5` / `ISG17`） | 关键陷阱与风险发现 | **准入裁定** |
|---|---|---|---|---|---|---|---|
| **L1 蛋白+转录** | **`GSE267610`** (`PMID 40204275`, `PMC12136899`, *Mol Cell Proteomics* 2025) | `Homo sapiens`；HEK293 mock / IFN-α 4h / 20h（各 3 重复，`n=9`） | `NAIVE` | **已下载**：`All-TPM.tsv.gz`（5.18 MB，ENST 转录本级 190,432 行）、2 份 edgeR CSV（1.49/1.51 MB，基因级 60,676 行）；配套蛋白组 **`PXD052223`** + `PMC12136899` 附表 `mmc7–mmc12.xlsx`（Table S1–S6：蛋白组/IFN 蛋白/转录/磷酸化/验证激酶） | edgeR CSV：**`6/6`, `3/3`, `5/5`, `17/17`** | **⚠️ 符号方向陷阱**：edgeR CSV 中 `CPM1` 为 IFN 处理组、`CPM2` 为 Mock 组（如 `RSAD2` `logFC = -5.72`），故 `logFC` 为 `Mock vs IFN`，**WP3 必须取负值** (`-logFC`) 方表 IFN 诱导方向。`All-TPM.tsv.gz` 仅含 `ENST` ID，须映射 HGNC。 | **`PASS`（L1 主锚）** |
| **L1 多细胞系 IFN+蛋白** | **`GSE166877`** (`PMID 35563635`, `PMC9102229`, *IJMS* 2022) | `Homo sapiens`；HOS 与 DBTRG-05MG ± IFN-α2b 100 U/ml 24h（各 3 重复，`n=12`） | `NAIVE` | **已下载**：`CPMs_all.tsv.gz`（2.54 MB，15,006 行 × 24 列，显式 `HOS_IFN_1..3`/`HOS_K_1..3`/`DBTRG_IFN_1..3`/`DBTRG_K_1..3` + `gene_name`）；配套蛋白组 **`PXD022868`** + `ijms-23-05244-s001.zip` | `gene_name` 列：**`6/6`, `3/3`, `5/5`, `17/17`** | 须在 WP3.1 从原文/`s001.zip` 核实 `K` 为未处理对照（与 GSM `no treatment` 一致）并提取配对溶瘤病毒敏感性表型。 | **`PASS`（L1 主锚）** |
| **L1 多原代细胞 IFN+蛋白** | **`GSE163949`** (`PMID 34771433`, `PMC8582528`, *Cancers* 2021) | `Homo sapiens`；4 株成人原代 GBM（3821/4114/4446/5522）± IFN-α2b 1000 U/ml 24h（各 3 重复，`n=24`） | `NAIVE` | **FTP 验证**：虽提交者声明原始 FASTQ 丢失，但 `filelist.txt` 确认 24 份独立 `GSM*_counts.txt.gz`（总计 `RAW.tar` 5.98 MB，HTTP 206 验证）；已实下样本 `GSM4991066_3821a1.counts.txt.gz`（244 KB，58,185 行 × 2 列整数计数）；配套蛋白组 **`PXD022836`/`PXD022906`** + `cancers-13-05268-s001.zip` | 样本为纯 `ENSG` ID（需固定版本 Ensembl→HGNC 映射后确认覆盖） | 仅下载 24 份小计数文件即可（勿依赖缺失 FASTQ）；Ensembl ID 映射表版本与多对一聚合规则已在预注册方案中锁定。 | **`PASS`（L1 主锚）** |
| **L1 原代单细胞 IFN** | **`GSE330155`**（2026-11-16 公开，无 PMID） | `Homo sapiens`；原代人支气管上皮（NHBE）ALI + IFN-β 5' scRNA-seq（Donor A/B/C/E，`n=5` 文库） | `NAIVE` | **部分核验**：`filelist.txt` 确认 5 套单细胞 MTX（~200 MB/套，`RAW.tar` 1.12 GB，**不盲下**）+ **`GSE330155_scRNA_HAEifn_pseudobulk.xlsx`**（21.63 MB，HTTP 206 验证 XLSX 魔数 `504b0304`）；因 NCBI 单连接限速 ~23 KB/s，完整下载留作 WP3.1 Step 0 | 待 WP3.1 Step 0 打开 `pseudobulk.xlsx` 后确认 | **⚠️ 条件缺口**：5 个 GSM 标题均仅写 `scRNA HAE IFNb Donor ...`，尚未证实是否内含哈希混池的未刺激/Mock 对照。若无 Mock 对照，则仅能检验刺激后跨供者/跨细胞类型绝对水平排序（不可做基线→诱导配对）。 | **`PARTIAL`（条件纳入；WP3.1 Step 0 验表）** |
| **L2 高 Δ 肠类器官** | **`GSE300073`** (`n=18`) & **`GSE298600`** (`n=9`) (`PMID 41284734`, `PMC12698023`, *PLoS Pathog* 2025) | `Homo sapiens`；iPSC 来源近端/远端肠类器官感染 Mock / EBOV / MARV（1 & 3 dpi，各 3 重复） | **`NON-NAIVE`**（VJ v2 Ref. 15 已引） | 已核验只读本地缓存（与 FTP 字节数严格一致：`1,104,564` / `807,759` B，58,409 行）；**已通查 `PMC12698023` 全部 11 个补充文件**（S1–S3 表均为培养基/抗体，S1–S6 图，2 份审稿回复），**仍无**孔位对照表 | **`6/6`, `3/3`, `5/5`, `17/17`** | **❌ 致命缺陷**：矩阵列名仍为无元数据映射的孔位号 `MG-MA-13..30` 与 `S1..S9`，`overall_design` 与 GSM 注释自相矛盾，且既往冻结 R2c 跨库一致性检验失败（同为 3 dpi EBOV 相差 2.73 log2）。 | **`EXCLUDE`（现有 CSV 禁用；仅限未来 SRA 重定量副轨且须标非盲）** |
| **L2 低 Δ 视网膜 RPE（2026）** | **Ashander et al. 2026** (`PMID 41953650`, `PMC13056009`, *Molecular Vision*) | `Homo sapiens`；原代人 RPE 分离株转染 EBOV VP24 + poly(I:C) | `NAIVE` | **已拉取 NCBI PMC XML**（135 KB）：确认为 **RT-qPCR + IFN-β ELISA**（非转录组！），数据声明 `"All data generated or analyzed during this study are included in this published article"`，无 GEO/SRA 编号，XML 内 `suppl=0`（网站另挂 Appendix 1/2） | 仅针对作者所选 RT-qPCR 靶基因，无全基因矩阵 | 不能用于 `Δ6` / `ISG17` / WP2 6 方法基准盲测；仅可作低 Δ 原代 RPE 的靶向定性/半定量辅助锚。 | **`PARTIAL`（仅定向辅助锚，不入主矩阵基准）** |
| **L2 低 Δ 视网膜 RPE（2017）** | **`GSE100839`** (`PMID 28721309`, `PMC5512973`, *TVST* 2017) | `Homo sapiens`；ARPE-19 细胞系 Mock vs EBOV 24h（3+3，`n=6`） | **`NON-NAIVE`**（VJ v2 Ref. 22 及 `gapd_rpe_ebov.py` 已分析） | 已核验只读本地缓存（`1,152,413` B，26,485 行 × 7 列），列名显式为 `1_24C..3_24C` / `1_24E..3_24E` | **`6/6`, `3/3`, `5/5`, `17/17`** | 已分析过，**严禁充当盲测集**；永生化细胞系 + 单时间点 + 无 BDBV。仅作与 VJ v2 一致的复现对照锚。 | **`PARTIAL`（非盲一致性参照）** |
| **L2 丝状病毒 VP35 拮抗缺陷（原代）** | **`GSE312754`**（2026-11-27 公开，父系 `GSE312819`，无 PMID） | `Homo sapiens`；原代人单核来源树突状细胞（MDDC），3 供者 × 2 时间点（8/24 hpi）× 3 处理（Mock / EBOV / `EBOV/VP35m`）× 2 重复（`n=36`） | `NAIVE` | **`filelist.txt` 已下 + HTTP 200 实测**：**无需下载 2.89 GB `RAW.tar`（含大体积 bigWig）！** 每个 GSM 均有独立 **`*_quant.sf.gz`（~3.1 MB/份，36 份总计 ~110 MB）** 可直下 | 转录本 Salmon `quant.sf.gz`（需固定版本 tx→gene 汇总后在 WP3.2 验覆盖） | 高质量多供者配对丝状病毒拮抗缺陷对照（注意 `rep1/rep2` 为供者内重复，须按供者随机效应建模，防止伪重复！）。 | **`PASS`（L2 主锚）** |
| **L2 丝状病毒 VP35 拮抗缺陷（细胞系+KO）** | **`GSE312753`**（2026-11-27 公开，父系 `GSE312819`，无 PMID） | `Homo sapiens`；A549（WT + `AXL`/`CXCL11`/`IDO1`/`IL-27`/`LRRC25`/`TRAC` 6 株 CRISPR KO），Mock / EBOV / `EBOV/VP35m` 24 hpi（`n=46`） | `NAIVE` | **`filelist.txt` 已下 + HTTP 200 实测**：**无需下载 14.4 GB `RAW.tar`！** 每个 GSM 均有独立 **`*_quant.sf.gz`（~3.5 MB/份，46 份总计 ~160 MB；WT 核心 10 份仅 ~35 MB）** | 转录本 Salmon `quant.sf.gz`（WP3.2 tx→gene 汇总） | 主检验仅纳入 WT A549（Mock 4x / EBOV 3x / `EBOV/VP35m` 3x）；6 株 CRISPR KO 仅作机制敏感性副分析，不混入主效应。 | **`PASS`（L2 主锚）** |
| **L3 跨病毒：流感 NS1 梯度衰减** | **`GSE243730`** (`PMID 37876781`, `PMC10590924`, *Front Microbiol* 2023) | `Homo sapiens`；原代人支气管上皮（NHBE）bulk RNA-seq（28 样本列！）+ scRNA-seq（10,342 细胞，19 GSM） | `NAIVE` | **已下载**：`raw_counts.txt.gz`（811 KB，27,914 行 × 29 列，**含 Mock 4x、IFN 4/6/12h 各 2x、IAV HD 4x、dNS1 HD 4x、30T [NS1-T] 4x、dNS1 8/12/16hpi 各 2x**）、`barcodes.tsv.gz`（10,342）、`features.tsv.gz`（36,609）；`matrix.mtx.gz`（94.9 MB）留待 WP3.3 拉取 | bulk & scRNA features 均 **`6/6`, `3/3`, `5/5`, `17/17`** | **旗舰跨病毒基准**！同时提供 NHBE 自身 IFN 时间序列 + NS1 梯度衰减（WT → NS1-T → dNS1），**须严格标注“趋同拮抗类比，非 BDBV 实测”**。 | **`PASS`（L3 旗舰主锚）** |
| **L3 跨病毒：SARS-CoV-2 ORF6** | **`GSE215433`** (`PMID 37738983`, `PMC10750313`, *Cell Host Microbe* 2023) | `Homo sapiens`；A549-ACE2 Mock / WT / `dORF6`（`n=9`） | `NAIVE` | **已下载 `RAW.tar`（20 KB）**：仅含 `periscope_counts.csv.gz`（病毒 sgRNA 计数表：`sample,mapped_reads,gRNA_count,orf,sgRNA_count,coverage,sgRPTL,sgRPHT`） | **`0/6`, `0/3`, `0/5`, `0/17`（零宿主基因！）** | **❌ 致命陷阱（已拦截）**：GEO 补充文件无任何宿主表达矩阵，若强用须从 SRA FASTQ 重比对。已由 **`GSE213759`** 完整替代。 | **`EXCLUDE`（无宿主矩阵；已由 `GSE213759` 替代）** |
| **L3 跨病毒：SARS-CoV-2 ORF6 过表达** | **`GSE249500`** (`PMID 38514841`, *Nat Cell Biol* 2024) | `Homo sapiens`；THP-1 单核细胞 GFP-EV vs GFP-ORF6 + Pam3CSK4 4h（各 2 重复，`n=4`） | `NAIVE` | **已下载**：`Raw_counts.txt.gz`（484 KB，18,580 行 × 8 列，显式 `EV-1/2`, `ORF6-1/2`） | **`5/6`（缺 `IFNLR1`）**, `3/3`, `5/5`, `17/17` | 样本极小（`n=2`/组，无统计检验功效）、非原始整数计数（含小数如 `2.35316`，疑为预期计数或 TPM）、缺 `IFNLR1` 且非 IFN 刺激（Pam3CSK4）。 | **`PARTIAL`（仅探索性描述对照，不入主检）** |
| **L3 跨病毒：SARS-CoV-2 VOC + `Orf6KO` + Ruxolitinib（新增替代！）** | **`GSE213759`**（`PRJNA882397`，草案 `UPGRADE_PLAN` 提及） | `Homo sapiens`；3 种人细胞体系（**`Primary HAE` 21 例** + `Calu3` + `A549-ACE2`），13 VOCs + **`AlphaOrf6KO`（6 例）+ `AlphaOrf9bKO`（6 例）+ `Ruxolitinib` JAK 抑制剂（30 例）**（`n=340`） | `NAIVE` | **HTTP 206 校验通过**：`mRNA_counts.final.table.txt.gz`（10.31 MB，gzip 魔数 `1f8b0808`，**341 列** = `name` + 340 样本，显式命名如 `UK4-Calu3-Alpha-10h-1`、`UK5-Calu3-AlphaOrf6KO-...`），完整下载留 WP3.3 | 首行确认为 HGNC 符号（`A1BG` 等），完整覆盖待 WP3.3 下载后验算 | **强力替代 `GSE215433`！** 同时具备 `Orf6KO` 特异对照、`Orf9bKO` 阴性/对照分支与 `Ruxolitinib` 通路依赖因果扰动。须按实验批次（`UK4..UK8`, `NY3`）控制批次效应。 | **`PASS`（L3 旗舰主锚，替代 `GSE215433`）** |
| **L3 跨病毒功能表** | **Schoggins 2011 (`PMID 21478870`, `PMC3409588`, `10.1038/nature09907`) & 2014 (`PMID 24284630`, `PMC4077721`, `10.1038/nature12862`)** | 跨病毒家族 ISG 过表达抗病毒筛选矩阵 | `NAIVE` | PMC 镜像仅含 `.doc` / `.pdf` 附件（非机读 XLSX/CSV），需在 WP3.3 从 *Nature* 官网公开 Supplementary Tables 或既有开源整理仓库拉取并校验 | 待 WP3.3 获取机读表后校验 | 不能从 PDF OCR 手抄入主检验；若无官方机读附表，则须记录不可机读边界并检索替代开源 CRISPR/ISG 筛选表。 | **`PARTIAL`（待 WP3.3 机读表核验）** |

---

## 2. WP0.2 Go/No-Go 门禁客观裁定

对照《补充实验计划》§5.1 门禁条件：
1. **L1（要求 ≥2 套，含蛋白层与单细胞）**：
   - 已锁定 **`3 PASS`**（`GSE267610` + `PXD052223`、`GSE166877` + `PXD022868`、`GSE163949` + `PXD022836/022906`，全部 `NAIVE` 且含配对蛋白组！）；
   - **单细胞子项**：`GSE330155` 为 `PARTIAL`（待 WP3.1 Step 0 拉取 21.6 MB `pseudobulk.xlsx` 核查 mock 对照），同时 `GSE243730` 提供 `10,342` 细胞原代 NHBE scRNA-seq。
2. **L2（要求 ≥2 套，覆盖肠类器官高 Δ 与 RPE 低 Δ）**：
   - 已锁定 **`2 PASS`** 盲测丝状病毒拮抗缺陷数据集（`GSE312754` 原代 3 供者 MDDC + `GSE312753` A549 WT/KO，均通过 `quant.sf.gz` 免大包直取）；
   - **⚠️ 明确未闭合缺口（如实报告，不粉饰）**：**“盲测全转录组高 Δ 肠类器官 + 低 Δ RPE”端点槽位当前未达成 `PASS`**——因为 `GSE300073`/`GSE298600` 现有 CSV 无孔位映射表（`EXCLUDE`）且非盲，而 `GSE100839` 非盲（VJ v2 Ref. 22），`PMC13056009` 仅为 RT-qPCR/ELISA（无全基因矩阵）。
   - 处置路径：① 若需补齐高 Δ 肠类器官定量数据，只能单开 **SRA FASTQ 重定量副轨**（非盲，不混入主盲测表）；② 在 WP3.2 中将 **`GSE312754`（高基线髓系 MDDC）vs `GSE312753`（低/中基线肺上皮 A549）** 作为盲测丝状病毒 VP35 拮抗缺陷对比主力，同时明确写出 RPE 与肠类器官边界。
3. **L3（要求 ≥2 套，NS1 + ORF6/ISG 筛选）**：
   - 已锁定 **`2 PASS` 旗舰盲测集**：`GSE243730`（NHBE IAV-WT / NS1-T / dNS1 + IFN 时间序列 + scRNA）与 **`GSE213759`**（340 样本，含 `Primary HAE`、`AlphaOrf6KO`、`AlphaOrf9bKO` 与 `Ruxolitinib`，精准替代空壳 `GSE215433`）。

> **总门禁判定：`CONDITIONAL PASS（可冻结 WP3 预注册方案进入后续阶段，附 3 项显式条件项）`**
> - 盲测 `PASS` 总计：**7 套核心矩阵**（L1×3 + L2×2 + L3×2，全部 `NAIVE`，全部 HTTP 200/206 可达且无需下载 multi-GB `RAW.tar`）；
> - 条件待核验项（必须在 WP3 计算主检验前完成格式核查，结果无论通过与否均写入新 `CHG-*`）：① `GSE330155_scRNA_HAEifn_pseudobulk.xlsx` 是否含 mock；② Schoggins 2011/2014 机读表可获性；③ 若决定重跑 `GSE300073`/`GSE298600` 的 SRA FASTQ，须独立标为非盲副轨。
> - **既往基线锚（均标 `NON-NAIVE`，仅作跨版本复现/WP2 基准对照）**：`GSE46599`（HIV-1, n=9/11）、`GSE327707`（原代免疫）、`GSE306664`（单核）、`GSE342661`（原代鼻上皮 I vs III IFN, n=180）、`GSE114905`（Huh7 病毒 RNA, n=1/组）、`GSE226106`（猕猴组织 0/45 阴性）、`GSE100839`（ARPE-19 EBOV, n=6）。
