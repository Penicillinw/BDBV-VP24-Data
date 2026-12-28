# WP3.3 S5 补充报告：Schoggins 2011 / 2014 跨病毒 ISG 筛选表机读化与 ISG17 / DELTA6 富集排名（**探索项**）

- **日期**：`2026-12-20`
- **任务**：闭合 WP3.3 未闭合项 **S5**（预注册：`WP3_PREREGISTRATION_PLAN_v1_0.md` §3 第 5 条，探索项，**不入 `m = 9`**）。
- **写范围**：仅 `analysis/flagship_v2_20261219/wp3_multivirus_validation/layer3_crossvirus/` 下新增 `s5_*`、`downloads/schoggins/` 与本文件。**未改动** `WP3_3_REPORT.md`、`wp3_m9_confirmatory_master_table.*`、`wp3_3_*`、`figures/`、计划/存档、`投稿包_*`、`manuscript*`、`data/`。
- **红线重申**：Schoggins 2011/2014 是**过表达筛选（ISG 文库 × 病毒复制）**，既非 BDBV VP24、也非丝状病毒实验；本报告的任何结果只能说明"ISG17/DELTA6 两套 IFN 相关面板在**过表达**抗病毒效应谱中相对 ISG 文库一般成员的位置"，**不能**反向推断内源表达、蛋白丰度、细胞类型限制或 BDBV 表型。

---

## 0. 一句话结论

两份 Nature 补充材料 PDF 的文本层已被**程序化重建**为 23 套完整筛选表（`8,196` 行，逐行审计通过、`8,195/8,195` 三元组在独立文本流中可逐字复核），**未做 OCR、未做人工誊抄**。按预注册口径做的 S5 富集检验：**ISG17 在"过表达筛选的最强抑制剂"中呈方向一致的弱富集，但逐 screen 经 BH-FDR 校正后无一显著**（冻结版 ISG17：`23` 个 screen，均值 `AUC = 0.5678`，`17/23` 个 screen `AUC > 0.5`，二项符号检验 `p = 0.0347`；`4/23` 个 screen 原始双侧 `p < 0.05`，但最小 `q_BH = 0.2555`（全部不显著））；顶部尾部确有超富集（top-30 命中 `57` vs 期望 `28.75`，合并超几何描述性 `p = 3.305e-07`，**单元不独立**）。**DELTA6 在本筛选体系中基本不可检验**：`6` 成员中 `4` 个受体（`IFNAR1`、`IFNAR2`、`IFNLR1`、`IL10RB`）在 `23/23` 个 screen 中**根本不在 ISG 文库内**（属预期，文库是 ISG 而非受体），可比的只剩 `ISG15` + `MX1` 两个成员，`0/23` 个 screen 显著。

---

## 1. 数据来源与边界

| 项 | Schoggins 2011 | Schoggins 2014 |
|---|---|---|
| 文献 | PMID `21478870` / doi `10.1038/nature09907` | PMID `24284630` / doi `10.1038/nature12862` |
| 本地副本 | `downloads/schoggins/schoggins2011_SI_MOESM229.pdf` | `downloads/schoggins/schoggins2014_SI_MOESM15.pdf` |
| 字节数 | `3,442,714` B | `705,338` B |
| SHA-256 | `0e5d0c9da28b83112ecf533b41bf3a240f54fd75bcfb6184899d59439ab8f748` | `351c14674d2e6942277c472684c184cc8830d2adb938ad8dbc6309698c95b3c3` |
| 页数 | `34` | `11` |
| PDF metadata | title `FigureSupp1v4-AcceptNEW`；creator `Adobe Illustrator CS3`；producer `Adobe Acrobat 8.1`；creationDate `D:20110320185448-04'00'` | title/author 空；creator `Adobe InDesign CS5 (7.0.4)`；producer `Adobe PDF Library 9.9`；creationDate `D:20131122142751Z` |
| 文本层 | 每页 `718–4,543` 字符（**纯文本层，无需 OCR**） | 每页 `3,104–10,334` 字符 |

- 来源：`s5_sources.json`（含源文件与副本双哈希、逐页字符数、page_count、metadata）。副本哈希与用户给定哈希、与源文件哈希三者一致（`sha256_match_source = true`）。
- **边界声明（关键）**：
  1. 本表是**出版商 SI PDF 文本层的程序化派生**（PyMuPDF `page.get_text("words")` 坐标重建），**不是**出版商 xlsx 机读表，**不是** OCR，**不是**人工誊抄。
  2. 预注册 `v1.0` 的顾虑是"不从 PDF **OCR 手抄**入主检"。本表满足"非 OCR、非手抄、逐表可审计"，但**仍只作 S5 探索项，不进入 `m = 9` 主检验族**，也不参与任何主检验 FDR 计数。
  3. 排版保真：表格文字由出版商排版决定。已发现并**如实保留**源表缺陷（见 §3）：`2014 Table 2 / MV` 第 `96` 名为**空白基因单元格**；`2014 Table 1 / SINV-G` 中基因符号印作 `RIK2`（4 个字符，原文如此，疑为排印误，未改写）；`2011` 用旧符号（`PBEF1`、`INDO`、`SAT3`、`IL28RA` 等），`DDX58` 在表内即写作 `DDX58`（`RIGI` 零命中）。
  4. `2014` SI **未给出细胞系与时间点**，只写"ISG screen data sets"；故 `2014` 的 `cell_line`/`timepoint` 一律记为 `not_stated_in_SI_PDF`（**不补猜**）。`2011` 的表题自带细胞系与时间点，已逐表程序化解析。
  5. `2011` SI Figure 2 图注印有 `n = 391`（ISG 文库规模）。**逐 screen 实得行数为 `331–373`**，低于 `391`：即各 screen 未报告全部文库成员（源表即如此）。本分析**以各 screen 实际列出的基因为背景分母**，未插补、未外推；`2014` SI 未声明文库规模。

---

## 2. 机读表清单与行数

`23` 套筛选表、`8,196` 行长表。完整清单见 `s5_screen_manifest.tsv`。

| 论文 | 表 | 病毒 | 细胞系 | 时间点 | 行数 | 唯一基因符号 |
|---|---|---|---|---:|---:|
| Schoggins2011 | Table 2 | HCV | Huh-7.5 cells | 48 h | 354 | 350 |
| Schoggins2011 | Table 3 | HCV | Huh-7.5 cells | 72 h | 355 | 351 |
| Schoggins2011 | Table 4 | HCV | Huh-7 cells | 48 h | 360 | 356 |
| Schoggins2011 | Table 5 | YFV | STAT1 -/- fibroblasts | 24 h | 342 | 338 |
| Schoggins2011 | Table 6 | YFV | Huh-7 cells | 24 h | 360 | 356 |
| Schoggins2011 | Table 7 | HIV | T cells | 48 h | 331 | 330 |
| Schoggins2011 | Table 8 | WNV | STAT1-/- fibroblasts | 6 h | 372 | 366 |
| Schoggins2011 | Table 9 | VEEV | STAT1-/- fibroblasts | 5.5 h | 372 | 366 |
| Schoggins2011 | Table 10 | CHIKV | STAT1-/- fibroblasts | 10 h | 367 | 362 |
| Schoggins2014 | Table 1 | VV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 340 | 336 |
| Schoggins2014 | Table 1 | PV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 341 | 337 |
| Schoggins2014 | Table 1 | CVB | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 337 | 333 |
| Schoggins2014 | Table 1 | EAV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 367 | 363 |
| Schoggins2014 | Table 1 | SINV-G | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 373 | 369 |
| Schoggins2014 | Table 1 | SINV-A | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 372 | 368 |
| Schoggins2014 | Table 1 | ONNV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 351 | 347 |
| Schoggins2014 | Table 2 | FLUAV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 360 | 359 |
| Schoggins2014 | Table 2 | PIV3 | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 358 | 357 |
| Schoggins2014 | Table 2 | NDV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 357 | 354 |
| Schoggins2014 | Table 2 | HMPV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 370 | 366 |
| Schoggins2014 | Table 2 | RSV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 363 | 359 |
| Schoggins2014 | Table 2 | MV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 363 | 357 |
| Schoggins2014 | Table 2 | BUNV | not_stated_in_SI_PDF | not_stated_in_SI_PDF | 331 | 325 |

- 合计 **`8,196`** 行（`2011`：`3,213` 行 / `9` screen；`2014`：`4,983` 行 / `14` screen），跨全部 screen 出现 **`394`** 个不同基因符号（含对照构建体 `Fluc`、`Fluc11/17`、`Gluc`）。来源：`s5_long_all.tsv` + `s5_screen_manifest.tsv`。
- **指标语义**：`2011` 的数值列是 `Percent Infected`（相对 `Fluc`/`Gluc` 对照归一化的感染百分比）；`2014` 的数值列是 `Rep`（相对全体数据点均值归一化的复制值）；两者均为**越低 = 抗病毒抑制越强**。z 列是各表自带的 `Z score`/`Z`。表按复制值升序印出（出版商图注：最强抑制剂在第一行/第一列），故 `rank`（文档顺序）与抗病毒强度单调对应。
- **GO 表（尽力抽取，已成功）**：
  - `2011 Table 11`（`s5_go_2011_table11.tsv`）：**转置排版**（每基因一列、每属性一带、旋转文字），已按 x 列 × y 带重建 **`28`** 个已验证抗病毒 ISG 的 `gene_id / gene_symbol / gene_name / panther_molecular_function / panther_biological_process / chromosome`；校验：基因符号随 x 递增**严格字母序**（`true`）、`gene_id` 全部为数字（`true`）、`DDX58` 行与原文逐字一致。
  - `2014 Table 3`（`s5_go_2014_table3.tsv`）：**`90`** 个 GO term × `11` 个病毒列 = `313` 个非空细胞（`n_genes` + `p_value`）；空单元格保持空（无插补）。抽样复核：`GO:0009615` 行 11 组数值与原文逐字一致（`13/3.12E-13`、`7/4.88E-05`、`8/1.24E-05`、`8/9.11E-06`、`7/6.71E-05`、`7/4.33E-05`、`8/7.39E-06`、`7/2.70E-05`、`6/7.06E-04`、`5/2.65E-02`、`6/2.16E-03`）。注：该表图注写"top 30 inhibitory genes from **12** screens"，表内只印 **11** 个病毒列——**按原样记录，不补列**。

---

## 3. 提取方法与逐表审计

### 3.1 方法（脚本 `s5_02_extract.py`）

1. `page.get_text("words")` 取 `(x0,y0,x1,y1,token)`，去掉页脚（`y0 < 750 pt`）。
2. 按**行聚类**（y 中心、相邻间隙 `≤ 3.5 pt`）重建行。
3. **表头识别**：取含 `Gene` 最多的行（`≥ 2` 个 `Gene`）；每个 `Gene` 左边界定义一个**列组**，其后的表头标签（`Rep`/`Infected`、`Z`/`Z score`）定义数值列中心。
4. **令牌归属**：数值型（`^-?\d+(\.\d+)?$`）→ 最近的数值列中心；基因型（`^[A-Za-z][A-Za-z0-9.\-/]{0,19}$` 且非表头标签）→ 最近的 `Gene` 左边界（**按内容而非位置判型**，避免空单元格串列）。
5. **排序/排名**：`2011` 按 `(页, 列组, y)`、`2014` 按每个病毒列内 `(页, y)`；`rank` 为该 screen 内 1..N 的文档顺序。
6. 输出长表 + 宽表 + 清单 + 审计 JSON（`s5_extraction_audit.json`）。

### 3.2 审计结果（`23/23` 个 screen 全部通过）

| 审计项 | 结果 |
|---|---|
| 排名 `1..N` 连续 | **23/23 `true`** |
| 复制值随文档顺序单调不减 | **23/23，`0` 处违反**（最强外部证据：列/行重建未串位） |
| 缺失 `replication` / `z` | **`0` / `0`**（`8,196` 行全部有值） |
| 缺失基因符号 | **`1`** 行：`2014 Table 2 / MV`，`rank = 96`，`Rep 93.4`、`Z -0.52`（源 PDF 该单元格确为空白；已核查同行相邻列正常） |
| 独立文本流三元组校验 | **`8,195 / 8,195` 全中**（见 §3.3） |
| 逐页数值令牌计数 | 每个 screen 页 `= 2 × 记录数`（含空基因单元格 `+1`），**零差异**；差异仅出现在非筛选页（图/GO 表） |
| 行聚类阈值 / 页脚截断 | `3.5 pt` / `y0 < 750 pt`（页脚位于 `y ≈ 760`） |
| 行内多基因令牌 | `0` 行（除 MV 那 `1` 行 `n_genes = 0`） |

**结构性异常（源表固有，非解析错误；已保留并标注）**

- **重复基因符号**：每个 screen 有 `1–6` 个基因出现两次（绝大多数为 `IFITM3`、`MX1`、`IFI6`、`PPM1K`，另有 `Fluc`、`Gluc`、`Fluc11/17` 对照构建体；`BUNV` 另有 `IRF1`、`PFKFB3`）。举例（`2011 Table 2 / HCV Huh-7.5 48 h`）：`IFITM3` 在 `rank 172`（`79.3`）与 `rank 332`（`98.7`）；`MX1` 在 `222`/`308`。统计上按**派生规则**处理（§4.1），并在长表中以 `is_duplicate_gene_symbol` / `duplicate_occurrence` 显式标记。
- **对照构建体**：`Fluc`、`Fluc11/17`、`Gluc` 在 `2011` 的 `8/9` 个 screen 中出现，属归一化对照，**不是 ISG**，已在背景中剔除（`is_control_construct = True`）。

### 3.3 独立校验抽样（`s5_extraction_audit.json → independent_verification`）

- 校验路径**独立于坐标重建**：取同页 `page.get_text("text")` 的**阅读顺序令牌流**，检查每个提取记录 `(gene, replication, z)` 是否为该流中**连续三个令牌**。
- 结果：**`8,195 / 8,195` 命中（`1.0000`）**，`0` 失败。唯一未参与该检验的是 `2014 MV rank 96`（基因单元格空白，无可比值）。
- 首/末行抽样（每 screen 前 3 行 / 后 3 行）已写入审计 JSON，例如：`2011 Table 2` 首行 `rank 1 IFIH1 22.8 -4.36`、`rank 2 DDX58 24.2 -4.25`；`2014 Table 1 / VV` 首行 `rank 1 ZBP1 56.0 -5.80`——均与原文逐字一致。

---

## 4. S5 预注册探索性检验

### 4.1 基因集与统计口径（脚本 `s5_07_stats.py`、`s5_10_robustness.py`）

- **背景**：每个 screen 的**该表全部基因**（剔除 `Fluc`/`Gluc` 类对照），即 `n_universe = 325–369`。
- **基因级单元**：同一符号的重复出现按**同一规则**折叠（`best` = 取最强一次即最小 rank），**前景与背景同规则**，避免不对等。敏感性另报 `worst`（取最弱一次）与 `drop_dup`（把全部重复基因同时移出前景与背景）。
- **统计量**：`AUC = P(面板成员复制值 < 随机背景基因复制值) + 0.5×并列`；`AUC > 0.5` 表示面板成员**更倾向于强抑制剂**（`rank-biserial r = 2·AUC − 1`）。另报双侧 Mann-Whitney `p`、**定向单侧**（富集方向）`p`、**均值秩差置换检验**（`B = 10,000`，`seed = 20261220`，双侧）、`top-30` 命中数与**超几何 `p`**、`top-10%` 同理。
- **多重校正**：S5 内部按基因集分族做 BH（每族 `23` 个 screen 检验）；同时报合并/分层描述性统计（明确标注**非独立**，不得读作确证 `p`）。
- **基因集定义（存在项目内冲突，详见 §5）**：
  - `ISG17_FROZEN`（**主**，预注册 `v1.0` §1 冻结定义，17 基因）：`ISG15, MX1, MX2, OAS1, OAS2, IFIT1, IFIT2, IFIT3, BST2, RSAD2, USP18, STAT1, IRF7, IFI27, IFI6, DDX58, IFIH1`
  - `ISG17_ALT`（**敏感性子集**，任务书给出的 17 基因清单，与 `wp3_1b_pxd022836_analyze.py` 内 `ISG17` 一致）：`ISG15, MX1, MX2, OAS1, OAS2, OAS3, OASL, IFIT1, IFIT2, IFIT3, IFITM1, IFITM3, RSAD2, IFI44, IFI44L, STAT1, DDX58`
  - `DELTA6`（冻结）：`IFNAR1, IFNAR2, IFNLR1, IL10RB, ISG15, MX1`

### 4.2 汇总结果（`s5_summary.tsv`、`s5_results.json → summary_overall`）

| 基因集 | 每 screen 成员数（均值） | `mean AUC` | `median AUC` | `AUC>0.5` 的 screen | 符号检验 `p`（双侧） | 原始 `p<0.05` | `q_BH<0.05` | `top-30` 命中 / 期望 | 合并 top-30 超几何（描述性） |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`ISG17_FROZEN`** | `14.696 / 17` | **`0.5678`** | `0.5759` | **`17/23`** | **`0.0347`** | `4/23` | **`0/23`** | **`57` / `28.75`** | `p = 3.305e-07` |
| `ISG17_ALT` | `14.261 / 17` | `0.5508` | `0.5628` | `16/23` | `0.0931` | `4/23` | `0/23` | `46` / `27.90` | `p = 4.786e-04` |
| `DELTA6` | `2.000 / 6` | `0.5658` | `0.5700` | `17/23` | `0.0347` | `0/23` | `0/23` | `4` / `3.93` | `p = 0.5603` |

- `top-10%` 尾部同向：`ISG17_FROZEN` `60` vs `33.80`；`ISG17_ALT` `49` vs `32.80`；`DELTA6` `4` vs `4.61`（`s5_results.json → summary_overall`）。
- 合并/分层（**非独立单元，仅描述**）：按秩百分位合并 `8,088` 个 (基因×screen) 单元，`ISG17_FROZEN` `AUC = 0.5699`、双侧 MWU `p = 1.31e-05`（`n_set = 338`）；Stouffer 单侧合并 `z = 4.271`、`p = 1.95e-05`；`2011`（`9` screen）`mean AUC = 0.577`（`7/9 > 0.5`），`2014`（`14` screen）`0.562`（`10/14 > 0.5`）。
- `ISG17_FROZEN` 逐 screen 显著者（均为**原始** `p`，`q_BH` 全部 `= 0.2555`）：`2014 T2 FLUAV p = 0.0272`、`2011 T10 CHIKV p = 0.0339`、`2014 T2 NDV p = 0.0404`、`2014 T1 EAV p = 0.0458`。
- **反向 screen 亦如实报**：`2014 T1 VV AUC = 0.418`（`p = 0.376`）、`2014 T2 RSV 0.462`（`p = 0.607`）、`2014 T2 PIV3 0.499`（`p = 0.994`）、`2014 T2 BUNV 0.536`（`p = 0.671`，`top-30` 命中 `0`）、`2014 T1 ONNV 0.496`（`top-30` 命中 `0`）。全表见 `s5_screen_level_stats.tsv`。

### 4.3 逐 screen 详表（`ISG17_FROZEN`，`s5_screen_level_stats.tsv`）

| screen | 成员数 | `AUC` | `r` | `p`(双侧) | `q_BH` | `p`(置换) | top-30 命中 | `q_BH`(top-30) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2011 T10 CHIKV | 17 | 0.652 | 0.305 | 0.0339 | 0.255 | 0.0220 | 5 | 0.101 |
| 2011 T2 HCV 48h | 14 | 0.546 | 0.093 | 0.558 | 0.873 | 0.0105 | 3 | 0.287 |
| 2011 T3 HCV 72h | 14 | 0.601 | 0.202 | 0.201 | 0.462 | 0.0044 | 3 | 0.287 |
| 2011 T4 HCV Huh-7 | 15 | 0.614 | 0.228 | 0.135 | 0.349 | 0.0509 | 3 | 0.287 |
| 2011 T5 YFV STAT1-/- | 13 | 0.545 | 0.091 | 0.580 | 0.873 | 0.253 | 2 | 0.483 |
| 2011 T6 YFV Huh-7 | 14 | 0.497 | −0.006 | 0.970 | 0.994 | 0.811 | 2 | 0.483 |
| 2011 T7 HIV T | 15 | 0.494 | −0.011 | 0.941 | 0.994 | 0.658 | 2 | 0.548 |
| 2011 T8 WNV | 17 | 0.607 | 0.214 | 0.137 | 0.349 | 0.0381 | 4 | 0.161 |
| 2011 T9 VEEV | 17 | 0.638 | 0.275 | 0.0555 | 0.255 | 0.0222 | 4 | 0.161 |
| 2014 T1 VV | 10 | 0.418 | −0.165 | 0.376 | 0.665 | 0.408 | 0 | 1.000 |
| 2014 T1 PV | 11 | 0.642 | 0.283 | 0.110 | 0.349 | 0.599 | 2 | 0.427 |
| 2014 T1 CVB | 11 | 0.652 | 0.304 | 0.0863 | 0.331 | 0.160 | 2 | 0.427 |
| 2014 T1 EAV | 16 | 0.648 | 0.295 | 0.0458 | 0.255 | 0.0085 | 4 | 0.161 |
| 2014 T1 SINV-G | 17 | 0.576 | 0.152 | 0.291 | 0.558 | 0.187 | 4 | 0.161 |
| 2014 T1 SINV-A | 17 | 0.505 | 0.011 | 0.942 | 0.994 | 0.769 | 3 | 0.292 |
| 2014 T1 ONNV | 14 | 0.496 | −0.008 | 0.959 | 0.994 | 0.681 | 0 | 1.000 |
| 2014 T2 FLUAV | 16 | 0.663 | 0.327 | 0.0272 | 0.255 | 0.0310 | 1 | 0.874 |
| 2014 T2 PIV3 | 16 | 0.499 | −0.001 | 0.994 | 0.994 | 0.911 | 3 | 0.292 |
| 2014 T2 NDV | 16 | 0.652 | 0.303 | 0.0404 | 0.255 | 0.0261 | 5 | 0.101 |
| 2014 T2 HMPV | 15 | 0.592 | 0.185 | 0.225 | 0.471 | 0.197 | 3 | 0.287 |
| 2014 T2 RSV | 16 | 0.462 | −0.076 | 0.607 | 0.873 | 0.688 | 1 | 0.874 |
| 2014 T2 MV | 15 | 0.523 | 0.046 | 0.763 | 0.975 | 0.549 | 1 | 0.874 |
| 2014 T2 BUNV | 12 | 0.536 | 0.072 | 0.671 | 0.908 | 0.832 | 0 | 1.000 |

### 4.4 逐基因（`s5_member_summary.tsv`、`s5_panel_member_ranks.tsv`）

`ISG17_FROZEN` 成员在 23 个 screen 中的**秩百分位中位数**（越小 = 越靠前 = 抗病毒效应越强）与 top-30 出现次数：

| 基因 | screen 出现数 | 秩百分位中位数 | 最优 rank | top-30 次数 |
|---|---:|---:|---:|---:|
| `IRF7` | 23 | **0.0403** | 4 | **15** |
| `IFIH1` | 15 | 0.0726 | 1 | 9 |
| `DDX58` | 19 | 0.1750 | 2 | 8 |
| `IFI6` | 23 | 0.3025 | 2 | 5 |
| `MX1` | 23 | 0.3217 | 4 | 4 |
| `IFI27` | 23 | 0.3713 | 11 | 2 |
| `ISG15` | 23 | 0.4316 | 86 | 0 |
| `IFIT2` | 23 | 0.4532 | 16 | 3 |
| `STAT1` | 23 | 0.4917 | 19 | 1 |
| `OAS1` | 14 | 0.5014 | 1 | 1 |
| `BST2` | 15 | 0.5041 | 9 | 2 |
| `IFIT1` | 22 | 0.5099 | 11 | 2 |
| `RSAD2` | 8 | 0.5198 | 56 | 0 |
| `USP18` | 23 | 0.5670 | 62 | 0 |
| `MX2` | 15 | 0.5840 | 7 | 2 |
| `OAS2` | 23 | 0.5968 | 3 | 1 |
| `IFIT3` | 23 | **0.6129** | 13 | 2 |

- **覆盖率（关键限制）**：`RSAD2` 只在 `8/23` 个 screen 出现（缺 `15`）、`OAS1` `14/23`、`MX2` `15/23`、`BST2` `15/23`、`IFIH1` `15/23`、`DDX58` `19/23`、`IFIT1` `22/23`；其余 member `23/23`。故"面板富集"实为**在不同 screen 用不同子集**评估，`ISG17_FROZEN` 平均每 screen `14.696/17` 个成员在库。
- `ISG17_ALT` 补充：`IFITM3` 秩百分位中位数 `0.0914`、top-30 命中 **`11`** 次；`OASL` `0.2735`（4 次）；`OAS3` `9/23` 出现、中位 `0.5438`；`IFI44L` `0.4435`（3 次）。全表见 `s5_member_summary.tsv`。
- **`DELTA6`**：`ISG15`（`23/23`，中位 `0.4316`，top-30 `0` 次）、`MX1`（`23/23`，中位 `0.3217`，top-30 `4` 次）；**`IFNAR1`、`IFNAR2`、`IFNLR1`、`IL10RB` 在 `23/23` 个 screen 中均不在文库内**（ISG 过表达文库不含受体，属**预期**，不是数据缺失）。故 `DELTA6` 的 S5 检验只有 `n = 2` 个成员，**功效极低**；留一分析显示该"信号"完全来自 `MX1`（去掉 `MX1` 后 `mean AUC` 从 `0.5658` 降至 `0.4934`；去掉 `ISG15` 反而升至 `0.6379`）。
- **与 2011 已验证抗病毒 ISG 名单的交集**（`s5_go_2011_table11.tsv`，`28` 个基因）：`ISG17_FROZEN` **`5/17`**（`MX2, IRF7, IFI6, DDX58, IFIH1`）；`ISG17_ALT` **`5/17`**（`MX2, OASL, IFITM3, IFI44L, DDX58`）；**`DELTA6` `0/6`**。→ 面板成员只有少数被原始研究列入"已验证抗病毒 ISG"，这与"整体弱富集、信号集中在少数成员"的结论一致。

### 4.5 敏感性（`s5_results.json → sensitivity` / `robustness_extra`）

| 规则 | `ISG17_FROZEN` mean AUC（>0.5 数） | `ISG17_ALT` | `DELTA6` |
|---|---|---|---|
| **主口径**（重复取最强一次） | `0.5678`（17/23） | `0.5508`（16/23） | `0.5658`（17/23） |
| `worst`（重复取最弱一次） | `0.5342`（14/23） | `0.5240`（15/23） | `0.4487`（9/23） |
| `drop_dup`（剔除全部重复基因） | `0.5521`（14/23） | `0.5240`（15/23） | `0.5142`（15/23） |

- **留一成员（`leave_one_out`，`ISG17_FROZEN`）**：逐个剔除后 `mean AUC` 区间 **`0.5444–0.5793`**（剔除 `IRF7` 后最低 `0.5444`，剔除 `OAS2` 后最高 `0.5793`）——**仍全部 > 0.5**，说明"整体秩分布的整体轻度前移"**不是单个成员造成**；但**顶部尾部**（top-30）的重建则依赖 `IRF7`、`IFIH1`、`DDX58`、`IFI6`、`MX1` 这几个成员。

### 4.6 S5 判定（探索性，**不入 `m = 9`**）

1. **方向一致但幅度小**：`ISG17` 成员在过表达筛选中**略偏**强抑制剂（`AUC ≈ 0.55–0.57`），`17/23` 个 screen 同向（`p = 0.0347`），但**逐 screen 经 BH 校正后无一显著**（最小 `q_BH = 0.2555`）。
2. **顶部尾部超富集**：`top-30` 命中 `57` vs 期望 `28.75`（合并描述性 `p = 3.305e-07`，**单元不独立，仅描述**）；这一富集的**主要贡献者是少数成员**（`IRF7` 15 次、`IFIH1` 9 次、`DDX58` 8 次、`IFI6` 5 次、`MX1` 4 次）。
3. **`DELTA6` 在本体系中不可检验**（`4/6` 成员不在文库，剩下 `ISG15` 与 `MX1`），任何"DELTA6 富集/不富集"的结论都**不具备功效**；只能说 `MX1` 在部分 screen 是强抑制剂（`23/23` 出现，top-30 命中 `4` 次，中位秩百分位 `0.3217`），`ISG15` 不是（中位 `0.4316`，top-30 `0` 次）。
4. **不挑结果**：反向/无效 screen 已全部列于 §4.3 与 `s5_screen_level_stats.tsv`（如 `2014 T1 VV AUC = 0.418`，`2011 T6 YFV Huh-7 AUC = 0.497`，`2014 T2 BUNV top-30 = 0`）。
5. **定位**：S5 **闭合**（数据已机读化、可复算、可审计）；**结论层面只支持"ISG17 面板的成员在过表达抗病毒筛选中整体略偏强，但证据强度不足以做单项确证"**，**不支持**任何关于 BDBV VP24、内源 ISG 表达或细胞类型限制的推断。

---

## 5. 需要 Lead 裁定的内部冲突：项目里有**两套 `ISG17`**

| 定义 | 成员（17） | 出处 |
|---|---|---|
| `ISG17_FROZEN` | `ISG15, MX1, MX2, OAS1, OAS2, IFIT1, IFIT2, IFIT3, BST2, RSAD2, USP18, STAT1, IRF7, IFI27, IFI6, DDX58, IFIH1` | **`WP3_PREREGISTRATION_PLAN_v1_0.md` §1（冻结预注册）** |
| `ISG17_ALT` | `ISG15, MX1, MX2, OAS1, OAS2, OAS3, OASL, IFIT1, IFIT2, IFIT3, IFITM1, IFITM3, RSAD2, IFI44, IFI44L, STAT1, DDX58` | 任务书所给清单；同时是 `wp3_1b_pxd022836_analyze.py`（WP3.1b 蛋白组）里名为 `ISG17` 的列表 |

- 两套只共享 `ISG15, MX1, MX2, OAS1, OAS2, IFIT1, IFIT2, IFIT3, RSAD2, STAT1, DDX58`（`11/17`），差异 `6` 个基因（`BST2, USP18, IRF7, IFI27, IFI6, IFIH1` vs `OAS3, OASL, IFITM1, IFITM3, IFI44, IFI44L`）。
- 本报告**以冻结预注册版为主**、另一版为**敏感性**；**两版结论一致**（`mean AUC 0.5678` vs `0.5508`，`17/23` vs `16/23` 同向，`q_BH` 均 `0/23` 显著（最小 `0.2555` / `0.1812`），`top-30` 均超富集）。所以 S5 的定性判断**不依赖**该选择。
- 但这是**项目级的命名不一致**（同一 `ISG17` 标签指向两套基因），**不在本次写范围内**，已按纪律**回报 Lead 裁定**，未擅自改动任何既有文件。

---

## 6. 局限

1. **过度解读风险**：本筛选是**过表达**实验；`AUC = 0.57` 的弱富集不能推及内源表达水平、蛋白丰度、真实感染中的限制强弱。
2. **只能检验"面板平均位置"**：`ISG17` 是一个异质面板（`IRF7`/`IFIH1`/`DDX58` 强，`IFIT3`/`OAS2`/`USP18` 接近背景），单一集合 `AUC` 会掩盖这种异质性；本报告已用逐基因中位数秩百分位与留一分析显式披露。
3. **`DELTA6` 功效不足**（`n = 2` 成员，`4/6` 受体不在文库）——S5 对该面板**基本无信息**。
4. **screen 间不独立**：同一 ISG 文库在 `23` 个（细胞系 × 病毒 × 时间）条件下重复筛选，故跨 screen 合并 `p`（`3.305e-07`、`1.31e-05`、`1.95e-05`）**只能作描述**，不应当作确证统计量。
5. **2014 SI 未声明细胞系与时间点**（只能记 `not_stated_in_SI_PDF`）；`2011` 的 `STAT1-/- fibroblasts` 标签在 Table 5 印作 `STAT1 -/-`（多一空格），已按原文保留。
6. **源表自身缺陷**：`2014 T2 MV rank 96` 基因空白（`1` 行）、`SINV-G` 内 `RIK2` 题名疑误（原文照录）；重复基因的两次测量关系（技术重复/独立构建）源表未说明，故本报告用统一折叠规则 + 三种敏感性处理，**不猜测**。
7. **文库覆盖不完整**：`2011` 声称 `n = 391`，实得每 screen `331–373`；本报告的背景 = 实际列出的基因，若缺失成员非随机（例如某些 ISG 未通过 QC），可能对 `AUC` 造成小幅偏移。已声明的覆盖率（`ISG17_FROZEN` 平均 `14.696/17`）可用于判断。
8. **不是新数据**：全部数字均可追溯至上述两份 PDF 的文本层；如未来取得出版商 xlsx，应以 xlsx 复核本表的 `8,196` 行与 `57` 个 top-30 命中。

---

## 7. 复现命令（全部在 `layer3_crossvirus/` 下；本机 `bio_python` 无 `pymupdf`，故经 `E:\Miniconda\python.exe` 调用）

```powershell
# 0) 来源副本 + 哈希 + 页数 + metadata  -> s5_sources.json
E:\Miniconda\python.exe s5_00_sources.py
# 1) 结构探测（表页/列组/表头定位）      -> 仅打印
E:\Miniconda\python.exe s5_01_structure.py
# 2) 坐标重建抽取 + 审计 + TSV/宽表      -> s5_long_*.tsv, s5_wide_*.tsv, s5_screen_manifest.tsv, s5_extraction_audit.json
E:\Miniconda\python.exe s5_02_extract.py
# 3) S5 富集检验（MWU/置换/top-30/BH）   -> s5_results.json, s5_screen_level_stats.tsv, s5_panel_member_ranks.tsv, s5_summary.tsv
E:\Miniconda\python.exe s5_07_stats.py
# 4) 逐基因汇总                          -> s5_member_summary.tsv
E:\Miniconda\python.exe s5_09_member_summary.py
# 5) 稳健性（留一/分层/合并尾部）        -> s5_results.json 的 robustness_extra
E:\Miniconda\python.exe s5_10_robustness.py
# 6) 顶部尾部明细 + 校验和               -> s5_top30_hits.tsv, s5_SHA256SUMS.txt
E:\Miniconda\python.exe s5_11_checksums.py
# 7) GO 表（2011 T11 转置表 / 2014 T3）  -> s5_go_2011_table11.tsv, s5_go_2014_table3.tsv（并回写 s5_extraction_audit.json）
E:\Miniconda\python.exe s5_13_go_tables.py
```

关键参数：行聚类阈值 `3.5 pt`；表体截断 `y0 < 750 pt`；置换 `B = 10,000`、`seed = 20261220`；`top-N = 30`；`top-10% = round(0.10 × n_universe)`；BH 按基因集分族（每族 `23` 个检验）；`ISG17` 两版定义见 §5。

---

## 8. 文件清单（`layer3_crossvirus/` 下新增；SHA-256 见 `s5_SHA256SUMS.txt`）

| 文件 | 说明 |
|---|---|
| `downloads/schoggins/schoggins2011_SI_MOESM229.pdf` | 2011 SI 副本（`3,442,714` B，sha256 `0e5d0c9d…8f748`） |
| `downloads/schoggins/schoggins2014_SI_MOESM15.pdf` | 2014 SI 副本（`705,338` B，sha256 `351c1467…b3c3`） |
| `s5_sources.json` | 来源审计（路径/字节/sha256/页数/metadata/逐页字符数） |
| `s5_extraction_audit.json` | 逐表审计（23 screen + 2 个 GO 表 + 独立校验 + 完整性检查） |
| `s5_results.json` | S5 统计全量结果（含 `robustness_extra`） |
| `s5_long_all.tsv` | 合并长表 `8,196` 行（`paper, table_id, screen_key, virus, cell_line, timepoint, assay_metric, rank, rank_pct, gene, replication_pct_or_value, z_score, page, col_group, library_n, is_duplicate_gene_symbol, duplicate_occurrence, is_control_construct`） |
| `s5_long_2011_tables2to10.tsv` | 2011 九套筛选长表（`3,213` 行） |
| `s5_long_2014_table1_dsDNA_ssRNA.tsv` | 2014 Table 1（dsDNA/+ssRNA，7 病毒） |
| `s5_long_2014_table2_negssRNA.tsv` | 2014 Table 2（−ssRNA，7 病毒） |
| `s5_wide_replication.tsv` / `s5_wide_z.tsv` / `s5_wide_rank.tsv` | 宽表（`394` 基因 × `23` screen） |
| `s5_screen_manifest.tsv` | 23 套筛选清单（病毒/细胞/时间/行数） |
| `s5_screen_level_stats.tsv` | 逐 screen × 基因集统计（AUC/`p`/`q_BH`/置换/top-30/top-10%） |
| `s5_panel_member_ranks.tsv` | 逐成员 × screen 的 rank/replication/z/rank_pct/是否在库 |
| `s5_member_summary.tsv` | 逐成员跨 screen 汇总（中位秩百分位、top-30 次数、缺失 screen） |
| `s5_summary.tsv` | 三套基因集的汇总表 |
| `s5_top30_hits.tsv` | 23 × 30 个 top-30 命中及成员归属 |
| `s5_go_2011_table11.tsv` | 2011 Table 11（28 个已验证抗病毒 ISG 的 PANTHER 注释） |
| `s5_go_2014_table3.tsv` | 2014 Table 3（`90` GO term × `11` 病毒，`313` 个非空细胞） |
| `s5_SHA256SUMS.txt` | 全部产物校验和 |
| `s5_00_sources.py` / `s5_01_structure.py` / `s5_02_extract.py` / `s5_07_stats.py` / `s5_09_member_summary.py` / `s5_10_robustness.py` / `s5_11_checksums.py` / `s5_13_go_tables.py` | 复现脚本 |
| `WP3_3_S5_ADDENDUM.md` | 本报告 |

> 说明：`s5_03`–`s5_06`、`s5_08`、`s5_12*` 为过程性诊断脚本（未纳入交付清单，可留作追溯）；`s5_tmp_*` 为临时中间文件。
