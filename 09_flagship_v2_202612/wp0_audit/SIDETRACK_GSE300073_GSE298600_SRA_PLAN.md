# 决策 A 非盲副轨方案：GSE300073 / GSE298600 SRA FASTQ 重定量（恢复真实 GSM 标签）

- **立项日期**：`2026-12-19`（作者显式裁定：`决策 A 另开非盲副轨`）
- **盲态标签**：**`NON-NAIVE`（非盲副轨）**——两库均已被 `投稿包_VirologyJournal_v2_20261212/` Ref. 15（Flores et al., *PLoS Pathog* 2025;21:e1013698, `PMID 41284734`）引用，且既往已检查其未标注 CSV。
- **隔离纪律**：本副轨**严禁**修改或并入已冻结的 [WP3_PREREGISTRATION_FROZEN_v1_0.json](file:///g:/本迪布焦研究/analysis/flagship_v2_20261219/wp0_audit/WP3_PREREGISTRATION_FROZEN_v1_0.json) `m = 8` 盲测主检验族；结果仅单独报告于 `analysis/flagship_v2_20261219/wp3_multivirus_validation/sidetrack_gut_organoid_sra/`，且必须在稿件与表格中显式标注 `NON-NAIVE / re-quantified from GSM-tagged SRA FASTQs`。

---

## 1. 实测 SRA 元数据清单（2026-12-19 现场拉取）

原始 RunInfo CSV 已存档于：
- `metadata_raw/GSE300073_PRJNA1278776_runinfo.csv`
- `metadata_raw/GSE298600_PRJNA1270006_runinfo.csv`

| GEO / BioProject | Run 范围 | Run 数 | 测序构型 | 单 Run 深度（spots） | 单 Run 体积 | **总 SRA 体积** | GSM 标签覆盖 |
|---|---|---:|---|---|---|---|---|
| **`GSE300073`** (`PRJNA1278776`) | `SRR34016489`–`SRR34016506` | **`18`** | NextSeq 2000, `PAIRED`, `151 bp` | `2.33–4.19 M` | `125–245 MB` | **`3,157.0 MB` (~3.16 GB)** | `GSM9053352`–`GSM9053369`（Mock/EBOV/MARV × 1/3 dpi × 3） |
| **`GSE298600`** (`PRJNA1270006`) | `SRR33765259`–`SRR33765267` | **`9`** | NextSeq 2000, `PAIRED`, `100 bp` | `50.85–77.02 M` | `1,590–2,395 MB` | **`17,130.0 MB` (~17.13 GB)** | `GSM9018271`–`GSM9018279`（Mock/EBOV/MARV × 3 dpi × 3） |

**重要工程发现**：
1. 优先执行 **`GSE300073`**（3.16 GB，含 1 & 3 dpi 完整时间点 + Mock/EBOV/MARV）；
2. `GSE298600` 体积达 17.13 GB（深度高 ~20×），在本地 155 GB 空闲磁盘上可逐 run 下载→定量→验哈希→删临时 FASTQ（只保留 `quant.sf.gz` 与 QC 日志），**执行前必须先测 ENA/AWS SRA 镜像实测带宽**（若仍仅 23 KB/s 限速，须优先走 ENA FTP / AWS Open Data `sra-pub-run-odp` 或分批后台拉取）。

---

## 2. 预登记副轨分析规则（重定量前先锁定）

1. **定量管线**：固定参考转录组（GRCh38 GENCODE/Ensembl + 对应 EBOV/MARV 基因组双参考索引，检测宿主表达并同时核验病毒 RNA 载量以交叉验证 Mock/EBOV/MARV 真实身份！），推荐 `salmon` 或 `kallisto` 伪比对（4 核 CPU 可复现运行）；
2. **第一道身份质控门禁（硬阻断）**：
   - 每个 `EBOV` GSM 必须检出高 EBOV reads 且低/零 MARV reads；
   - 每个 `MARV` GSM 必须检出高 MARV reads 且低/零 EBOV reads；
   - 每个 `Mock` GSM 必须为背景级/零病毒 reads；
   - 任一交叉污染或标签错位即停报异常，严禁强行跑统计；
3. **第二道跨库一致性检验（对照原 `gapd` R2c 失败）**：
   - 以相同 3 dpi EBOV/MARV/Mock 条件核验 `GSE300073` 与 `GSE298600` 重定量后 `ISG17`（与 `DELTA6`）的一致性，同时对比作者原 CSV 揭示此前 `MG-MA-13..30` / `S1..S9` 失配是否来自孔位映射或批次效应；
4. **科学检验（非盲副轨，`S_gut_1` / `S_gut_2`）**：
   - 高 Δ 肠类器官端点：EBOV vs Mock、MARV vs Mock、**EBOV vs MARV**（VP24-KPNA 阻断 vs 非 VP24-KPNA 机制对照！）的 `ISG17` 绝对水平与诱导差；
   - 若同时完成 `GSE100839`（非盲 ARPE-19 EBOV 24h）对表，必须显式注明 **组织/分化状态/细胞系/时间点/MOI 混杂**，不得直接写为“已证肠上皮 > RPE 限制梯度”。
