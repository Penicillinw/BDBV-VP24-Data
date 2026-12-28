# WP3.2 报告：第 2 层丝状病毒验证（`H4` / `H5` / `S4`）

- **日期**：`2026-12-20`
- **数据来源与转录本映射**：免下载 `17.3 GB` 原始 `RAW.tar`，直取 **82/82 份** Salmon `quant.sf.gz`（`GSE312754` 原代 MDDC 36 份 `110.81 MB` + `GSE312753` A549 WT/6 KO 46 份 `161.89 MB`），锁定官方 EBI `GENCODE v47 metadata.HGNC.gz`（`SHA-256: 1303debd0f3ea2c0bb8cacbebe0c95c1b23e4d93919b43ef28d67dcbb6480fbb`），总读段映射率 **`98.0%–98.8%`**（`6/6 Δ6, 3/3 KPNA3, 5/5 STAT_FB5, 17/17 ISG17` 全覆盖）。
- **核心红线重申**：`EBOV/VP35m` 为 **VP35 IID 干扰素拮抗缺陷株**，**绝非 BDBV VP24 突变体**；结果仅检验丝状病毒拮抗损失在人原代髓系与低基线肺上皮间的宿主 `ISG17` 惩罚规律（M1 vs M2/headroom）。

---

## 1. 主检验结果

1. **`H4_L2_vp35m_mddc_312754`（原代人 MDDC，3 供者配对；先对供者内 2 技重取均值，防伪重复）**：
   - **主时间点 `24 hpi`**：`Mock = 4.119`，`EBOV-WT = 5.928`，`EBOV/VP35m = 10.020`；**供者配对差 `Δ(VP35m − WT) = +4.092`**（`SD = 0.522`, 95% t-CI **`[+2.794, +5.390]`**, 配对 `t = 13.566`, `df = 2`, **`p = 5.39e-03`**）→ **强烈支持 `H4`（正向惩罚）**！
   - 次时间点 `8 hpi`：`Mock = 4.595`, `WT = 5.825`, `VP35m = 5.928`, `Δ = +0.103`（95% CI `[-0.759, +0.966]`, `p = 0.657`），显示拮抗损失惩罚在 `8–24 hpi` 窗口开启。

2. **`H5_L2_vp35m_a549_vs_mddc`（高 `Δ6` 原代 MDDC vs 低 `Δ6` 肺上皮 A549 WT，`24 hpi`）**：
   - 基线核验（含跨数据集批次偏移披露）：`MDDC Mock Δ6 = 5.058`, `KPNA3 = 4.608`, `ISG17 = 4.119`；`A549 WT Mock Δ6 = 3.094`, `KPNA3 = 5.013`（更高竞争轴！）, `ISG17 = 1.624`（批次基线偏移 **`+2.495`** log2CPM！）。
   - **绝对上限 vs 相对惩罚差**：
     - 绝对 `VP35m ISG17` 上限：**`MDDC 10.020 > A549 8.484`（`+1.536`）**（与 `H2` `DBTRG 8.09 > HOS 7.36` 完全一致！）；
     - 相对惩罚 `VP35m − WT`：**`MDDC +4.092` vs `A549 +6.790`**（A549 `WT=1.694` 几乎被完全压制在基线！）。
   - **主检验 `DID = [VP35m − WT]_MDDC − [VP35m − WT]_A549`**：**`-2.698`**（Welch `t = -8.487`, `df = 2.45`, **`p = 7.06e-03`**, Welch 95% CI `[-3.850, -1.547]`, 分层自助法 95% CI `[-3.118, -2.131]`；**跨系 z 标准化敏感性 `z_DID = -0.558`**）→ **反向否定朴素 M1-fold `DID > 0`，清晰落入 M2/headroom 机制域（叠加 A549 更高基线 `KPNA3`）**！

3. **探索项 `S4`（不计入 `m = 9`）：`GSE312753` 6 株 A549 CRISPR-Cas9 KO**：
   - `Δ(VP35m − Mock)` 波动极窄（`WT = 6.860`；`TRAC 7.102 [+0.242]`, `CXCL11 6.976 [+0.116]`, `AXL 6.913 [+0.053]`, `IL-27 6.727 [-0.133]`, `LRRC25 6.589 [-0.272]`, `IDO1 6.580 [-0.281]`），表明单个下游效应因子缺失仅微调 `±0.28` log2CPM，而细胞类型基线状态主导 `2.70` log2CPM 级差异。

4. **非盲/部分覆盖对照登记（与 `m=9` 严格隔离）**：`PMC13056009`（Ashander 2026 RPE VP24，仅 RT-qPCR/ELISA；**2026-12-20 `CHG-0020` 已完成 Appendix 1/2 PDF 核验**，详见 `WP3_2_S3_PMC13056009_ADDENDUM.md` — `app-1.pdf` 与 `app-2.pdf` 逐字节相同，另检出正文“4h 无显著差异”与 Supplementary Fig. 1 `All isolates / KPNA6 / 4h + poly I:C` 标 `*` 的图文不一致）、`GSE100839`（`NON-NAIVE` ARPE-19 EBOV）、`GSE300073`/`GSE298600`（`NON-NAIVE` SRA FASTQ 独立副轨）。

## 2. 产物与独立复核

- 脚本与主表：`wp3_2_fetch_salmon.py`、`wp3_2_run.py`、`wp3_2_figures.py`、`wp3_2_download_manifest.json`、`wp3_2_results.json`、`wp3_2_gse312754_mddc_{samples,donor_means}.tsv`、`wp3_2_gse312753_a549_samples.tsv`、`wp3_2_s4_a549_crispr_ko.tsv`
- 图件（300 dpi PNG + PDF）：`figures/fig_wp3_2_{h4_h5_filovirus,s4_crispr_ko}.{png,pdf}`
- 独立复核：`_coord/round_FLAGSHIP_UPGRADE_20261219/verify_wp3_2/VERIFY_WP3_2.json` → **`5 PASS / 0 FAIL / 1 NOTE`**（`all_gates_pass=true`）。
