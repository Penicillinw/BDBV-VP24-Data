# WP3.2 `S3` 闭合补充报告：`PMC13056009`（Ashander et al. 2026）Appendix 1/2 核验

- **日期**：`2026-12-20`（存档 `CHG-0020`）
- **定位**：**`S3` 探索性低-`Δ6` 原代人 RPE 参照（不入 `m = 9` 盲测主族；无全转录组、无原始数值表）**。
- **红线**：质粒为 **EBOV Yambuku-Mayinga (`MK114118.1`) VP24**，绝非 BDBV VP24；未释放原始 Ct 或归一化表达表，**不做任何数字编造**。

## 1. 文件取证（`app-1.pdf` 与 `app-2.pdf` 逐字节相同）

- 本地路径：`analysis\flagship_v2_20261219\wp3_multivirus_validation\layer2_filovirus\downloads\PMC13056009\PMC13056009_mv-v32-34-app-1.pdf`
- 字节数 / SHA-256：`354,103` B / `aa0264a549c80b5cd6466955222141f744d87ae5e5f94bf83d86966146ebaa25`
- 说明：*Molecular Vision* 在 Appendix 1 与 Appendix 2 两个链接下发布了**逐字节相同**的 1 页 PDF，同时包含 Supplementary Table 1 与 Supplementary Figure 1。

## 2. Supplementary Table 1（`KPNA1/5/6` RT-qPCR 引物）

| 基因 | 引物序列 (`5'-3'`) | 产物 (bp) | NCBI 登录号 | 来源 |
|---|---|---:|---|---|
| `KPNA1` | F: `GTGATCTCCTCACGGTCATG` / R: `CATAGGAGCCTCACACTG` | 314 | `NM_002264.4` | Kim et al. 2015 |
| `KPNA5` | F: `TGACTCACTGGGTGTGGTCT` / R: `GTTTCGCAAGCAGCCAGTAG` | 352 | `NM_001366306.2` | 院内设计（测序确认） |
| `KPNA6` | F: `ACTGTTCAGCCCTACCTTGC` / R: `CCTCCTGATGTGGCATTGGT` | 226 | `NM_012316.5` | Yu et al. 2022 |

## 3. Supplementary Figure 1（4 株原代人 RPE，`NI` vs `VP24` ± poly I:C）逐格视觉审计

| 转录本 | `All isolates` (n=4, 配对) | Isolate 1 | Isolate 2 | Isolate 3 | Isolate 4 |
|---|---|---|---|---|---|
| `KPNA1` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / **24h `*` (VP24↑)** | 4h `ns` / 24h `ns` |
| `KPNA5` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` |
| `KPNA6` | **4h `*` [与正文冲突!]** / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / **24h `*` (VP24↑)** | 4h `ns` / **24h `*` (VP24↑)** |

> **源文献图文不一致记录（重要质控发现）**：`PMC13056009` 正文 Results 称 `"There were no significant expression differences at 4 h, but at 24 h, KPNA1 transcript increased in one isolate, and KPNA6 transcript increased in two isolates in the presence of VP24 (Appendix 2)"`；但高分辨率（400 DPI）裁剪核验 Supplementary Figure 1 左下角 **`All isolates / KPNA6 / 4 hrs + poly I:C`** 显示清晰的 **`*`（*p* < 0.05，VP24 略高于 NI）** 显著性括号，而 4 株单独柱状图在 4h 均为 `ns`。因无原始数值表，无法复算区分“正文漏述”抑或“图注标错”，仅如实记入审计。

## 4. 对 M3（KPNA 竞争轴）的启示与边界

- 低-`Δ6` 原代人 RPE 中，EBOV VP24 存在下 `KPNA5` 全部 `ns`，`KPNA1`（1/4 株）与 `KPNA6`（2/4 株）于 24h 呈个体依赖性上调（另有 `KPNA6` 4h 汇总 `*` 待核实）；与论文自身讨论一致，提示潜在反馈效应但**未做多重检验校正**且**样本量仅 `n = 4` 原代供者**。
- **不可替代** BDBV–EBOV 同细胞配对实验或盲测低-`Δ` RPE 全转录组（`m = 9` 缺口仍在）。
