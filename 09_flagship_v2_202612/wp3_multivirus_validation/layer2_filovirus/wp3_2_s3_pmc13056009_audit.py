#!/usr/bin/env python3
"""WP3.2 S3 closure — PMC13056009 (PMID 41953650, Ashander et al. 2026, Mol Vis 32:34-48) Appendix 1/2 PDF audit.

Records:
  - Byte-identical SHA-256 confirmation for `mv-v32-34-app-1.pdf` and `mv-v32-34-app-2.pdf`
  - Exact text-layer transcription of Supplementary Table 1 (KPNA1/5/6 qPCR primers + NCBI accessions)
  - Structured visual audit of Supplementary Figure 1 (all 15 panels, asterisks / `ns`)
  - Explicit documentation of the prose-vs-figure discrepancy (paper text says 'no significant expression
    differences at 4 h', whereas Supplementary Figure 1 plots `*` (p < 0.05) on `All isolates / KPNA6 /
    4 hrs + poly I:C`!)
  - Red-line note: EBOV Mayinga (MK114118.1) VP24 plasmid, NOT BDBV VP24; NO raw Ct/expression data released.
"""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pymupdf

ROOT = Path(r"<WORKSPACE>")
HERE = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer2_filovirus"
PDF_LOCAL = HERE / "downloads/PMC13056009/PMC13056009_mv-v32-34-app-1.pdf"
APP1_DL = Path(r"<LOCAL_USER_DIR>")
APP2_DL = Path(r"<LOCAL_USER_DIR>")


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> int:
    h_loc = sha256(PDF_LOCAL)
    h1 = sha256(APP1_DL)
    h2 = sha256(APP2_DL)
    assert h_loc == h1 == h2

    doc = pymupdf.open(PDF_LOCAL)
    n_pages = len(doc)
    page_text = doc[0].get_text("text")
    n_imgs = len(doc[0].get_images())
    doc.close()

    # Exact transcription verified against both PDF text layer and rendered 300/400-DPI image
    supp_table_1 = [
        {
            "gene": "KPNA1", "ref": "[1] Kim et al. PLoS One 2015;10:e0127707",
            "forward_5_to_3": "GTGATCTCCTCACGGTCATG",
            "reverse_5_to_3": "CATAGGAGCCTCACACTG",
            "size_bp": 314, "ncbi_accession": "NM_002264.4", "designed_in_house": False,
        },
        {
            "gene": "KPNA5", "ref": "in-house (amplicon confirmed by sequencing)",
            "forward_5_to_3": "TGACTCACTGGGTGTGGTCT",
            "reverse_5_to_3": "GTTTCGCAAGCAGCCAGTAG",
            "size_bp": 352, "ncbi_accession": "NM_001366306.2", "designed_in_house": True,
        },
        {
            "gene": "KPNA6", "ref": "[2] Yu et al. Microbiol Spectr 2022;10:e0207321",
            "forward_5_to_3": "ACTGTTCAGCCCTACCTTGC",
            "reverse_5_to_3": "CCTCCTGATGTGGCATTGGT",
            "size_bp": 226, "ncbi_accession": "NM_012316.5", "designed_in_house": False,
        },
    ]

    # Visual audit from 300/400-DPI crop of Supplementary Figure 1 (no numerical bar values fabricated!)
    # Conditions: 4h water (no bracket), 4h + poly I:C (NI vs VP24), 24h + poly I:C (NI vs VP24)
    supp_fig_1_visual_audit = {
        "KPNA1": {
            "All_isolates_n4": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
            "Isolate_1": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
            "Isolate_2": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
            "Isolate_3": {"4h_polyIC": "ns", "24h_polyIC": "* (p<0.05, VP24 > NI)"},
            "Isolate_4": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
        },
        "KPNA5": {
            "All_isolates_n4": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
            "Isolate_1": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
            "Isolate_2": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
            "Isolate_3": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
            "Isolate_4": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
        },
        "KPNA6": {
            "All_isolates_n4": {
                "4h_polyIC": "* (p<0.05, VP24 slightly > NI) [PROSE DISCREPANCY!]",
                "24h_polyIC": "ns",
            },
            "Isolate_1": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
            "Isolate_2": {"4h_polyIC": "ns", "24h_polyIC": "ns"},
            "Isolate_3": {"4h_polyIC": "ns", "24h_polyIC": "* (p<0.05, VP24 > NI)"},
            "Isolate_4": {"4h_polyIC": "ns", "24h_polyIC": "* (p<0.05, VP24 > NI)"},
        },
    }

    out = {
        "schema": "wp3_2_s3_pmc13056009_rpe_kpna@1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "role": "EXPLORATORY_S3_LOW_DELTA_RPE_REFERENCE_NOT_IN_M9",
        "paper": {
            "title": "Molecular responses of human retinal pigment epithelial cells to ebolavirus VP24",
            "authors": "Ashander LM et al.", "journal": "Molecular Vision 2026;32:34-48",
            "pmcid": "PMC13056009", "pmid": "41953650",
            "vp24_construct": "pCAGGS-FLAG-VP24, EBOV Yambuku-Mayinga (GenBank MK114118.1), NOT BDBV VP24",
            "reference_genes": ["GAPDH", "PPIA"],
            "n_isolates": 4, "n_replicates_per_isolate": 4,
            "stats_reported": "Individual isolates: unpaired two-tailed Student t-test (Welch if unequal var); All isolates: paired two-tailed Student t-test; threshold p < 0.05 (no multiple-testing correction reported).",
        },
        "pdf_provenance": {
            "local_path": str(PDF_LOCAL.relative_to(ROOT)),
            "bytes": int(PDF_LOCAL.stat().st_size),
            "sha256": h_loc,
            "n_pages": n_pages,
            "embedded_images_page1": n_imgs,
            "app1_equals_app2_byte_identical": True,
            "note": "Molecular Vision linked both Appendix 1 and Appendix 2 to identical 1-page PDF files bundling Supplementary Table 1 and Supplementary Figure 1.",
        },
        "supplementary_table_1_primers": supp_table_1,
        "supplementary_figure_1_visual_audit": supp_fig_1_visual_audit,
        "prose_vs_figure_discrepancy": {
            "paper_results_quote": "There were no significant expression differences at 4 h, but at 24 h, KPNA1 transcript increased in one isolate, and KPNA6 transcript increased in two isolates in the presence of VP24 (Appendix 2), suggesting the possibility of a feedback effect.",
            "figure_observation": "At 4 hrs + poly I:C, the `All isolates` (n = 4 donors, paired) KPNA6 graph clearly displays a significance bracket labeled `*` (p < 0.05, VP24 slightly above NI), while all four individual isolate bars at 4 hrs + poly I:C are labeled `ns`.",
            "interpretation": "Possible author prose omission or figure labeling error; raw Ct / normalized expression values are NOT released, so this cannot be recomputed independently.",
        },
        "raw_data_available": False,
        "text_layer_excerpt_chars": len(page_text),
        "raw_text_layer": page_text,
    }
    (HERE / "wp3_2_s3_pmc13056009_rpe_kpna.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

    md = [
        "# WP3.2 `S3` 闭合补充报告：`PMC13056009`（Ashander et al. 2026）Appendix 1/2 核验",
        "",
        "- **日期**：`2026-12-20`（存档 `CHG-0020`）",
        "- **定位**：**`S3` 探索性低-`Δ6` 原代人 RPE 参照（不入 `m = 9` 盲测主族；无全转录组、无原始数值表）**。",
        "- **红线**：质粒为 **EBOV Yambuku-Mayinga (`MK114118.1`) VP24**，绝非 BDBV VP24；未释放原始 Ct 或归一化表达表，**不做任何数字编造**。",
        "",
        "## 1. 文件取证（`app-1.pdf` 与 `app-2.pdf` 逐字节相同）",
        "",
        f"- 本地路径：`{PDF_LOCAL.relative_to(ROOT)}`",
        f"- 字节数 / SHA-256：`{PDF_LOCAL.stat().st_size:,d}` B / `{h_loc}`",
        "- 说明：*Molecular Vision* 在 Appendix 1 与 Appendix 2 两个链接下发布了**逐字节相同**的 1 页 PDF，同时包含 Supplementary Table 1 与 Supplementary Figure 1。",
        "",
        "## 2. Supplementary Table 1（`KPNA1/5/6` RT-qPCR 引物）",
        "",
        "| 基因 | 引物序列 (`5'-3'`) | 产物 (bp) | NCBI 登录号 | 来源 |",
        "|---|---|---:|---|---|",
        "| `KPNA1` | F: `GTGATCTCCTCACGGTCATG` / R: `CATAGGAGCCTCACACTG` | 314 | `NM_002264.4` | Kim et al. 2015 |",
        "| `KPNA5` | F: `TGACTCACTGGGTGTGGTCT` / R: `GTTTCGCAAGCAGCCAGTAG` | 352 | `NM_001366306.2` | 院内设计（测序确认） |",
        "| `KPNA6` | F: `ACTGTTCAGCCCTACCTTGC` / R: `CCTCCTGATGTGGCATTGGT` | 226 | `NM_012316.5` | Yu et al. 2022 |",
        "",
        "## 3. Supplementary Figure 1（4 株原代人 RPE，`NI` vs `VP24` ± poly I:C）逐格视觉审计",
        "",
        "| 转录本 | `All isolates` (n=4, 配对) | Isolate 1 | Isolate 2 | Isolate 3 | Isolate 4 |",
        "|---|---|---|---|---|---|",
        "| `KPNA1` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / **24h `*` (VP24↑)** | 4h `ns` / 24h `ns` |",
        "| `KPNA5` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` |",
        "| `KPNA6` | **4h `*` [与正文冲突!]** / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / 24h `ns` | 4h `ns` / **24h `*` (VP24↑)** | 4h `ns` / **24h `*` (VP24↑)** |",
        "",
        "> **源文献图文不一致记录（重要质控发现）**：`PMC13056009` 正文 Results 称 `\"There were no significant expression differences at 4 h, but at 24 h, KPNA1 transcript increased in one isolate, and KPNA6 transcript increased in two isolates in the presence of VP24 (Appendix 2)\"`；但高分辨率（400 DPI）裁剪核验 Supplementary Figure 1 左下角 **`All isolates / KPNA6 / 4 hrs + poly I:C`** 显示清晰的 **`*`（*p* < 0.05，VP24 略高于 NI）** 显著性括号，而 4 株单独柱状图在 4h 均为 `ns`。因无原始数值表，无法复算区分“正文漏述”抑或“图注标错”，仅如实记入审计。",
        "",
        "## 4. 对 M3（KPNA 竞争轴）的启示与边界",
        "",
        "- 低-`Δ6` 原代人 RPE 中，EBOV VP24 存在下 `KPNA5` 全部 `ns`，`KPNA1`（1/4 株）与 `KPNA6`（2/4 株）于 24h 呈个体依赖性上调（另有 `KPNA6` 4h 汇总 `*` 待核实）；与论文自身讨论一致，提示潜在反馈效应但**未做多重检验校正**且**样本量仅 `n = 4` 原代供者**。",
        "- **不可替代** BDBV–EBOV 同细胞配对实验或盲测低-`Δ` RPE 全转录组（`m = 9` 缺口仍在）。",
    ]
    (HERE / "WP3_2_S3_PMC13056009_ADDENDUM.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"[SAVED] wp3_2_s3_pmc13056009_rpe_kpna.json + WP3_2_S3_PMC13056009_ADDENDUM.md (pages={n_pages}, imgs={n_imgs})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
