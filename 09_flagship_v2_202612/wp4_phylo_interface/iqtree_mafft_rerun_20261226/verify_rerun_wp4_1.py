#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""CHG-0044 independent verification: WP4.1 MAFFT + IQ-TREE + ASR rerun outputs."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
from Bio import SeqIO

OUT = Path(__file__).resolve().parent
WP4 = OUT.parent
FROZEN_FASTA = WP4 / "wp4_1_6sp_vp24_251aa.fasta"
RES = json.loads((OUT / "wp4_1_rerun_results.json").read_text(encoding="utf-8"))
CMP = pd.read_csv(OUT / "asr_focal_comparison.tsv", sep="\t")

checks: list[dict] = []


def chk(name: str, cond: bool, detail: str = "") -> None:
    checks.append({"check": name, "passed": bool(cond), "detail": detail})


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


# 1. inputs unchanged / recorded
chk("input_frozen_alignment_sha_matches_recorded",
    sha256(FROZEN_FASTA) == RES["inputs"]["frozen_alignment"]["sha256"],
    sha256(FROZEN_FASTA)[:16])
frz = list(SeqIO.parse(str(FROZEN_FASTA), "fasta"))
chk("frozen_alignment_6x251_no_gaps",
    len(frz) == 6 and all(len(r.seq) == 251 and "-" not in str(r.seq) for r in frz),
    f"n={len(frz)}, lengths={[len(r.seq) for r in frz]}")

# 2. MAFFT output
aln = list(SeqIO.parse(str(OUT / "mafft" / "wp4_1_6sp_mafft_aligned.fasta"), "fasta"))
aln_len = len(aln[0].seq) if aln else 0
chk("mafft_6_seqs_251_columns_zero_gaps",
    len(aln) == 6 and aln_len == 251 and sum(str(r.seq).count("-") for r in aln) == 0,
    f"n={len(aln)}, len={aln_len}")
chk("mafft_alignment_identical_to_frozen",
    {r.id: str(r.seq) for r in aln} == {r.id: str(r.seq) for r in frz})
chk("mafft_version_recorded_7_526",
    "7.526" in (OUT / "mafft" / "mafft_version.txt").read_text(encoding="utf-8", errors="replace"))

# 3. IQ-TREE MFP tree
mfp = RES["iqtree"]["mfp"]
chk("mfp_best_model_recorded", isinstance(mfp["model"], str) and len(mfp["model"]) > 0, mfp["model"])
chk("mfp_topology_identical_to_old_T1_RF0",
    mfp["rf_vs_old_wp4_1_T1"]["rf_distance"] == 0
    and mfp["rf_vs_old_wp4_1_T1"]["identical_topology"] is True
    and mfp["rf_vs_old_wp4_1_T1"]["shared_splits"] == 3,
    json.dumps(mfp["rf_vs_old_wp4_1_T1"]))
chk("mfp_ufboot_supports_present_3_splits",
    len(mfp["ufboot_splits"]) == 3 and all(isinstance(v, (int, float)) for v in mfp["ufboot_splits"].values()),
    json.dumps(mfp["ufboot_splits"]))
chk("mfp_treefile_exists", Path(mfp["treefile"]).exists(), mfp["treefile"])

lg = RES["iqtree"]["lg_g4"]
chk("lg_g4_topology_identical_to_old_T1_RF0",
    lg["rf_vs_old_wp4_1_T1"]["rf_distance"] == 0 and lg["rf_vs_old_wp4_1_T1"]["identical_topology"] is True,
    json.dumps(lg["rf_vs_old_wp4_1_T1"]))
chk("lg_g4_loglik_recorded", isinstance(lg["loglik"], float), str(lg["loglik"]))

# 4. ASR state files
for tag, path in [
    ("mfp_model", OUT / "iqtree" / "mfp_asr" / "wp4_1_mfp_asr.state"),
    ("lg_g4", OUT / "iqtree" / "lg_g4_asr" / "wp4_1_lg_g4_asr.state"),
]:
    rows = [l for l in path.read_text(encoding="utf-8", errors="replace").splitlines() if not l.startswith("#")]
    header = rows[0].split("\t")
    nodes = sorted({l.split("\t")[0] for l in rows[1:]})
    sites = {int(l.split("\t")[1]) for l in rows[1:]}
    chk(f"asr_state_{tag}_4_nodes_5_focal_sites",
        nodes == ["N_BT", "N_BTE", "N_SR", "N_SRB"] and {83, 135, 140, 141, 184} <= sites,
        f"nodes={nodes}, n_rows={len(rows)-1}")
    chk(f"asr_state_{tag}_20_prob_columns",
        sum(1 for c in header if c.startswith("p_")) == 20,
        f"n_p={sum(1 for c in header if c.startswith('p_'))}")

# 5. comparison counts
for tag, expect_agree, expect_tot in [("mfp_model", 19, 20), ("lg_g4", 20, 20)]:
    sub = CMP[CMP["model_tag"] == tag]
    chk(f"asr_map_agreement_{tag}_{expect_agree}_of_{expect_tot}",
        int(sub["map_agree"].sum()) == expect_agree and len(sub) == expect_tot,
        f"{int(sub['map_agree'].sum())}/{len(sub)}")

# 6. two-step conclusion flags
flags = RES["asr_two_step_flags"]
for tag in ["mfp_model", "lg_g4"]:
    vals = flags[tag]
    chk(f"two_step_flags_all_true_{tag}", all(vals.values()), json.dumps(vals))
    chk(f"two_step_N_BT_135Q_141A_{tag}",
        vals.get("N_BT_135_Q") is True and vals.get("N_BT_141_A") is True)
    chk(f"two_step_N_BTE_83P_135N_141V_{tag}",
        vals.get("N_BTE_83_P") is True and vals.get("N_BTE_135_N") is True and vals.get("N_BTE_141_V") is True)

# 7. topology evaluation: T1 best under both models, others delta AIC > 0
for model_tag, tv in RES["iqtree"]["topology_eval"].items():
    rows = tv["rows"]
    best = min(rows, key=lambda r: r["delta_aic_vs_best"])
    others = [r["delta_aic_vs_best"] for r in rows if r["topology"].split("_")[0] != "T1"]
    chk(f"topology_eval_{model_tag}_T1_best_and_others_positive",
        best["topology"].split("_")[0] == "T1" and all(x > 0 for x in others),
        f"T1 delta=0, others={others}")

        # 8. MAFFT strategy
chk("mafft_strategy_LINSi_recorded", "L-INS-i" in (OUT / "mafft" / "mafft_strategy.txt").read_text(encoding="utf-8", errors="replace"))

all_pass = all(c["passed"] for c in checks)
summary = {
    "chg": "CHG-0044",
    "all_pass": all_pass,
    "n_checks": len(checks),
    "n_pass": sum(1 for c in checks if c["passed"]),
    "n_fail": sum(1 for c in checks if not c["passed"]),
    "checks": checks,
}
(OUT / "VERIFY_RERUN_WP4_1.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
for c in checks:
    print(("PASS" if c["passed"] else "FAIL"), c["check"], "|", c["detail"][:120])
print(f"\n{summary['n_pass']}/{summary['n_checks']} PASS  all_pass={all_pass}")
raise SystemExit(0 if all_pass else 1)
