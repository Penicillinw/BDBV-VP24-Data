#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CHG-0044 — WP4.1 phylogeny re-analysis with MAFFT 7.526 + IQ-TREE 2.4.0.

Purpose
-------
Replace the self-implemented exact F81-AA Felsenstein-pruning ML + NJ bootstrap +
marginal empirical-Bayes ASR (CHG-0011, wp4_1_run.py) with the standard tools:
  * MSA   : MAFFT v7.526 (Windows build) `--auto`
  * Tree  : IQ-TREE 2.4.0 (ModelFinder `-m MFP` + UFBoot `-B 1000`)
  * ASR   : IQ-TREE `--ancestral` (empirical Bayes marginal posterior)
  * Sens. : pre-specified LG+G4 (UFBoot 1000 + ASR)
  * Topo  : fixed-topology likelihood for the 5 candidate topologies (T1–T5)
            under the MFP-selected model and under LG+G4

Inputs (read-only, frozen):
  analysis/flagship_v2_20261219/wp4_phylo_interface/wp4_1_6sp_vp24_251aa.fasta
  analysis/flagship_v2_20261219/wp4_phylo_interface/wp4_1_results.json
  analysis/flagship_v2_20261219/wp4_phylo_interface/wp4_1_marginal_asr_focal_sites.tsv

Outputs (new, isolated in this directory):
  mafft/…, iqtree/…, wp4_1_rerun_results.json, asr_focal_comparison.tsv,
  MAFFT_IQTREE_RERUN_REPORT.md
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from Bio import Phylo, SeqIO

ROOT = Path(r"<WORKSPACE>")
WP4 = ROOT / "analysis" / "flagship_v2_20261219" / "wp4_phylo_interface"
OUT = Path(__file__).resolve().parent

FROZEN_FASTA = WP4 / "wp4_1_6sp_vp24_251aa.fasta"
OLD_RESULTS = WP4 / "wp4_1_results.json"
OLD_ASR_TSV = WP4 / "wp4_1_marginal_asr_focal_sites.tsv"

IQTREE = Path(
    r"<LOCAL_USER_DIR>"
    r"\iqtree-2.4.0-Windows\bin\iqtree2.exe"
)
MAFFT_ZIP = OUT / "tools" / "mafft-7.526-win64-signed.zip"
MAFFT_DIR = OUT / "tools" / "mafft-win"
MAFFT_BAT = MAFFT_DIR / "mafft.bat"

SEED = 20261220
FOCAL = [83, 135, 140, 141, 184]
SP = ["BDBV", "TAFV", "EBOV", "SUDV", "RESTV", "BOMV"]
ASR_NODES = ["N_BT", "N_BTE", "N_SR", "N_SRB"]

# Candidate topologies from wp4_1_run.py (16 unrooted tree space restricted to 5)
TOPOS = {
    "T1_((BDBV,TAFV),EBOV)_((SUDV,RESTV),BOMV)": "(((BDBV,TAFV),EBOV),((SUDV,RESTV),BOMV));",
    "T2_((BDBV,TAFV),EBOV)_((RESTV,BOMV),SUDV)": "(((BDBV,TAFV),EBOV),((RESTV,BOMV),SUDV));",
    "T3_((BDBV,TAFV),EBOV)_((SUDV,BOMV),RESTV)": "(((BDBV,TAFV),EBOV),((SUDV,BOMV),RESTV));",
    "T4_((BDBV,EBOV),TAFV)_((SUDV,RESTV),BOMV)": "(((BDBV,EBOV),TAFV),((SUDV,RESTV),BOMV));",
    "T5_((TAFV,EBOV),BDBV)_((SUDV,RESTV),BOMV)": "(((TAFV,EBOV),BDBV),((SUDV,RESTV),BOMV));",
}

LABELED_T1 = (
    "(((BDBV|VP24|251aa,TAFV|VP24|251aa)N_BT,EBOV|VP24|251aa)N_BTE,"
    "((SUDV|VP24|251aa,RESTV|VP24|251aa)N_SR,BOMV|VP24|251aa)N_SRB);"
)


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_cmd(cmd: list[str], cwd: Path, log: Path | None = None, timeout: int = 1800) -> subprocess.CompletedProcess:
    r = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True, errors="replace", timeout=timeout)
    if log is not None:
        log.write_text(
            "CMD: " + " ".join(cmd) + "\nRC: " + str(r.returncode) + "\n=== STDOUT ===\n"
            + (r.stdout or "") + "\n=== STDERR ===\n" + (r.stderr or ""),
            encoding="utf-8",
        )
    if r.returncode != 0:
        raise RuntimeError(f"command failed rc={r.returncode}: {cmd}\n{(r.stderr or '')[-800:]}")
    return r


def norm_species(name: str) -> str:
    return name.split("|")[0]


def splits_from_tree(treefile: Path) -> dict:
    """Unrooted split map (canonical split tuple -> support) from an IQ-TREE treefile."""
    t = Phylo.read(str(treefile), "newick")
    leaves = frozenset(norm_species(x.name) for x in t.get_terminals())
    out = {}
    for cl in t.find_clades():
        if cl.is_terminal():
            continue
        s = frozenset(norm_species(x.name) for x in cl.get_terminals())
        if len(s) == len(leaves) or len(s) < 2:
            continue
        comp = leaves - s
        canon = s if (len(s) < len(comp) or (len(s) == len(comp) and tuple(sorted(s)) < tuple(sorted(comp)))) else comp
        out[tuple(sorted(canon))] = cl.confidence
    return out


def parse_iqtree_report(path: Path) -> dict:
    txt = path.read_text(encoding="utf-8", errors="replace")
    res = {"best_model": None, "loglik": None, "n_taxa": None, "n_sites": None}
    for line in txt.splitlines():
        if "Best-fit model according to BIC:" in line:
            res["best_model"] = line.split(":", 1)[1].strip()
        elif "Model of substitution:" in line and res["best_model"] is None:
            res["best_model"] = line.split(":", 1)[1].strip()
        m = re.search(r"Log-likelihood of the tree:\s*(-?[\d.]+)", line)
        if m and res["loglik"] is None:
            res["loglik"] = float(m.group(1))
        m = re.search(r"Input data:\s*(\d+)\s+sequences with\s+(\d+)\s+amino-acid sites", line)
        if m:
            res["n_taxa"] = int(m.group(1))
            res["n_sites"] = int(m.group(2))
    return res


def parse_state(state_path: Path) -> dict:
    """Return {(node, site): {'MAP': str, 'P': float, 'top3': str}} from IQ-TREE .state."""
    lines = [l for l in state_path.read_text(encoding="utf-8", errors="replace").splitlines() if not l.startswith("#")]
    header = lines[0].split("\t")
    p_cols = [c for c in header if c.startswith("p_") and len(c) == 3]
    idx = {name: i for i, name in enumerate(header)}
    out = {}
    for line in lines[1:]:
        f = line.split("\t")
        if len(f) < len(header):
            continue
        node, site = f[idx["Node"]], int(f[idx["Site"]])
        probs = {c[2]: float(f[idx[c]]) for c in p_cols}
        top3 = sorted(probs.items(), key=lambda kv: -kv[1])[:3]
        out[(node, site)] = {
            "MAP": f[idx["State"]],
            "P": float(f[idx["p_" + f[idx["State"]]]]),
            "top3": ";".join(f"{k}:{v:.3f}" for k, v in top3),
        }
    return out


def build_newick_from_old_edges(edges: list[dict], root: str = "R") -> str:
    children: dict[str, list[tuple[str, float]]] = {}
    for e in edges:
        children.setdefault(e["parent"], []).append((e["child"], float(e["blen"])))

    def rec(n: str) -> str:
        ch = children.get(n, [])
        if not ch:
            return n
        return "(" + ",".join(rec(c) + f":{b:.10g}" for c, b in ch) + ")" + ("" if n == root else n)

    return rec(root) + ";"


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "mafft").mkdir(exist_ok=True)
    (OUT / "iqtree").mkdir(exist_ok=True)

    summary: dict = {
        "chg": "CHG-0044",
        "wp": "WP4.1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "seed": SEED,
        "inputs": {
            "frozen_alignment": {"path": str(FROZEN_FASTA), "sha256": sha256(FROZEN_FASTA)},
            "old_results": {"path": str(OLD_RESULTS), "sha256": sha256(OLD_RESULTS)},
            "old_asr_table": {"path": str(OLD_ASR_TSV), "sha256": sha256(OLD_ASR_TSV)},
            "mafft_zip": {"path": str(MAFFT_ZIP), "sha256": sha256(MAFFT_ZIP)},
            "iqtree_binary": {"path": str(IQTREE), "version": "2.4.0"},
        },
    }

    # ---------------------------------------------------------------- MAFFT
    recs = list(SeqIO.parse(str(FROZEN_FASTA), "fasta"))
    assert len(recs) == 6 and all(len(r.seq) == 251 and "-" not in str(r.seq) for r in recs), "unexpected frozen alignment"
    raw_fa = OUT / "mafft" / "wp4_1_6sp_raw.fasta"
    SeqIO.write(recs, str(raw_fa), "fasta")

    if not MAFFT_BAT.exists():
        zipfile.ZipFile(MAFFT_ZIP).extractall(OUT / "tools")

    # NOTE: the Windows MAFFT .bat sets TMPDIR from %TMP%, and the bundled msys
    # bash then fails to create temp dirs under this machine's profile temp path.
    # We therefore call the bundled bash + /usr/bin/mafft directly with an
    # explicit MSYS-style TMPDIR (/c/...) and an ASCII working directory.
    import tempfile
    mafft_bash = MAFFT_DIR / "usr" / "bin" / "bash.exe"
    ascii_root = Path("C:/mafft_tmp")
    ascii_root.mkdir(parents=True, exist_ok=True)
    mafft_work = Path(tempfile.mkdtemp(prefix="wp4_1_mafft_", dir=str(ascii_root)))
    shutil.copy(raw_fa, mafft_work / "raw.fasta")
    menv = dict(os.environ)
    menv["PATH"] = str(MAFFT_DIR / "usr" / "bin") + ";" + menv.get("PATH", "")
    menv["MAFFT_BINARIES"] = "/usr/lib/mafft"
    menv["TMPDIR"] = "/c/mafft_tmp"
    menv["MAFFT_TMPDIR"] = "/c/mafft_tmp"

    ver = subprocess.run([str(mafft_bash), "/usr/bin/mafft", "--version"], cwd=str(mafft_work),
                         capture_output=True, text=True, errors="replace", timeout=180, env=menv)
    ver_txt = (ver.stdout or "") + (ver.stderr or "")
    m = re.search(r"v?(\d+\.\d+)\s*\(([^)]+)\)", ver_txt)
    mafft_version = m.group(0).strip() if m else "unknown"
    (OUT / "mafft" / "mafft_version.txt").write_text(ver_txt, encoding="utf-8")

    r = subprocess.run([str(mafft_bash), "/usr/bin/mafft", "--auto", "raw.fasta"], cwd=str(mafft_work),
                       capture_output=True, text=True, errors="replace", timeout=600, env=menv)
    if r.returncode != 0:
        raise RuntimeError("MAFFT failed: " + (r.stderr or "")[-500:])
    aligned_fa = OUT / "mafft" / "wp4_1_6sp_mafft_aligned.fasta"
    aligned_fa.write_text(r.stdout, encoding="utf-8")
    (OUT / "mafft" / "mafft_stderr.log").write_text(r.stderr or "", encoding="utf-8")
    m_strategy = re.search(r"Strategy:\s*\n?\s*(.+)", r.stderr or "")
    if m_strategy:
        (OUT / "mafft" / "mafft_strategy.txt").write_text(m_strategy.group(1).strip(), encoding="utf-8")

    aln = list(SeqIO.parse(str(aligned_fa), "fasta"))
    aln_seqs = {rec.id: str(rec.seq) for rec in aln}
    frz_seqs = {rec.id: str(rec.seq) for rec in recs}
    mafft_aln_len = len(aln[0].seq)
    mafft_summary = {
        "version": mafft_version,
        "args": ["--auto"],
        "n_seqs": len(aln),
        "aligned_length": mafft_aln_len,
        "gaps_total": int(sum(str(x.seq).count("-") for x in aln)),
        "identical_to_frozen_alignment": bool(aln_seqs == frz_seqs),
        "same_order_as_frozen": [x.id for x in aln] == [x.id for x in recs],
    }
    summary["mafft"] = mafft_summary

    # ------------------------------------------------------- old ML tree + ASR
    old = json.loads(OLD_RESULTS.read_text(encoding="utf-8"))
    old_ml = old["ml_and_asr"]
    old_tree_nwk = build_newick_from_old_edges(old_ml["best_edges"])
    (OUT / "iqtree" / "old_wp4_1_best_tree.nwk").write_text(old_tree_nwk + "\n", encoding="utf-8")
    old_splits = splits_from_tree(OUT / "iqtree" / "old_wp4_1_best_tree.nwk")

    old_asr = pd.read_csv(OLD_ASR_TSV, sep="\t")
    old_asr_map = {}
    for _, row in old_asr.iterrows():
        site = int(row["site_1based"])
        for node in ["N_BT", "N_BTE", "N_SR", "N_SRB", "R"]:
            mk, pk, tk = f"ASR_{node}_MAP", f"ASR_{node}_P", f"ASR_{node}_top3"
            if mk in old_asr.columns:
                old_asr_map.setdefault(node, {})[site] = {
                    "MAP": str(row[mk]), "P": float(row[pk]), "top3": str(row[tk]),
                }
    summary["old"] = {
        "best_topology_name": old_ml["best_topology"],
        "best_loglik": old_ml["best_loglik"],
        "old_bootstrap_B1000_splits": old_ml.get("bootstrap_B1000_splits"),
        "n_old_splits": len(old_splits),
    }

    # ------------------------------------------------------ IQ-TREE: MFP run
    mfp_dir = OUT / "iqtree" / "mfp"
    mfp_dir.mkdir(exist_ok=True)
    run_cmd([str(IQTREE), "-s", str(aligned_fa), "-m", "MFP", "-B", "1000",
             "-seed", str(SEED), "-pre", "wp4_1_mfp"],
            cwd=mfp_dir, log=mfp_dir / "run.log")
    mfp_rep = parse_iqtree_report(mfp_dir / "wp4_1_mfp.iqtree")
    mfp_splits = splits_from_tree(mfp_dir / "wp4_1_mfp.treefile")
    mfp_best_model = mfp_rep["best_model"]

    def rf_between(a: dict, b: dict) -> dict:
        sa, sb = set(a), set(b)
        return {
            "rf_distance": len(sa ^ sb),
            "shared_splits": len(sa & sb),
            "splits_in_new_not_old": sorted([list(x) for x in (sa - sb)]),
            "splits_in_old_not_new": sorted([list(x) for x in (sb - sa)]),
            "identical_topology": sa == sb,
        }

    mfp_rf = rf_between(mfp_splits, old_splits)

    # --------------------------------------------------- ASR (MFP model)
    labeled_nwk = mfp_dir / "labeled_T1.nwk"
    labeled_nwk.write_text(LABELED_T1 + "\n", encoding="utf-8")
    mfp_asr_dir = OUT / "iqtree" / "mfp_asr"
    mfp_asr_dir.mkdir(exist_ok=True)
    run_cmd([str(IQTREE), "-s", str(aligned_fa), "-te", str(labeled_nwk), "-m", mfp_best_model,
             "--ancestral", "-seed", str(SEED), "-pre", "wp4_1_mfp_asr"],
            cwd=mfp_asr_dir, log=mfp_asr_dir / "run.log")
    mfp_state = parse_state(mfp_asr_dir / "wp4_1_mfp_asr.state")

    # ----------------------------------------------------------- LG+G4 run
    lg_dir = OUT / "iqtree" / "lg_g4"
    lg_dir.mkdir(exist_ok=True)
    run_cmd([str(IQTREE), "-s", str(aligned_fa), "-m", "LG+G4", "-B", "1000",
             "-seed", str(SEED), "-pre", "wp4_1_lg_g4"],
            cwd=lg_dir, log=lg_dir / "run.log")
    lg_rep = parse_iqtree_report(lg_dir / "wp4_1_lg_g4.iqtree")
    lg_splits = splits_from_tree(lg_dir / "wp4_1_lg_g4.treefile")
    lg_rf = rf_between(lg_splits, old_splits)

    lg_asr_dir = OUT / "iqtree" / "lg_g4_asr"
    lg_asr_dir.mkdir(exist_ok=True)
    run_cmd([str(IQTREE), "-s", str(aligned_fa), "-te", str(labeled_nwk), "-m", "LG+G4",
             "--ancestral", "-seed", str(SEED), "-pre", "wp4_1_lg_g4_asr"],
            cwd=lg_asr_dir, log=lg_asr_dir / "run.log")
    lg_state = parse_state(lg_asr_dir / "wp4_1_lg_g4_asr.state")

    # ------------------------------------------------------- topology eval
    topo_runs = {}
    for model_label, model_name in [("mfp_model", mfp_best_model), ("lg_g4", "LG+G4")]:
        tdir = OUT / "iqtree" / "topo_eval" / model_label
        tdir.mkdir(parents=True, exist_ok=True)
        rows = []
        for tname, tnwk in TOPOS.items():
            tfile = tdir / (tname.split("_")[0] + ".nwk")
            spec_iface = tnwk.replace("BDBV", "BDBV|VP24|251aa").replace("TAFV", "TAFV|VP24|251aa") \
                              .replace("EBOV", "EBOV|VP24|251aa").replace("SUDV", "SUDV|VP24|251aa") \
                              .replace("RESTV", "RESTV|VP24|251aa").replace("BOMV", "BOMV|VP24|251aa")
            tfile.write_text(spec_iface + "\n", encoding="utf-8")
            pref = "topo_" + tname.split("_")[0] + "_" + model_label
            run_cmd([str(IQTREE), "-s", str(aligned_fa), "-te", str(tfile), "-m", model_name,
                     "-seed", str(SEED), "-pre", pref], cwd=tdir, log=tdir / (pref + ".run.log"))
            rep = parse_iqtree_report(tdir / (pref + ".iqtree"))
            rows.append({"topology": tname, "loglik": rep["loglik"]})
        ll0 = max(r["loglik"] for r in rows)
        for rr in rows:
            rr["delta_ll_vs_best"] = round(rr["loglik"] - ll0, 4)
            rr["delta_aic_vs_best"] = round(2.0 * (ll0 - rr["loglik"]), 2)
        topo_runs[model_label] = {"model": model_name, "rows": rows}

    # ------------------------------------------------------ assemble results
    asr_new = {}
    for tag, state in [("mfp_model", mfp_state), ("lg_g4", lg_state)]:
        asr_new[tag] = {
            node: {site: state[(node, site)] for site in FOCAL if (node, site) in state}
            for node in ASR_NODES
        }

    summary["iqtree"] = {
        "version": "2.4.0",
        "mfp": {
            "model": mfp_best_model,
            "loglik": mfp_rep["loglik"],
            "n_taxa": mfp_rep["n_taxa"],
            "n_sites": mfp_rep["n_sites"],
            "ufboot_splits": {",".join(k): v for k, v in mfp_splits.items()},
            "rf_vs_old_wp4_1_T1": mfp_rf,
            "treefile": str(mfp_dir / "wp4_1_mfp.treefile"),
            "tree_newick": (mfp_dir / "wp4_1_mfp.treefile").read_text(encoding="utf-8").strip(),
        },
        "lg_g4": {
            "model": "LG+G4",
            "loglik": lg_rep["loglik"],
            "ufboot_splits": {",".join(k): v for k, v in lg_splits.items()},
            "rf_vs_old_wp4_1_T1": lg_rf,
            "treefile": str(lg_dir / "wp4_1_lg_g4.treefile"),
            "tree_newick": (lg_dir / "wp4_1_lg_g4.treefile").read_text(encoding="utf-8").strip(),
        },
        "topology_eval": topo_runs,
    }
    summary["asr_new"] = asr_new
    summary["asr_old"] = {n: old_asr_map.get(n, {}) for n in ASR_NODES}

    # focal-site comparison table
    rows = []
    for tag in ["mfp_model", "lg_g4"]:
        for node in ASR_NODES:
            for site in FOCAL:
                nv = asr_new[tag].get(node, {}).get(site, {})
                ov = old_asr_map.get(node, {}).get(site, {})
                rows.append({
                    "model_tag": tag,
                    "node": node,
                    "site_1based": site,
                    "old_MAP": ov.get("MAP"), "old_P": ov.get("P"),
                    "new_MAP": nv.get("MAP"), "new_P": nv.get("P"),
                    "map_agree": (ov.get("MAP") == nv.get("MAP")) if (ov and nv) else None,
                    "old_top3": ov.get("top3"), "new_top3": nv.get("top3"),
                })
    cmp_df = pd.DataFrame(rows)
    cmp_df.to_csv(OUT / "asr_focal_comparison.tsv", sep="\t", index=False)

    # two-step check flags
    def asr_check(tag: str) -> dict:
        d = asr_new[tag]
        chk = {}
        bt = d.get("N_BT", {})
        bte = d.get("N_BTE", {})
        chk["N_BT_135_Q"] = bt.get(135, {}).get("MAP") == "Q" and bt.get(135, {}).get("P", 0) > 0.95
        chk["N_BT_141_A"] = bt.get(141, {}).get("MAP") == "A" and bt.get(141, {}).get("P", 0) > 0.95
        chk["N_BTE_83_P"] = bte.get(83, {}).get("MAP") == "P"
        chk["N_BTE_135_N"] = bte.get(135, {}).get("MAP") == "N"
        chk["N_BTE_141_V"] = bte.get(141, {}).get("MAP") == "V"
        chk["N_BT_83_P"] = bt.get(83, {}).get("MAP") == "P"
        chk["N_BT_140_Q"] = bt.get(140, {}).get("MAP") == "Q"
        chk["N_BT_184_K"] = bt.get(184, {}).get("MAP") == "K"
        return chk

    summary["asr_two_step_flags"] = {
        "mfp_model": asr_check("mfp_model"),
        "lg_g4": asr_check("lg_g4"),
    }

    (OUT / "wp4_1_rerun_results.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print("MAFFT:", json.dumps(mafft_summary, ensure_ascii=False))
    print("MFP model:", mfp_best_model, "loglik:", mfp_rep["loglik"], "RF:", mfp_rf)
    print("LG+G4 loglik:", lg_rep["loglik"], "RF:", lg_rf)
    print("MFM splits:", mfp_splits)
    print("LG  splits:", lg_splits)
    print("ASR (MFP) focal:")
    for node in ASR_NODES:
        print(" ", node, {s: f"{asr_new['mfp_model'][node][s]['MAP']}:{asr_new['mfp_model'][node][s]['P']:.3f}" for s in FOCAL})
    print("ASR (LG+G4) focal:")
    for node in ASR_NODES:
        print(" ", node, {s: f"{asr_new['lg_g4'][node][s]['MAP']}:{asr_new['lg_g4'][node][s]['P']:.3f}" for s in FOCAL})
    print("old ASR focal:")
    for node in ASR_NODES:
        print(" ", node, {s: f"{old_asr_map[node][s]['MAP']}:{old_asr_map[node][s]['P']:.3f}" for s in FOCAL})
    for ml, tv in topo_runs.items():
        print("topology eval", ml, tv["model"], [(r["topology"].split("_")[0], r["delta_aic_vs_best"]) for r in tv["rows"]])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
