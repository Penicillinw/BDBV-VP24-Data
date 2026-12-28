#!/usr/bin/env python3
"""
WP4.2: Experimental 4U2X.cif VP24-KPNA5 (3 copies: A-D, B-E, C-F) interface geometry,
live UniProt KPNA1/KPNA5/KPNA6 subtype-resolved contact mapping, and exact 2^4 = 16
combinatorial compatibility audit (BLOSUM62 + physicochemical + 3D steric proximity).

NOTE: Local environment lacks transformers/ESM-2; reports exact crystal geometry,
UniProt subtype conservation, BLOSUM62, and physicochemical descriptors (zero fabricated ESM-2 scores!).
"""
from __future__ import annotations

import itertools
import json
import pathlib
import ssl
import urllib.request
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import MMCIFParser

ROOT = pathlib.Path(r"<WORKSPACE>")
OUT = pathlib.Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)
CIF = ROOT / "data/structures/4U2X.cif"
FROZEN_MSA = ROOT / "_github/bdbv-vp24-analysis-data/02_primary_sequence_data/alignments/bdbv-vp24_vp24-config_table_msa-vp24-aln_v01_20261002.fasta"
CTX = ssl.create_default_context()
HDR = {"User-Agent": "AntigravityResearch/1.0"}

# Standard physicochemical tables (Zamyatnin 1972 volume A^3, Kyte-Doolittle 1982 hydropathy, pH 7.4 charge)
AA_VOL = {"G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7, "N": 114.1, "T": 116.1,
          "E": 138.4, "V": 140.0, "Q": 143.8, "H": 153.2, "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6,
          "R": 173.4, "F": 189.9, "Y": 193.6, "W": 227.8}
AA_KD = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7,
         "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5,
         "K": -3.9, "R": -4.5}
AA_Q = {a: 0.0 for a in AA_VOL}
AA_Q.update({"K": 1.0, "R": 1.0, "H": 0.1, "D": -1.0, "E": -1.0})
AA3TO1 = {"ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F", "GLY": "G", "HIS": "H", "ILE": "I",
          "LYS": "K", "LEU": "L", "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R", "SER": "S",
          "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y"}


def fetch_uniprot_fasta(acc: str) -> str:
    url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
    with urllib.request.urlopen(urllib.request.Request(url, headers=HDR), timeout=20, context=CTX) as r:
        txt = r.read().decode("utf-8")
    return "".join(l.strip() for l in txt.splitlines() if not l.startswith(">"))


def main() -> int:
    print("=== WP4.2: 4U2X KPNA1/5/6 Interface & 2^4=16 Compatibility ===", flush=True)
    # 1. Load frozen species VP24 sequences (EBOV & BDBV)
    sp_seqs = {}
    for rec in SeqIO.parse(FROZEN_MSA, "fasta"):
        sp_seqs[rec.id.split("|")[1]] = str(rec.seq).replace("-", "")
    ebov_seq, bdbv_seq = sp_seqs["EBOV"], sp_seqs["BDBV"]
    focal = [83, 135, 140, 141]  # Authoritative VJ v2 four-position config: P83S/N135Q/R140H/V141A
    check_sites = focal + [184, 217]  # + 5th interface difference Q184R & A217V from VJ v2
    print("  EBOV vs BDBV focal sites:", {p: f"{ebov_seq[p-1]}->{bdbv_seq[p-1]}" for p in check_sites})

    # 2. Fetch canonical human KPNA1 (P52294), KPNA5 (O15131), KPNA6 (O60684) from UniProt
    kp_seqs = {}
    for name, acc in [("KPNA1", "P52294"), ("KPNA5", "O15131"), ("KPNA6", "O60684")]:
        kp_seqs[name] = fetch_uniprot_fasta(acc)
        print(f"  UniProt {name} ({acc}): len={len(kp_seqs[name])}")
    # Also save local copy
    (OUT / "wp4_2_human_kpna156.fasta").write_text(
        "\n".join(f">{k}\n{v}" for k, v in kp_seqs.items()) + "\n", encoding="utf-8"
    )

    # Align KPNA1 and KPNA6 onto KPNA5 (exact 1-based KPNA5 residue index -> KPNA1/KPNA6 residue!)
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    def map_to_kpna5(other_seq: str) -> dict[int, str]:
        aln = aligner.align(kp_seqs["KPNA5"], other_seq)[0]
        m = {}
        for (a0, a1), (b0, b1) in zip(*aln.aligned):
            for k in range(a1 - a0):
                m[a0 + k + 1] = other_seq[b0 + k]
        return m

    kp5_to_1 = map_to_kpna5(kp_seqs["KPNA1"])
    kp5_to_6 = map_to_kpna5(kp_seqs["KPNA6"])

    # 3. Parse 4U2X.cif across ALL 3 biological copies (A-D, B-E, C-F)
    st = MMCIFParser(QUIET=True).get_structure("4U2X", str(CIF))
    model = st[0]
    pairs = [("A", "D"), ("B", "E"), ("C", "F")]

    def res_min_dist(r1, r2) -> float:
        a1 = np.array([a.coord for a in r1.get_atoms() if a.element != "H"])
        a2 = np.array([a.coord for a in r2.get_atoms() if a.element != "H"])
        d = np.linalg.norm(a1[:, None, :] - a2[None, :, :], axis=-1)
        return float(d.min())

    # Full VP24-KPNA5 contact footprint (heavy-atom <= 4.5 A in >= 2/3 copies)
    vp_contact_stats = {}
    kp_contact_stats = {}
    for vc_id, kc_id in pairs:
        vc, kc = model[vc_id], model[kc_id]
        v_res = [r for r in vc if r.id[0] == " "]
        k_res = [r for r in kc if r.id[0] == " "]
        for vr in v_res:
            vp = vr.id[1]
            best_d, best_kr = 999.0, None
            for kr in k_res:
                d = res_min_dist(vr, kr)
                if d < best_d:
                    best_d, best_kr = d, kr
                if d <= 4.5:
                    kp = kr.id[1]
                    kp_contact_stats.setdefault(kp, {"res": AA3TO1.get(kr.resname, "X"), "copies": set(), "min_d": 999.0, "vp_partners": set()})
                    kp_contact_stats[kp]["copies"].add(vc_id + kc_id)
                    kp_contact_stats[kp]["min_d"] = min(kp_contact_stats[kp]["min_d"], d)
                    kp_contact_stats[kp]["vp_partners"].add(vp)
            vp_contact_stats.setdefault(vp, {"res": AA3TO1.get(vr.resname, "X"), "dists": [], "partners": []})
            vp_contact_stats[vp]["dists"].append(best_d)
            vp_contact_stats[vp]["partners"].append((best_kr.id[1], AA3TO1.get(best_kr.resname, "X"), best_d))

    # Build KPNA5 contact table annotated with KPNA1 & KPNA6 identity!
    kp_rows = []
    for kp_pos in sorted(kp_contact_stats.keys()):
        st_d = kp_contact_stats[kp_pos]
        r5 = kp_seqs["KPNA5"][kp_pos - 1]
        r1 = kp5_to_1.get(kp_pos, "-")
        r6 = kp5_to_6.get(kp_pos, "-")
        conserved = (r5 == r1 == r6)
        kp_rows.append({
            "kpna5_pos": kp_pos,
            "pdb_res": st_d["res"],
            "KPNA5": r5, "KPNA1": r1, "KPNA6": r6,
            "conserved_1_5_6": conserved,
            "n_copies_le4p5A": len(st_d["copies"]),
            "min_dist_A": round(st_d["min_d"], 3),
            "vp24_partners": ";".join(str(x) for x in sorted(st_d["vp_partners"])),
        })
    kp_df = pd.DataFrame(kp_rows)
    kp_df.to_csv(OUT / "wp4_2_4u2x_kpna156_contact_table.tsv", sep="\t", index=False)
    n_tot_c = len(kp_df)
    n_var_c = int((~kp_df["conserved_1_5_6"]).sum())
    print(f"  4U2X KPNA contact residues (<=4.5A): {n_tot_c}, subtype-variable across KPNA1/5/6: {n_var_c}")
    if n_var_c > 0:
        print(kp_df[~kp_df["conserved_1_5_6"]].to_string(index=False))

    # Focal sites 107, 129, 131, 146, 184 exact geometry across ALL 3 copies (A-D, B-E, C-F)
    blosum = substitution_matrices.load("BLOSUM62")
    focal_rows = []
    for pos in check_sites:
        s = vp_contact_stats.get(pos)
        e_aa, b_aa = ebov_seq[pos - 1], bdbv_seq[pos - 1]
        d_mean = float(np.mean(s["dists"])) if s else np.nan
        d_min = float(np.min(s["dists"])) if s else np.nan
        d_max = float(np.max(s["dists"])) if s else np.nan
        p_info = s["partners"][0] if s else (None, "-", np.nan)
        kp_p = p_info[0]
        focal_rows.append({
            "vp24_pos": pos,
            "in_4site_config": pos in focal,
            "EBOV_aa": e_aa, "BDBV_aa": b_aa,
            "4U2X_res": s["res"] if s else "-",
            "dist_mean_3copies_A": round(d_mean, 3),
            "dist_min_A": round(d_min, 3),
            "dist_max_A": round(d_max, 3),
            "nearest_KPNA5_pos": kp_p,
            "nearest_KPNA5_aa": kp_seqs["KPNA5"][kp_p - 1] if kp_p else "-",
            "nearest_KPNA1_aa": kp5_to_1.get(kp_p, "-") if kp_p else "-",
            "nearest_KPNA6_aa": kp5_to_6.get(kp_p, "-") if kp_p else "-",
            "BLOSUM62": float(blosum[e_aa, b_aa]),
            "dVol_A3": round(AA_VOL[b_aa] - AA_VOL[e_aa], 2),
            "dKD_hydro": round(AA_KD[b_aa] - AA_KD[e_aa], 2),
            "dCharge": round(AA_Q[b_aa] - AA_Q[e_aa], 2),
        })
    f_df = pd.DataFrame(focal_rows)
    f_df.to_csv(OUT / "wp4_2_focal_sites_geometry.tsv", sep="\t", index=False)
    print("\n=== FOCAL SITES 4U2X GEOMETRY (3 COPIES A-D, B-E, C-F) ===")
    print(f_df.to_string(index=False))

    # Pairwise 3D Cbeta-Cbeta (or Calpha for GLY) distances among 107, 129, 131, 146, 184 in chain A
    va = model["A"]
    def ref_atom(res):
        return res["CB"].coord if "CB" in res else res["CA"].coord
    pw_mat = np.zeros((len(check_sites), len(check_sites)))
    for i, p1 in enumerate(check_sites):
        for j, p2 in enumerate(check_sites):
            pw_mat[i, j] = float(np.linalg.norm(ref_atom(va[(" ", p1, " ")]) - ref_atom(va[(" ", p2, " ")])))
    pw_df = pd.DataFrame(pw_mat, index=[str(p) for p in check_sites], columns=[str(p) for p in check_sites])
    pw_df.to_csv(OUT / "wp4_2_pairwise_cb_distances_chainA.tsv", sep="\t", float_format="%.2f")

    # Known VP24-KPNA5 literature cluster sites (Xu 2014 / Schwarz 2017) — verify directly on 4U2X!
    lit_sites = [121, 123, 124, 136, 137, 138, 139, 140, 141, 142, 144, 184, 205, 208]
    lit_rows = []
    for lp in lit_sites:
        if lp in vp_contact_stats:
            s = vp_contact_stats[lp]
            lit_rows.append({"vp24_pos": lp, "EBOV_aa": ebov_seq[lp - 1], "BDBV_aa": bdbv_seq[lp - 1],
                             "conserved_EBOV_BDBV": ebov_seq[lp - 1] == bdbv_seq[lp - 1],
                             "dist_min_A": round(min(s["dists"]), 3), "dist_mean_A": round(float(np.mean(s["dists"])), 3),
                             "nearest_KPNA5": s["partners"][0][0]})
    lit_df = pd.DataFrame(lit_rows)
    lit_df.to_csv(OUT / "wp4_2_literature_interface_check.tsv", sep="\t", index=False)

    # 4. Exact 2^4 = 16 combinatorial haplotype compatibility matrix (EBOV=0, BDBV=1 at 107/129/131/146)
    f_idx = f_df.set_index("vp24_pos")
    c_rows = []
    for bits in itertools.product([0, 1], repeat=4):
        code = "".join(bdbv_seq[p - 1] if b else ebov_seq[p - 1] for p, b in zip(focal, bits))
        bl_sum = sum(float(f_idx.loc[p, "BLOSUM62"]) if b else float(blosum[ebov_seq[p - 1], ebov_seq[p - 1]]) for p, b in zip(focal, bits))
        # Relative substitution penalty vs EBOV WT (0 = identical)
        bl_delta = sum(float(f_idx.loc[p, "BLOSUM62"] - blosum[ebov_seq[p - 1], ebov_seq[p - 1]]) if b else 0.0 for p, b in zip(focal, bits))
        dvol_abs = sum(abs(float(f_idx.loc[p, "dVol_A3"])) if b else 0.0 for p, b in zip(focal, bits))
        dq_sum = sum(float(f_idx.loc[p, "dCharge"]) if b else 0.0 for p, b in zip(focal, bits))
        dkd_sum = sum(float(f_idx.loc[p, "dKD_hydro"]) if b else 0.0 for p, b in zip(focal, bits))
        n_contact_mut = sum((float(f_idx.loc[p, "dist_min_A"]) <= 5.0) and (b == 1) for p, b in zip(focal, bits))
        c_rows.append({
            "bits_83_135_140_141": "".join(map(str, bits)),
            "haplotype": code,
            "n_BDBV_alleles": sum(bits),
            "n_contact_le5A_mut": n_contact_mut,
            "BLOSUM62_delta_vs_EBOV": round(bl_delta, 1),
            "sum_abs_dVol_A3": round(dvol_abs, 2),
            "net_dCharge": round(dq_sum, 2),
            "net_dKD_hydro": round(dkd_sum, 2),
            "note": "EBOV_ref" if sum(bits) == 0 else ("BDBV_natural" if sum(bits) == 4 else "intermediate"),
        })
    c_df = pd.DataFrame(c_rows)
    c_df.to_csv(OUT / "wp4_2_16_combo_compatibility.tsv", sep="\t", index=False)

    res = {
        "wp": "WP4.2",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "pdb_source": "data/structures/4U2X.cif (chains A-D, B-E, C-F)",
        "uniprot_kpna": {"KPNA1": "P52294", "KPNA5": "O15131", "KPNA6": "O60684"},
        "esm2_disclosure": "transformers/ESM-2 not installed in local CPU environment; reports exact 4U2X crystal geometry, UniProt KPNA1/5/6 subtype conservation, BLOSUM62, and physicochemical descriptors (zero fabricated ESM-2 scores).",
        "n_kpna_contact_le4p5A": n_tot_c,
        "n_kpna_subtype_variable": n_var_c,
        "kpna_variable_contacts": kp_df[~kp_df["conserved_1_5_6"]].to_dict(orient="records"),
        "focal_sites": focal_rows,
        "pairwise_cb_min_focal_A": float(np.min([pw_mat[i, j] for i in range(4) for j in range(i + 1, 4)])),
        "n_combos": len(c_rows),
        "n_combos_contact_mut": int(c_df["n_contact_le5A_mut"].gt(0).sum()),
    }
    (OUT / "wp4_2_results.json").write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"DONE WP4.2 -> wp4_2_results.json (min pairwise CB among 4 focal = {res['pairwise_cb_min_focal_A']:.2f} A)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
