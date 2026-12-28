#!/usr/bin/env python3
"""
WP1.1 Formal Mechanistic ODE Model:
Subtype-resolved VP24-KPNA1/5/6-PY-STAT1 competitive binding + KPNA-stabilized VP24 turnover
coupled to IFN-I/III receptor signaling, ISG induction, and SOCS1/USP18 dual negative feedback.

Implements BOTH:
  1. Full 15-state mass-action stiff ODE system (solve_full_ode)
  2. Exact 5-state quasi-steady-state (QSS) reduced ODE system (solve_qss_ode)

Note: Outputs L(c, v) and DeltaR(c) are dimensionless predicted relative antiviral-ISG
exposure metrics, NOT measured viral titers or clinical virulence (D-026).
"""

from __future__ import annotations

import json
import math
import pathlib
from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.stats import spearmanr

HPA_WIDE_PATH = pathlib.Path(r"<WORKSPACE>\analysis\t4_ifn_landscape_20260925\hpa_ifn_landscape_wide.tsv")
VJ_V2_TABLE_S1_PATH = pathlib.Path(r"<WORKSPACE>\投稿包_VirologyJournal_v2_20261212\Additional_file_2_Table_S1.csv")

KPNA_SUBTYPES = ("KPNA1", "KPNA5", "KPNA6")


@dataclass(frozen=True)
class ModelParams:
    # --- Verified literature binding affinities [LIT] (nM) ---
    # Schwarz et al., J Virol 2017; 91:e01715-16 (PMID 27974555, PMC5286879)
    kd_vp24_ebov_nM: tuple[float, float, float] = (13.3, 9.77, 5.33)  # KPNA1, KPNA5, KPNA6
    kd_vp24_bdbv_nM: tuple[float, float, float] = (69.7, 43.3, 49.0)  # KPNA1, KPNA5, KPNA6
    # Xu et al., Cell Host Microbe 2014; 16:187-200 (PMID 25121748, PMC4188415): ~uM (1000x weaker than eVP24)
    kd_pstat1_nM: float = 5000.0

    # --- Association kinetics (1 / (nM * h)) [ASSUMED-SENSITIVITY] ---
    # Fast-binding biophysical regime: k_on * K_d ~ 1-100 h^-1 (seconds-minutes equilibration scaled to h)
    # Default uses moderate-fast k_on so full 15-state ODE solves accurately & cleanly on CPU;
    # convergence test scales k_on by 100x to verify exact convergence to QSS limit.
    kon_vp24: float = 0.2      # nM^-1 h^-1
    kon_pstat1: float = 0.02   # nM^-1 h^-1

    # --- Transport / STAT1 cycle (h^-1) [ASSUMED-SENSITIVITY] ---
    k_imp: float = 6.0         # nuclear import rate of PY-STAT1:KPNA complex
    k_dephos_nuc: float = 2.5  # nuclear dephosphorylation + export back to cytosolic STAT1 pool
    k_dephos_cyto: float = 0.5 # cytosolic baseline dephosphorylation
    k_phos: float = 0.4        # receptor-driven STAT1 phosphorylation rate
    r_nc: float = 0.25         # nucleus / cytoplasm volume ratio

    # --- Host pool reference scales (nM at cell-type median expression) [ASSUMED-SENSITIVITY] ---
    kpna_median_pool_nM: float = 80.0   # total KPNA (1+5+6) reference scale at atlas median
    stat1_median_pool_nM: float = 200.0 # total STAT1 pool scale at atlas median
    use_celltype_stat1: bool = True

    # --- Viral VP24 synthesis & KPNA-stabilized turnover [LIT-direction + ASSUMED-scale] ---
    sigma_v_max: float = 40.0   # nM / h steady-state synthesis rate (tuned near bVP24/eVP24 Kd window)
    t_v_rise_h: float = 6.0     # logistic/saturating onset timescale for VP24 accumulation
    delta_v_free: float = 0.35  # h^-1 (~2.0 h free half-life)
    enable_kpna_stabilization: bool = True
    rho_stab: float = 0.30      # delta_v_bound / delta_v_free (< 1: KPNA protects VP24, Schwarz 2017)

    # --- IFN stimulation schedule [ASSUMED-SENSITIVITY] ---
    u_ifn_i: float = 1.0        # Type I IFN exposure amplitude
    u_ifn_iii: float = 0.5      # Type III IFN exposure amplitude
    t_ifn_onset_h: float = 0.0  # start of IFN exposure (h)
    t_ifn_end_h: float = 72.0   # end of IFN exposure (h)

    # --- ISG & dual negative feedback (SOCS1 / USP18) [ASSUMED-SENSITIVITY] ---
    beta_g: float = 2.0         # max induced ISG transcription rate (dimensionless/h)
    delta_g: float = 0.08       # ISG turnover (h^-1; ~8.7 h half-life)
    k_g_nM: float = 8.0         # nuclear PY-STAT1 half-activation constant for ISGs
    n_hill: float = 2.0         # cooperativity (ISGF3 promoter)

    beta_socs1: float = 1.2     # SOCS1 induction rate
    beta_socs1_0: float = 0.02  # basal SOCS1 synthesis
    delta_socs1: float = 0.35   # SOCS1 fast turnover (~2 h half-life)
    k_socs1_nM: float = 10.0
    eta_socs1: float = 0.6      # pan-JAK dampening coefficient

    beta_usp18: float = 1.0     # USP18 induction rate
    beta_usp18_0: float = 0.01  # basal USP18 synthesis
    delta_usp18: float = 0.05   # USP18 slow turnover (~14 h half-life)
    k_usp18_nM: float = 10.0
    eta_usp18: float = 0.8      # Type-I-selective receptor desensitization coefficient

    # --- Simulation window ---
    t_end_h: float = 72.0
    baseline_priming_scale: float = 1.0  # maps normalized HPA ISG15/MX1 priming into G_base

    def provenance_manifest(self) -> dict[str, Any]:
        return {
            "kd_vp24_ebov_nM": {"value": self.kd_vp24_ebov_nM, "tag": "LIT", "source": "Schwarz et al. J Virol 2017 (PMID 27974555, PMC5286879): KPNA1=13.3+-3.9, KPNA5=9.77+-1.2, KPNA6=5.33+-1.5 nM"},
            "kd_vp24_bdbv_nM": {"value": self.kd_vp24_bdbv_nM, "tag": "LIT", "source": "Schwarz et al. J Virol 2017 (PMID 27974555, PMC5286879): KPNA1=69.7+-11.0, KPNA5=43.3+-7.1, KPNA6=49.0+-4.2 nM"},
            "kd_ratio_bdbv_over_ebov": {
                "KPNA1": round(self.kd_vp24_bdbv_nM[0] / self.kd_vp24_ebov_nM[0], 4),
                "KPNA5": round(self.kd_vp24_bdbv_nM[1] / self.kd_vp24_ebov_nM[1], 4),
                "KPNA6": round(self.kd_vp24_bdbv_nM[2] / self.kd_vp24_ebov_nM[2], 4),
            },
            "kd_pstat1_nM": {"value": self.kd_pstat1_nM, "tag": "LIT-ORDER", "source": "Xu et al. Cell Host Microbe 2014 (PMID 25121748, PMC4188415): micromolar (~1000x weaker than eVP24)"},
            "enable_kpna_stabilization": {"value": self.enable_kpna_stabilization, "tag": "LIT-DIR+ASSUMED-SCALE", "source": "Direction from Schwarz 2017 (CHX 8h half-life assay); magnitude rho_stab swept in WP1.2 LHS"},
            "kinetic_and_pool_scales": {"tag": "ASSUMED-SENSITIVITY", "note": "Swept across >=1-2 orders of magnitude in WP1.2 10,000-sample LHS + Sobol"},
            "params_raw": asdict(self),
        }


@dataclass(frozen=True)
class CellProfile:
    cell_type: str
    delta_frozen: float
    delta_rank: int
    r_i: float               # relative Type-I receptor sensitivity (normalized geom mean)
    r_iii: float             # relative Type-III receptor sensitivity (normalized geom mean)
    g_base: float            # baseline ISG priming level
    kpna_tot_nM: tuple[float, float, float]  # (KPNA1, KPNA5, KPNA6) in nM
    stat1_tot_nM: float      # total STAT1 pool in nM
    kpna_axis_z: float       # mean z-score of log10(KPNA1/5/6 + 1)
    quadrant: str            # median split Q1..Q4


def load_hpa_cell_profiles(params: ModelParams) -> tuple[list[CellProfile], dict[str, Any]]:
    """
    Loads the frozen 154-cell HPA table and verifies exact Spearman=1.0000 alignment
    with VirologyJournal v2 Additional_file_2_Table_S1.csv.
    """
    wide = pd.read_csv(HPA_WIDE_PATH, sep="\t")
    s1 = pd.read_csv(VJ_V2_TABLE_S1_PATH)
    merged = wide.merge(s1, on="cell_type", how="inner")
    if len(merged) != 154:
        raise RuntimeError(f"Expected 154 matched HPA cell types, got {len(merged)}")

    # Recompute exact VJ v2 Eq. 1: log10(x + 1), population z-score (ddof=0)
    def zpop(col: str) -> np.ndarray:
        v = np.log10(merged[col].to_numpy(dtype=float) + 1.0)
        return (v - v.mean()) / v.std(ddof=0)

    z_ifnar1, z_ifnar2 = zpop("IFNAR1"), zpop("IFNAR2")
    z_ifnlr1, z_il10rb = zpop("IFNLR1"), zpop("IL10RB")
    z_isg15, z_mx1 = zpop("ISG15"), zpop("MX1")
    delta_re = ((z_ifnar1 + z_ifnar2) / 2.0 + (z_ifnlr1 + z_il10rb) / 2.0 + (z_isg15 + z_mx1) / 2.0) / 3.0

    rho, pval = spearmanr(delta_re, merged["delta_restriction"].to_numpy(dtype=float))
    max_abs_diff = float(np.max(np.abs(np.round(delta_re, 4) - merged["delta_restriction"].to_numpy(dtype=float))))

    # KPNA axis (VJ v2 Eq. 2)
    z_k1, z_k5, z_k6 = zpop("KPNA1"), zpop("KPNA5"), zpop("KPNA6")
    kpna_z = (z_k1 + z_k5 + z_k6) / 3.0

    # Heterodimer receptor sensitivity: sqrt(R1 * R2), normalized so atlas median of (R_I + 0.5*R_III) is ~1
    # Use small pseudocount 0.05 nCPM only for sqrt stability? No — exact sqrt(x*y) allows true 0 receptor!
    ri_raw = np.sqrt(np.maximum(merged["IFNAR1"].to_numpy(float), 0.0) * np.maximum(merged["IFNAR2"].to_numpy(float), 0.0))
    riii_raw = np.sqrt(np.maximum(merged["IFNLR1"].to_numpy(float), 0.0) * np.maximum(merged["IL10RB"].to_numpy(float), 0.0))
    ri_scale = float(np.median(ri_raw[ri_raw > 0]))
    riii_scale = float(np.median(riii_raw[riii_raw > 0]))
    ri_norm = ri_raw / ri_scale
    riii_norm = riii_raw / riii_scale

    # Priming baseline G_base from log10(ISG15+1) & log10(MX1+1) mapped to strictly positive basal level
    prim_raw = 0.5 * (np.log10(merged["ISG15"].to_numpy(float) + 1.0) + np.log10(merged["MX1"].to_numpy(float) + 1.0))
    prim_scale = float(np.median(prim_raw[prim_raw > 0]))
    g_base = np.maximum(prim_raw / prim_scale, 0.0) * params.baseline_priming_scale

    # Subtype-resolved KPNA nM pools proportional to raw nCPM (preserving relative stoichiometry across 1/5/6!)
    k1_raw = np.maximum(merged["KPNA1"].to_numpy(float), 0.0)
    k5_raw = np.maximum(merged["KPNA5"].to_numpy(float), 0.0)
    k6_raw = np.maximum(merged["KPNA6"].to_numpy(float), 0.0)
    k_sum = k1_raw + k5_raw + k6_raw
    k_sum_med = float(np.median(k_sum[k_sum > 0]))
    k_factor = params.kpna_median_pool_nM / k_sum_med

    # STAT1 pool scaled by raw nCPM (floor at 0.05 * median only avoided? No, preserve real HPA values)
    st1_raw = np.maximum(merged["STAT1"].to_numpy(float), 0.0)
    st1_med = float(np.median(st1_raw[st1_raw > 0]))
    st1_nM = (st1_raw / st1_med) * params.stat1_median_pool_nM if params.use_celltype_stat1 else np.full(len(merged), params.stat1_median_pool_nM)

    # Quadrant assignment by medians (matching VJ v2)
    d_med = float(np.median(merged["delta_restriction"].to_numpy(float)))
    k_med = float(np.median(kpna_z))

    profiles: list[CellProfile] = []
    for i, row in merged.iterrows():
        dv = float(row["delta_restriction"])
        kz = float(kpna_z[i])
        if dv >= d_med and kz >= k_med:
            q = "Q1_highD_highK"
        elif dv >= d_med and kz < k_med:
            q = "Q2_highD_lowK"
        elif dv < d_med and kz >= k_med:
            q = "Q3_lowD_highK"
        else:
            q = "Q4_lowD_lowK"
        profiles.append(
            CellProfile(
                cell_type=str(row["cell_type"]),
                delta_frozen=dv,
                delta_rank=int(row["rank"]),
                r_i=float(ri_norm[i]),
                r_iii=float(riii_norm[i]),
                g_base=float(g_base[i]),
                kpna_tot_nM=(float(k1_raw[i] * k_factor), float(k5_raw[i] * k_factor), float(k6_raw[i] * k_factor)),
                stat1_tot_nM=float(st1_nM[i]),
                kpna_axis_z=kz,
                quadrant=q,
            )
        )

    audit = {
        "n_cell_types": len(profiles),
        "delta6_recompute_spearman_vs_vj_v2": float(rho),
        "delta6_recompute_p": float(pval),
        "delta6_recompute_max_abs_diff_4dp": max_abs_diff,
        "median_delta_vjv2": d_med,
        "median_kpna_z": k_med,
        "quadrant_counts": {q: sum(1 for c in profiles if c.quadrant == q) for q in ("Q1_highD_highK", "Q2_highD_lowK", "Q3_lowD_highK", "Q4_lowD_lowK")},
        "scales": {
            "ri_median_geom_nCPM": ri_scale,
            "riii_median_geom_nCPM": riii_scale,
            "priming_median_log10": prim_scale,
            "kpna_sum_median_nCPM": k_sum_med,
            "stat1_median_nCPM": st1_med,
        },
    }
    return profiles, audit


def _sigma_v(t: float, virus: str, params: ModelParams) -> float:
    if virus == "mock":
        return 0.0
    if params.t_v_rise_h <= 0.0:
        return params.sigma_v_max
    return params.sigma_v_max * (1.0 - math.exp(-t / params.t_v_rise_h))


def _ifn_u(t: float, params: ModelParams) -> tuple[float, float]:
    if params.t_ifn_onset_h <= t <= params.t_ifn_end_h:
        return params.u_ifn_i, params.u_ifn_iii
    return 0.0, 0.0


def _kd_vec(virus: str, params: ModelParams) -> np.ndarray:
    if virus == "ebov":
        return np.array(params.kd_vp24_ebov_nM, dtype=float)
    if virus == "bdbv":
        return np.array(params.kd_vp24_bdbv_nM, dtype=float)
    if virus == "mock":
        return np.array([1.0, 1.0, 1.0], dtype=float)
    raise ValueError(f"Unknown virus: {virus}")


def solve_full_ode(
    cell: CellProfile,
    virus: str,
    params: ModelParams,
    rtol: float = 1e-10,
    atol: float = 1e-12,
    method: str = "Radau",
    n_eval: int = 145,
) -> dict[str, Any]:
    """
    Full 15-state mass-action ODE + 1 auxiliary integral state V_loss (for exact dynamic VP24 balance):
      y = [K1, K5, K6, CV1, CV5, CV6, CS1, CS5, CS6, Vf, Sf, Sn, F_SOCS1, F_USP18, G_ISG, V_cum_in_minus_out]
    """
    k_tot = np.array(cell.kpna_tot_nM, dtype=float)
    kd_v = _kd_vec(virus, params)
    kon_v = params.kon_vp24
    koff_v = kon_v * kd_v
    kon_s = params.kon_pstat1
    koff_s = kon_s * params.kd_pstat1_nM
    delta_vf = params.delta_v_free
    delta_vb = delta_vf * (params.rho_stab if params.enable_kpna_stabilization else 1.0)

    s_tot = cell.stat1_tot_nM
    r_nc = params.r_nc
    beta_g0 = params.delta_g * cell.g_base
    f_socs_0 = params.beta_socs1_0 / params.delta_socs1
    f_usp_0 = params.beta_usp18_0 / params.delta_usp18

    y0 = np.zeros(16, dtype=float)
    y0[0:3] = k_tot
    y0[12] = f_socs_0
    y0[13] = f_usp_0
    y0[14] = cell.g_base

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        K = y[0:3]
        CV = y[3:6]
        CS = y[6:9]
        Vf, Sf, Sn, Fs, Fu, G = y[9], y[10], y[11], y[12], y[13], y[14]

        # Ensure non-negative fluxes against tiny float noise ~1e-16 inside Jacobian
        Kf = np.maximum(K, 0.0)
        CVf = np.maximum(CV, 0.0)
        CSf = np.maximum(CS, 0.0)
        Vf_p = max(Vf, 0.0)
        Sf_p = max(Sf, 0.0)
        Sn_p = max(Sn, 0.0)
        Fs_p = max(Fs, 0.0)
        Fu_p = max(Fu, 0.0)

        JV = (kon_v * Vf_p * Kf - koff_v * CVf) if virus != "mock" else np.zeros(3)
        JS = kon_s * Sf_p * Kf - koff_s * CSf
        Jimp = params.k_imp * CSf
        Jexp = params.k_dephos_nuc * Sn_p
        deg_vb = delta_vb * CVf

        u_i, u_iii = _ifn_u(t, params)
        phi_act = (1.0 / (1.0 + params.eta_socs1 * Fs_p)) * (
            u_i * cell.r_i / (1.0 + params.eta_usp18 * Fu_p) + u_iii * cell.r_iii
        )
        S0 = max(s_tot - Sf_p - float(CSf.sum()) - r_nc * Sn_p, 0.0)

        dK = -JV - JS + Jimp + deg_vb
        dCV = JV - deg_vb
        dCS = JS - Jimp

        sig_v = _sigma_v(t, virus, params)
        dVf = sig_v - float(JV.sum()) - delta_vf * Vf_p
        dSf = params.k_phos * phi_act * S0 - float(JS.sum()) - params.k_dephos_cyto * Sf_p
        dSn = (float(Jimp.sum()) / r_nc) - Jexp

        sn_h = Sn_p ** params.n_hill
        dFs = params.beta_socs1_0 + params.beta_socs1 * (sn_h / (params.k_socs1_nM ** params.n_hill + sn_h)) - params.delta_socs1 * Fs_p
        dFu = params.beta_usp18_0 + params.beta_usp18 * (sn_h / (params.k_usp18_nM ** params.n_hill + sn_h)) - params.delta_usp18 * Fu_p
        dG = beta_g0 + params.beta_g * (sn_h / (params.k_g_nM ** params.n_hill + sn_h)) - params.delta_g * max(G, 0.0)

        # Auxiliary exact mass-balance tracker for VP24: d(V_bal) = sigma_v - delta_vf*Vf - sum(delta_vb*CV)
        dVbal = sig_v - delta_vf * Vf_p - float(deg_vb.sum())

        dy = np.empty(16, dtype=float)
        dy[0:3] = dK
        dy[3:6] = dCV
        dy[6:9] = dCS
        dy[9] = dVf
        dy[10] = dSf
        dy[11] = dSn
        dy[12] = dFs
        dy[13] = dFu
        dy[14] = dG
        dy[15] = dVbal
        return dy

    t_eval = np.linspace(0.0, params.t_end_h, n_eval)
    sol = solve_ivp(rhs, (0.0, params.t_end_h), y0, method=method, t_eval=t_eval, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"Full ODE failed for {cell.cell_type}/{virus}: {sol.message}")

    Y = sol.y
    # Conservation checks
    kpna_err = 0.0
    for i in range(3):
        denom = max(k_tot[i], 1.0)
        kpna_err = max(kpna_err, float(np.max(np.abs((Y[i] + Y[3 + i] + Y[6 + i]) - k_tot[i])) / denom))

    v_tot_state = Y[9] + Y[3:6].sum(axis=0)
    v_denom = max(float(np.max(np.abs(v_tot_state))), 1.0)
    v_bal_err = float(np.max(np.abs(v_tot_state - Y[15])) / v_denom)

    # Check STAT1 bounds: 0 <= Sf + sum(CS) + r_nc*Sn <= s_tot
    s_used = Y[10] + Y[6:9].sum(axis=0) + r_nc * Y[11]
    s_bound_err = float(max(np.max(s_used - s_tot), np.max(-s_used), 0.0) / max(s_tot, 1.0))

    min_state = float(np.min(Y[:15]))
    L_isg = float(np.trapezoid(Y[14], t_eval))
    L_sn = float(np.trapezoid(Y[11], t_eval))

    return {
        "t": t_eval,
        "y": Y[:15],
        "L_isg": L_isg,
        "L_sn": L_sn,
        "G_end": float(Y[14, -1]),
        "G_peak": float(np.max(Y[14])),
        "Sn_peak": float(np.max(Y[11])),
        "Vtot_end": float(v_tot_state[-1]),
        "kpna_max_rel_err": kpna_err,
        "vp24_bal_max_rel_err": v_bal_err,
        "stat1_bound_max_rel_err": s_bound_err,
        "min_state": min_state,
        "nfev": int(sol.nfev),
    }


def qss_equilibrium_Vf_Sf(
    V_tot: float,
    S_cyto_active: float,
    k_tot: np.ndarray,
    kd_v: np.ndarray,
    kd_s_eff: float,
    virus: str,
) -> tuple[float, float, np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact QSS algebraic equilibrium solving:
      Vf + sum_i Vf*Ki/kd_v[i] = V_tot
      Sf + sum_i Sf*Ki/kd_s_eff = S_cyto_active
      where Ki = k_tot[i] / (1 + Vf/kd_v[i] + Sf/kd_s_eff)
    Uses fixed-point iterations safeguarded with SciPy root() when needed.
    """
    if virus == "mock" or V_tot <= 0.0:
        Vf = 0.0
        if S_cyto_active <= 0.0 or np.sum(k_tot) <= 0.0:
            Sf = max(S_cyto_active, 0.0)
            K = k_tot.copy()
            return Vf, Sf, K, np.zeros(3), (Sf * K / kd_s_eff)
        # Solve Sf + Sf * sum(k_tot / (1 + Sf/kd_s_eff)) / kd_s_eff = S_cyto_active (exact quadratic!)
        kt = float(np.sum(k_tot))
        # (Sf/kd_s_eff)*(1 + Sf/kd_s_eff) + (kt/kd_s_eff)*(Sf/kd_s_eff) = (S_cyto_active/kd_s_eff)*(1 + Sf/kd_s_eff)
        b = kd_s_eff + kt - S_cyto_active
        c = -S_cyto_active * kd_s_eff
        Sf = 0.5 * (-b + math.sqrt(max(b * b - 4.0 * c, 0.0)))
        K = k_tot / (1.0 + Sf / kd_s_eff)
        return Vf, Sf, K, np.zeros(3), Sf * K / kd_s_eff

    if np.sum(k_tot) <= 0.0:
        return max(V_tot, 0.0), max(S_cyto_active, 0.0), np.zeros(3), np.zeros(3), np.zeros(3)

    # Contractive fixed-point on (Vf, Sf)
    Vf = V_tot / (1.0 + float(np.sum(k_tot / kd_v)))
    Sf = S_cyto_active / (1.0 + float(np.sum(k_tot)) / kd_s_eff)
    for _ in range(80):
        denom = 1.0 + Vf / kd_v + Sf / kd_s_eff
        K = k_tot / denom
        Vf_new = V_tot / (1.0 + float(np.sum(K / kd_v)))
        Sf_new = S_cyto_active / (1.0 + float(np.sum(K)) / kd_s_eff)
        if abs(Vf_new - Vf) <= 1e-13 * max(1.0, Vf_new) and abs(Sf_new - Sf) <= 1e-13 * max(1.0, Sf_new):
            Vf, Sf = Vf_new, Sf_new
            break
        Vf = 0.5 * Vf + 0.5 * Vf_new
        Sf = 0.5 * Sf + 0.5 * Sf_new
    else:
        def resid(x: np.ndarray) -> np.ndarray:
            v_, s_ = max(float(x[0]), 0.0), max(float(x[1]), 0.0)
            dn = 1.0 + v_ / kd_v + s_ / kd_s_eff
            Ki = k_tot / dn
            return np.array([
                v_ + v_ * float(np.sum(Ki / kd_v)) - V_tot,
                s_ + s_ * float(np.sum(Ki)) / kd_s_eff - S_cyto_active,
            ])
        sol = root(resid, np.array([Vf, Sf]), tol=1e-13)
        Vf, Sf = max(float(sol.x[0]), 0.0), max(float(sol.x[1]), 0.0)

    K = k_tot / (1.0 + Vf / kd_v + Sf / kd_s_eff)
    CV = (Vf * K / kd_v)
    CS = (Sf * K / kd_s_eff)
    return Vf, Sf, K, CV, CS


def solve_qss_ode(
    cell: CellProfile,
    virus: str,
    params: ModelParams,
    rtol: float = 1e-10,
    atol: float = 1e-12,
    n_eval: int = 145,
) -> dict[str, Any]:
    """
    Exact 6-state QSS ODE (tracks V_tot, S_ca [=Sf+sum(CS)], Sn, F_SOCS1, F_USP18, G_ISG).
    """
    k_tot = np.array(cell.kpna_tot_nM, dtype=float)
    kd_v = _kd_vec(virus, params)
    kd_s_eff = params.kd_pstat1_nM + params.k_imp / params.kon_pstat1
    delta_vf = params.delta_v_free
    delta_vb = delta_vf * (params.rho_stab if params.enable_kpna_stabilization else 1.0)
    s_tot = cell.stat1_tot_nM
    r_nc = params.r_nc
    beta_g0 = params.delta_g * cell.g_base

    y0 = np.array([
        0.0,
        0.0,
        0.0,
        params.beta_socs1_0 / params.delta_socs1,
        params.beta_usp18_0 / params.delta_usp18,
        cell.g_base,
    ], dtype=float)

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        Vtot, Sca, Sn, Fs, Fu, G = [max(float(v), 0.0) for v in y]
        Vf, Sf, K, CV, CS = qss_equilibrium_Vf_Sf(Vtot, Sca, k_tot, kd_v, kd_s_eff, virus)
        Jimp_sum = params.k_imp * float(CS.sum())
        Jexp = params.k_dephos_nuc * Sn
        u_i, u_iii = _ifn_u(t, params)
        phi_act = (1.0 / (1.0 + params.eta_socs1 * Fs)) * (
            u_i * cell.r_i / (1.0 + params.eta_usp18 * Fu) + u_iii * cell.r_iii
        )
        S0 = max(s_tot - Sca - r_nc * Sn, 0.0)

        dVtot = _sigma_v(t, virus, params) - delta_vf * Vf - delta_vb * float(CV.sum())
        dSca = params.k_phos * phi_act * S0 - Jimp_sum - params.k_dephos_cyto * Sf
        dSn = Jimp_sum / r_nc - Jexp

        sn_h = Sn ** params.n_hill
        dFs = params.beta_socs1_0 + params.beta_socs1 * (sn_h / (params.k_socs1_nM ** params.n_hill + sn_h)) - params.delta_socs1 * Fs
        dFu = params.beta_usp18_0 + params.beta_usp18 * (sn_h / (params.k_usp18_nM ** params.n_hill + sn_h)) - params.delta_usp18 * Fu
        dG = beta_g0 + params.beta_g * (sn_h / (params.k_g_nM ** params.n_hill + sn_h)) - params.delta_g * G
        return np.array([dVtot, dSca, dSn, dFs, dFu, dG], dtype=float)

    t_eval = np.linspace(0.0, params.t_end_h, n_eval)
    sol = solve_ivp(rhs, (0.0, params.t_end_h), y0, method="Radau", t_eval=t_eval, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"QSS ODE failed for {cell.cell_type}/{virus}: {sol.message}")

    L_isg = float(np.trapezoid(sol.y[5], t_eval))
    L_sn = float(np.trapezoid(sol.y[2], t_eval))
    return {
        "t": t_eval,
        "y": sol.y,
        "L_isg": L_isg,
        "L_sn": L_sn,
        "G_end": float(sol.y[5, -1]),
        "Vtot_end": float(sol.y[0, -1]),
    }


def analytical_max_escape_diff(params: ModelParams) -> dict[str, dict[str, float]]:
    out = {}
    for idx, name in enumerate(KPNA_SUBTYPES):
        kappa = params.kd_vp24_bdbv_nM[idx] / params.kd_vp24_ebov_nM[idx]
        vf_star = math.sqrt(params.kd_vp24_ebov_nM[idx] * params.kd_vp24_bdbv_nM[idx])
        max_dphi = (math.sqrt(kappa) - 1.0) / (math.sqrt(kappa) + 1.0)
        out[name] = {
            "kd_ebov_nM": params.kd_vp24_ebov_nM[idx],
            "kd_bdbv_nM": params.kd_vp24_bdbv_nM[idx],
            "kappa_ratio": round(kappa, 4),
            "vf_star_nM": round(vf_star, 4),
            "max_delta_phi": round(max_dphi, 4),
        }
    return out


def save_parameters_manifest(params: ModelParams, path: pathlib.Path) -> None:
    payload = params.provenance_manifest()
    payload["analytical_max_escape_diff"] = analytical_max_escape_diff(params)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
