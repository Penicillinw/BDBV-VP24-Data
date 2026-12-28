#!/usr/bin/env python3
"""
WP1.2 shared model layer (read-only import of the frozen WP1.1 model).

Contents
  1. Fast Newton-based QSS algebraic equilibrium (validated against wp1_1_ode_model.solve_qss_ode)
  2. Fast 6-state QSS ODE solver for 10,000-sample LHS / Sobol / phase-map workloads
  3. Parameter-space specification (LHS_SOBOL_SPECS, 16-dim core set and full 29-dim set)
     and unit-hypercube -> ModelParams mapping
  4. Heterodimer receptor-sensitivity variants for HPA zero-count cells
     (sqrt / pseudocount / arithmetic mean)

All numeric outputs are dimensionless relative antiviral-ISG exposure metrics,
NOT measured viral titers (D-026).
"""
from __future__ import annotations

import dataclasses
import math
import pathlib
import sys
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp1_1_ode_model as w1  # noqa: E402

ModelParams = w1.ModelParams
CellProfile = w1.CellProfile

# ----------------------------------------------------------------------------
# 1. Fast QSS algebraic equilibrium (Newton on 2x2 system)
# ----------------------------------------------------------------------------


def qss_equilibrium_fast(
    V_tot: float,
    S_cyto_active: float,
    k_tot: np.ndarray,
    kd_v: np.ndarray,
    kd_s_eff: float,
    virus: str,
    *,
    tol: float = 1e-14,
    max_iter: int = 60,
) -> tuple[float, float, np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact QSS algebra:
      V_tot = Vf + sum_i Vf * K_i / kd_v_i
      S_ca  = Sf + sum_i Sf * K_i / kd_s_eff
      K_i   = k_tot_i / (1 + Vf/kd_v_i + Sf/kd_s_eff)

    Same conventions / branches as wp1_1_ode_model.qss_equilibrium_Vf_Sf.
    """
    k = np.asarray(k_tot, dtype=float)
    a = np.asarray(kd_v, dtype=float)
    b = float(kd_s_eff)

    if virus == "mock" or V_tot <= 0.0:
        # Exactly the WP1.1 closed-form mock / no-VP24 branch (quadratic)
        if S_cyto_active <= 0.0 or float(np.sum(k)) <= 0.0:
            Sf = max(float(S_cyto_active), 0.0)
            K = k.copy()
            return 0.0, Sf, K, np.zeros(3), Sf * K / b
        kt = float(np.sum(k))
        bb = b + kt - float(S_cyto_active)
        cc = -float(S_cyto_active) * b
        Sf = 0.5 * (-bb + math.sqrt(max(bb * bb - 4.0 * cc, 0.0)))
        K = k / (1.0 + Sf / b)
        return 0.0, Sf, K, np.zeros(3), Sf * K / b

    if float(np.sum(k)) <= 0.0:
        return max(V_tot, 0.0), max(S_cyto_active, 0.0), np.zeros(3), np.zeros(3), np.zeros(3)

    kt = float(np.sum(k))
    Vf = V_tot / (1.0 + float(np.sum(k / a)))
    Sf = S_cyto_active / (1.0 + kt / b)

    for _ in range(max_iter):
        D = 1.0 + Vf / a + Sf / b
        K = k / D
        sum_K_a = float(np.sum(K / a))
        sum_K_b = float(np.sum(K / b))
        F1 = Vf * (1.0 + sum_K_a) - V_tot
        F2 = Sf * (1.0 + sum_K_b) - S_cyto_active
        if abs(F1) <= tol * max(1.0, V_tot) and abs(F2) <= tol * max(1.0, S_cyto_active):
            break
        invD2 = 1.0 / (D * D)
        sum_ka2D2 = float(np.sum(k * invD2 / (a * a)))
        sum_kb2D2 = float(np.sum(k * invD2 / (b * b)))
        sum_kabD2 = float(np.sum(k * invD2 / (a * b)))
        J11 = 1.0 + sum_K_a - Vf * sum_ka2D2
        J12 = -Vf * sum_kabD2
        J21 = -Sf * sum_kabD2
        J22 = 1.0 + sum_K_b - Sf * sum_kb2D2
        det = J11 * J22 - J12 * J21
        if abs(det) < 1e-300:
            break
        dV = -(F1 * J22 - F2 * J12) / det
        dS = -(J11 * F2 - J21 * F1) / det
        step = 1.0
        while (Vf + step * dV) < 0.0 or (Sf + step * dS) < 0.0:
            step *= 0.5
            if step < 1e-10:
                break
        Vf = Vf + step * dV
        Sf = Sf + step * dS

    # Guard: if Newton somehow did not converge, fall back to the frozen WP1.1 routine
    D = 1.0 + Vf / a + Sf / b
    K = k / D
    F1 = Vf * (1.0 + float(np.sum(K / a))) - V_tot
    F2 = Sf * (1.0 + float(np.sum(K / b))) - S_cyto_active
    if abs(F1) > 1e-10 * max(1.0, V_tot) or abs(F2) > 1e-10 * max(1.0, S_cyto_active):
        Vf, Sf, K, CV, CS = w1.qss_equilibrium_Vf_Sf(V_tot, S_cyto_active, k, a, b, virus)
        return float(Vf), float(Sf), K, CV, CS

    CV = Vf * K / a
    CS = Sf * K / b
    return float(Vf), float(Sf), K, CV, CS


def _qss_rhs_scalar(cell: CellProfile, virus: str, params: ModelParams):
    """
    Pure-Python scalar RHS of the 6-state QSS ODE (no small-array overhead).
    Returns a callable rhs(t, y) -> list[float] for solve_ivp.
    """
    k1, k5, k6 = (float(x) for x in cell.kpna_tot_nM)
    kd = w1._kd_vec(virus, params)
    a1, a5, a6 = (float(x) for x in kd)
    b = float(params.kd_pstat1_nM + params.k_imp / params.kon_pstat1)
    inv_b = 1.0 / b
    k_imp = float(params.k_imp)
    k_dephos_nuc = float(params.k_dephos_nuc)
    k_dephos_cyto = float(params.k_dephos_cyto)
    k_phos = float(params.k_phos)
    s_tot = float(cell.stat1_tot_nM)
    r_nc = float(params.r_nc)
    inv_rnc = 1.0 / r_nc
    eta_s = float(params.eta_socs1)
    eta_u = float(params.eta_usp18)
    u_i = float(params.u_ifn_i)
    u_iii = float(params.u_ifn_iii)
    r_i = float(cell.r_i)
    r_iii = float(cell.r_iii)
    t_on = float(params.t_ifn_onset_h)
    t_off = float(params.t_ifn_end_h)
    n_h = float(params.n_hill)
    k_s_n = float(params.k_socs1_nM) ** n_h
    k_u_n = float(params.k_usp18_nM) ** n_h
    k_g_n = float(params.k_g_nM) ** n_h
    beta_s = float(params.beta_socs1)
    beta_u = float(params.beta_usp18)
    beta_s0 = float(params.beta_socs1_0)
    beta_u0 = float(params.beta_usp18_0)
    d_s = float(params.delta_socs1)
    d_u = float(params.delta_usp18)
    d_g = float(params.delta_g)
    beta_g = float(params.beta_g)
    beta_g0 = d_g * float(cell.g_base)
    sigma_v_max = float(params.sigma_v_max)
    t_rise = float(params.t_v_rise_h)
    delta_vf = float(params.delta_v_free)
    delta_vb = delta_vf * (float(params.rho_stab) if params.enable_kpna_stabilization else 1.0)
    is_mock = virus == "mock"
    has_vp24 = (not is_mock) and (sigma_v_max > 0.0)
    k_sum = k1 + k5 + k6

    def _equil(Vtot: float, Sca: float):
        # returns Vf, Sf, cv_sum, cs_sum
        if is_mock or Vtot <= 0.0:
            if Sca <= 0.0 or k_sum <= 0.0:
                Sf = Sca if Sca > 0.0 else 0.0
                return 0.0, Sf, 0.0, Sf * k_sum * inv_b
            bb = b + k_sum - Sca
            cc = -Sca * b
            disc = bb * bb - 4.0 * cc
            Sf = 0.5 * (-bb + math.sqrt(disc if disc > 0.0 else 0.0))
            return 0.0, Sf, 0.0, Sf * k_sum * inv_b * (1.0 / (1.0 + Sf * inv_b))
        if k_sum <= 0.0:
            return Vtot, Sca, 0.0, 0.0

        # Newton iterations on (Vf, Sf)
        Vf = Vtot / (1.0 + k1 / a1 + k5 / a5 + k6 / a6)
        Sf = Sca / (1.0 + k_sum * inv_b)
        for _ in range(40):
            D1 = 1.0 + Vf / a1 + Sf * inv_b
            D5 = 1.0 + Vf / a5 + Sf * inv_b
            D6 = 1.0 + Vf / a6 + Sf * inv_b
            K1 = k1 / D1
            K5 = k5 / D5
            K6 = k6 / D6
            sum_Ka = K1 / a1 + K5 / a5 + K6 / a6
            sum_Kb = (K1 + K5 + K6) * inv_b
            F1 = Vf * (1.0 + sum_Ka) - Vtot
            F2 = Sf * (1.0 + sum_Kb) - Sca
            if abs(F1) <= 1e-14 * (Vtot if Vtot > 1.0 else 1.0) and abs(F2) <= 1e-14 * (Sca if Sca > 1.0 else 1.0):
                break
            iD1 = 1.0 / (D1 * D1)
            iD5 = 1.0 / (D5 * D5)
            iD6 = 1.0 / (D6 * D6)
            s_ka2 = k1 * iD1 / (a1 * a1) + k5 * iD5 / (a5 * a5) + k6 * iD6 / (a6 * a6)
            s_kb2 = (k1 * iD1 + k5 * iD5 + k6 * iD6) * (inv_b * inv_b)
            s_kab = (k1 * iD1 / a1 + k5 * iD5 / a5 + k6 * iD6 / a6) * inv_b
            J11 = 1.0 + sum_Ka - Vf * s_ka2
            J12 = -Vf * s_kab
            J21 = -Sf * s_kab
            J22 = 1.0 + sum_Kb - Sf * s_kb2
            det = J11 * J22 - J12 * J21
            if det == 0.0:
                break
            dV = -(F1 * J22 - F2 * J12) / det
            dS = -(J11 * F2 - J21 * F1) / det
            step = 1.0
            while (Vf + step * dV) < 0.0 or (Sf + step * dS) < 0.0:
                step *= 0.5
                if step < 1e-10:
                    break
            Vf += step * dV
            Sf += step * dS
        D1 = 1.0 + Vf / a1 + Sf * inv_b
        D5 = 1.0 + Vf / a5 + Sf * inv_b
        D6 = 1.0 + Vf / a6 + Sf * inv_b
        K1 = k1 / D1
        K5 = k5 / D5
        K6 = k6 / D6
        cv_sum = Vf * (K1 / a1 + K5 / a5 + K6 / a6)
        cs_sum = Sf * (K1 + K5 + K6) * inv_b
        return Vf, Sf, cv_sum, cs_sum

    def rhs(t: float, y) -> list[float]:
        Vtot = y[0] if y[0] > 0.0 else 0.0
        Sca = y[1] if y[1] > 0.0 else 0.0
        Sn = y[2] if y[2] > 0.0 else 0.0
        Fs = y[3] if y[3] > 0.0 else 0.0
        Fu = y[4] if y[4] > 0.0 else 0.0
        G = y[5] if y[5] > 0.0 else 0.0

        Vf, Sf, cv_sum, cs_sum = _equil(Vtot, Sca)
        Jimp_sum = k_imp * cs_sum
        Jexp = k_dephos_nuc * Sn
        if t_on <= t <= t_off:
            phi_act = (1.0 / (1.0 + eta_s * Fs)) * (u_i * r_i / (1.0 + eta_u * Fu) + u_iii * r_iii)
        else:
            phi_act = 0.0
        S0 = s_tot - Sca - r_nc * Sn
        if S0 < 0.0:
            S0 = 0.0
        if has_vp24:
            sig_v = sigma_v_max * (1.0 - math.exp(-t / t_rise)) if t_rise > 0.0 else sigma_v_max
        else:
            sig_v = 0.0
        if Sn > 0.0:
            sn_h = Sn ** n_h
            act_s = sn_h / (k_s_n + sn_h)
            act_u = sn_h / (k_u_n + sn_h)
            act_g = sn_h / (k_g_n + sn_h)
        else:
            act_s = act_u = act_g = 0.0
        return [
            sig_v - delta_vf * Vf - delta_vb * cv_sum,
            k_phos * phi_act * S0 - Jimp_sum - k_dephos_cyto * Sf,
            Jimp_sum * inv_rnc - Jexp,
            beta_s0 + beta_s * act_s - d_s * Fs,
            beta_u0 + beta_u * act_u - d_u * Fu,
            beta_g0 + beta_g * act_g - d_g * G,
        ]

    return rhs


def solve_qss_fast(
    cell: CellProfile,
    virus: str,
    params: ModelParams,
    rtol: float = 1e-9,
    atol: float = 1e-11,
    n_eval: int = 145,
    method: str = "LSODA",
) -> dict[str, Any]:
    """
    6-state QSS ODE solved with the scalar Newton algebraic equilibrium (LSODA by default).
    State vector: [Vtot, Sca, Sn, F_SOCS1, F_USP18, G_ISG].
    """
    y0 = np.array(
        [
            0.0,
            0.0,
            0.0,
            params.beta_socs1_0 / params.delta_socs1,
            params.beta_usp18_0 / params.delta_usp18,
            cell.g_base,
        ],
        dtype=float,
    )
    rhs = _qss_rhs_scalar(cell, virus, params)
    t_eval = np.linspace(0.0, params.t_end_h, n_eval)
    sol = solve_ivp(rhs, (0.0, params.t_end_h), y0, method=method, t_eval=t_eval, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"fast QSS ODE failed for {cell.cell_type}/{virus}: {sol.message}")

    L_isg = float(np.trapezoid(sol.y[5], t_eval))
    L_sn = float(np.trapezoid(sol.y[2], t_eval))
    return {
        "t": t_eval,
        "y": sol.y,
        "L_isg": L_isg,
        "L_sn": L_sn,
        "G_end": float(sol.y[5, -1]),
        "Vtot_end": float(sol.y[0, -1]),
        "Sn_peak": float(np.max(sol.y[2])),
    }


def delta_r_of(
    cell: CellProfile,
    params: ModelParams,
    rtol: float = 1e-9,
    atol: float = 1e-11,
    n_eval: int = 145,
    need_mock: bool = True,
) -> dict[str, float]:
    """Convenience wrapper: L(ebov), L(bdbv), [L(mock)] and DeltaR / DeltaR_rel."""
    se = solve_qss_fast(cell, "ebov", params, rtol=rtol, atol=atol, n_eval=n_eval)
    sb = solve_qss_fast(cell, "bdbv", params, rtol=rtol, atol=atol, n_eval=n_eval)
    out = {
        "L_ebov": se["L_isg"],
        "L_bdbv": sb["L_isg"],
        "DeltaR": sb["L_isg"] - se["L_isg"],
        "escape_ratio_bdbv": sb["L_sn"],
        "escape_ratio_ebov": se["L_sn"],
    }
    if need_mock:
        sm = solve_qss_fast(cell, "mock", params, rtol=rtol, atol=atol, n_eval=n_eval)
        out["L_mock"] = sm["L_isg"]
        out["DeltaR_rel"] = out["DeltaR"] / max(sm["L_isg"], 1e-12)
    return out


# ----------------------------------------------------------------------------
# 2. Parameter-space specifications (unit hypercube -> ModelParams)
# ----------------------------------------------------------------------------
# kind: "log" => multiplier in [lo, hi] applied multiplicatively to nominal value
#       "lin" => replacement value in [lo, hi]
#       "loglin" => absolute positive value sampled log-uniformly in [lo, hi]

PARAM_SPECS: list[dict[str, Any]] = [
    # --- affinity / binding (literature-constrained) ---
    {"name": "kd_bdbv_scale", "kind": "log", "lo": 0.5, "hi": 2.0, "group": "affinity",
     "target": "kd_vp24_bdbv_nM (all three subtypes)", "nominal": 1.0},
    {"name": "kd_pstat1_scale", "kind": "log", "lo": 0.2, "hi": 2.0, "group": "affinity",
     "target": "kd_pstat1_nM", "nominal": 1.0},
    {"name": "kon_pstat1_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "affinity",
     "target": "kon_pstat1", "nominal": 1.0},
    # --- transport / STAT1 cycle ---
    {"name": "k_imp_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "transport",
     "target": "k_imp", "nominal": 1.0},
    {"name": "k_dephos_nuc_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "transport",
     "target": "k_dephos_nuc", "nominal": 1.0},
    {"name": "k_dephos_cyto_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "transport",
     "target": "k_dephos_cyto", "nominal": 1.0},
    {"name": "k_phos_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "transport",
     "target": "k_phos", "nominal": 1.0},
    {"name": "r_nc", "kind": "loglin", "lo": 0.1, "hi": 1.0, "group": "transport",
     "target": "r_nc", "nominal": 0.25},
    # --- host pools ---
    {"name": "kpna_pool_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "pool",
     "target": "kpna_median_pool_nM", "nominal": 1.0},
    {"name": "stat1_pool_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "pool",
     "target": "stat1_median_pool_nM", "nominal": 1.0},
    # --- VP24 synthesis / turnover ---
    {"name": "sigma_v_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "vp24",
     "target": "sigma_v_max", "nominal": 1.0},
    {"name": "t_v_rise_h", "kind": "loglin", "lo": 1.0, "hi": 24.0, "group": "vp24",
     "target": "t_v_rise_h", "nominal": 6.0},
    {"name": "delta_v_free_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "vp24",
     "target": "delta_v_free", "nominal": 1.0},
    {"name": "rho_stab", "kind": "lin", "lo": 1.0 / 20.0, "hi": 1.0, "group": "vp24",
     "target": "rho_stab", "nominal": 0.30},
    # --- IFN input ---
    {"name": "u_ifn_i_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "ifn",
     "target": "u_ifn_i", "nominal": 1.0},
    {"name": "u_ifn_iii_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "ifn",
     "target": "u_ifn_iii", "nominal": 1.0},
    # --- ISG / feedback ---
    {"name": "beta_g_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "isg",
     "target": "beta_g", "nominal": 1.0},
    {"name": "delta_g_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "isg",
     "target": "delta_g", "nominal": 1.0},
    {"name": "k_g_nM_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "isg",
     "target": "k_g_nM", "nominal": 1.0},
    {"name": "n_hill", "kind": "lin", "lo": 1.0, "hi": 3.0, "group": "isg",
     "target": "n_hill", "nominal": 2.0},
    {"name": "eta_socs1", "kind": "lin", "lo": 0.0, "hi": 1.5, "group": "feedback",
     "target": "eta_socs1", "nominal": 0.6},
    {"name": "eta_usp18", "kind": "lin", "lo": 0.0, "hi": 1.5, "group": "feedback",
     "target": "eta_usp18", "nominal": 0.8},
    {"name": "beta_socs1_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "feedback",
     "target": "beta_socs1", "nominal": 1.0},
    {"name": "delta_socs1_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "feedback",
     "target": "delta_socs1", "nominal": 1.0},
    {"name": "beta_usp18_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "feedback",
     "target": "beta_usp18", "nominal": 1.0},
    {"name": "delta_usp18_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "feedback",
     "target": "delta_usp18", "nominal": 1.0},
    {"name": "k_socs1_nM_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "feedback",
     "target": "k_socs1_nM", "nominal": 1.0},
    {"name": "k_usp18_nM_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "feedback",
     "target": "k_usp18_nM", "nominal": 1.0},
    {"name": "baseline_priming_scale", "kind": "log", "lo": 0.1, "hi": 10.0, "group": "isg",
     "target": "baseline_priming_scale", "nominal": 1.0},
]

SPEC_BY_NAME = {s["name"]: s for s in PARAM_SPECS}
ALL_PARAM_NAMES = [s["name"] for s in PARAM_SPECS]


def apply_vector(u: np.ndarray, names: list[str]) -> ModelParams:
    """Map a unit-hypercube vector u (|u| = len(names)) to a ModelParams instance."""
    base = w1.ModelParams()
    kw: dict[str, Any] = {}
    for vi, nm in enumerate(names):
        s = SPEC_BY_NAME[nm]
        x = float(np.clip(u[vi], 0.0, 1.0))
        val = s["lo"] + x * (s["hi"] - s["lo"])
        if s["kind"] == "log":
            # geometric interpolation between lo and hi
            val = s["lo"] * (s["hi"] / s["lo"]) ** x
            if nm == "kd_bdbv_scale":
                kw["kd_vp24_bdbv_nM"] = tuple(b * val for b in base.kd_vp24_bdbv_nM)
            else:
                target = s["target"]
                kw[target] = getattr(base, target) * val
        elif s["kind"] == "loglin":
            val = s["lo"] * (s["hi"] / s["lo"]) ** x
            kw[s["target"]] = val
        elif s["kind"] == "lin":
            kw[s["target"]] = val
        else:
            raise ValueError(s["kind"])
    return dataclasses.replace(base, **kw)


def lhs_unit(n: int, d: int, seed: int) -> np.ndarray:
    """Stratified Latin hypercube design on the unit hypercube (n x d)."""
    rng = np.random.default_rng(seed)
    u = np.empty((n, d), dtype=float)
    for j in range(d):
        perm = rng.permutation(n)
        u[:, j] = (perm + rng.random(n)) / n
    return u


def apply_vector_full(u: np.ndarray, names: list[str], cell: CellProfile) -> tuple[CellProfile, ModelParams]:
    """
    Like apply_vector(), but ALSO propagates the three pool/priming parameters into
    the cell profile (kpna_pool_scale -> cell.kpna_tot_nM, stat1_pool_scale ->
    cell.stat1_tot_nM, baseline_priming_scale -> cell.g_base).

    This is required because cell profiles are built once from nominal ModelParams;
    a unit-vector sample that changes params.kpna_median_pool_nM alone would
    otherwise not enter the ODE RHS (which reads cell.kpna_tot_nM).
    """
    params = apply_vector(u, names)
    base = w1.ModelParams()
    kpna_ratio = params.kpna_median_pool_nM / base.kpna_median_pool_nM
    stat1_ratio = params.stat1_median_pool_nM / base.stat1_median_pool_nM
    prim_ratio = params.baseline_priming_scale / base.baseline_priming_scale
    cell2 = dataclasses.replace(
        cell,
        kpna_tot_nM=tuple(x * kpna_ratio for x in cell.kpna_tot_nM),
        stat1_tot_nM=cell.stat1_tot_nM * stat1_ratio,
        g_base=cell.g_base * prim_ratio,
    )
    return cell2, params


def nominal_unit_vector(names: list[str]) -> np.ndarray:
    """Unit-cube vector u* such that apply_vector(u*, names) reproduces ModelParams() nominal."""
    base = w1.ModelParams()
    u = np.empty(len(names), dtype=float)
    for i, nm in enumerate(names):
        s = SPEC_BY_NAME[nm]
        if s["kind"] in ("log", "loglin"):
            lo, hi = float(s["lo"]), float(s["hi"])
            if s["kind"] == "log":
                val = float(s["nominal"])  # multiplier
            else:
                val = float(s["nominal"])  # absolute value
            x = math.log(val / lo) / math.log(hi / lo)
        elif s["kind"] == "lin":
            lo, hi = float(s["lo"]), float(s["hi"])
            val = float(s["nominal"])
            x = (val - lo) / (hi - lo)
        else:
            raise ValueError(s["kind"])
        u[i] = min(max(x, 0.0), 1.0)
    return u


def phi_of(u: np.ndarray, names: list[str]) -> dict[str, float]:
    """Return physical parameter values (for reporting) for a unit vector."""
    out: dict[str, float] = {}
    base = w1.ModelParams()
    for vi, nm in enumerate(names):
        s = SPEC_BY_NAME[nm]
        x = float(np.clip(u[vi], 0.0, 1.0))
        if s["kind"] in ("log", "loglin"):
            val = s["lo"] * (s["hi"] / s["lo"]) ** x
        else:
            val = s["lo"] + x * (s["hi"] - s["lo"])
        out[nm] = float(val)
    return out


# ----------------------------------------------------------------------------
# 3. Heterodimer receptor sensitivity variants (HPA zero-count QC)
# ----------------------------------------------------------------------------

RECEPTOR_VARIANTS = {
    "sqrt": "sqrt(IFNAR1*IFNAR2) / median(nonzero)  [WP1.1 nominal]",
    "pseudocount_0.05": "sqrt((x+0.05)*(y+0.05)) / median(nonzero of sqrt((x+0.05)*(y+0.05)))",
    "pseudocount_1.0": "sqrt((x+1.0)*(y+1.0)) / median(nonzero of sqrt((x+1.0)*(y+1.0)))",
    "arithmetic": "0.5*(R1+R2) / median(nonzero of 0.5*(R1+R2))",
}


def load_hpa_cell_profiles_variant(
    params: ModelParams | None = None,
    receptor_variant: str = "sqrt",
    hpa_wide_path: pathlib.Path | None = None,
    vj_v2_table_path: pathlib.Path | None = None,
) -> tuple[list[CellProfile], dict[str, Any]]:
    """
    Rebuild the 154-cell CellProfile list with a chosen heterodimer receptor rule.
    The 'sqrt' variant reproduces wp1_1_ode_model.load_hpa_cell_profiles bit-for-bit.
    """
    import pandas as pd
    from scipy.stats import spearmanr

    params = params or w1.ModelParams()
    wide_path = hpa_wide_path or w1.HPA_WIDE_PATH
    s1_path = vj_v2_table_path or w1.VJ_V2_TABLE_S1_PATH
    wide = pd.read_csv(wide_path, sep="\t")
    s1 = pd.read_csv(s1_path)
    merged = wide.merge(s1, on="cell_type", how="inner")
    if len(merged) != 154:
        raise RuntimeError(f"Expected 154 matched HPA cell types, got {len(merged)}")

    def zpop(col: str) -> np.ndarray:
        v = np.log10(merged[col].to_numpy(dtype=float) + 1.0)
        return (v - v.mean()) / v.std(ddof=0)

    z_k1, z_k5, z_k6 = zpop("KPNA1"), zpop("KPNA5"), zpop("KPNA6")
    kpna_z = (z_k1 + z_k5 + z_k6) / 3.0

    if31 = merged["IFNAR1"].to_numpy(float)
    if32 = merged["IFNAR2"].to_numpy(float)
    ifl1 = merged["IFNLR1"].to_numpy(float)
    il10 = merged["IL10RB"].to_numpy(float)

    def _pair_sens(x: np.ndarray, y: np.ndarray, variant: str) -> tuple[np.ndarray, float]:
        x = np.maximum(x, 0.0)
        y = np.maximum(y, 0.0)
        if variant == "sqrt":
            raw = np.sqrt(x * y)
        elif variant.startswith("pseudocount_"):
            eps = float(variant.split("_", 1)[1])
            raw = np.sqrt((x + eps) * (y + eps))
        elif variant == "arithmetic":
            raw = 0.5 * (x + y)
        else:
            raise ValueError(f"Unknown receptor variant: {variant}")
        scale = float(np.median(raw[raw > 0])) if np.any(raw > 0) else 1.0
        return raw / scale, scale

    ri_norm, ri_scale = _pair_sens(if31, if32, receptor_variant)
    riii_norm, riii_scale = _pair_sens(ifl1, il10, receptor_variant)

    prim_raw = 0.5 * (np.log10(merged["ISG15"].to_numpy(float) + 1.0) + np.log10(merged["MX1"].to_numpy(float) + 1.0))
    prim_scale = float(np.median(prim_raw[prim_raw > 0]))
    g_base = np.maximum(prim_raw / prim_scale, 0.0) * params.baseline_priming_scale

    k1_raw = np.maximum(merged["KPNA1"].to_numpy(float), 0.0)
    k5_raw = np.maximum(merged["KPNA5"].to_numpy(float), 0.0)
    k6_raw = np.maximum(merged["KPNA6"].to_numpy(float), 0.0)
    k_sum = k1_raw + k5_raw + k6_raw
    k_sum_med = float(np.median(k_sum[k_sum > 0]))
    k_factor = params.kpna_median_pool_nM / k_sum_med

    st1_raw = np.maximum(merged["STAT1"].to_numpy(float), 0.0)
    st1_med = float(np.median(st1_raw[st1_raw > 0]))
    st1_nM = (
        (st1_raw / st1_med) * params.stat1_median_pool_nM
        if params.use_celltype_stat1
        else np.full(len(merged), params.stat1_median_pool_nM)
    )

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
        "receptor_variant": receptor_variant,
        "ri_scale": ri_scale,
        "riii_scale": riii_scale,
        "n_ifnar1_zero": int((if31 <= 0).sum()),
        "n_ifnar2_zero": int((if32 <= 0).sum()),
        "n_ifnlr1_zero": int((ifl1 <= 0).sum()),
        "n_il10rb_zero": int((il10 <= 0).sum()),
        "n_r_i_zero": int((ri_norm <= 0).sum()),
        "n_r_iii_zero": int((riii_norm <= 0).sum()),
    }
    return profiles, audit


# ----------------------------------------------------------------------------
# 4. Canonical synthetic "median cell" for global sensitivity analysis
# ----------------------------------------------------------------------------


def make_median_cell(profiles: list[CellProfile], kpna_pool_nM: float | None = None, stat1_nM: float | None = None) -> CellProfile:
    """Synthetic cell built from per-feature medians across the 154 HPA cell types."""
    r_i = float(np.median([c.r_i for c in profiles]))
    r_iii = float(np.median([c.r_iii for c in profiles]))
    g_base = float(np.median([c.g_base for c in profiles]))
    k1 = float(np.median([c.kpna_tot_nM[0] for c in profiles]))
    k5 = float(np.median([c.kpna_tot_nM[1] for c in profiles]))
    k6 = float(np.median([c.kpna_tot_nM[2] for c in profiles]))
    st1 = float(np.median([c.stat1_tot_nM for c in profiles]))
    return CellProfile(
        cell_type="median_cell_154",
        delta_frozen=float(np.median([c.delta_frozen for c in profiles])),
        delta_rank=0,
        r_i=r_i,
        r_iii=r_iii,
        g_base=g_base,
        kpna_tot_nM=(k1, k5, k6),
        stat1_tot_nM=st1,
        kpna_axis_z=float(np.median([c.kpna_axis_z for c in profiles])),
        quadrant="synthetic_median",
    )


def scale_cell_tone(cell: CellProfile, tone_scale: float) -> CellProfile:
    """Baseline IFN-tone axis: scales receptor sensitivity (R_I, R_III) and baseline ISG priming together."""
    return dataclasses.replace(
        cell,
        r_i=cell.r_i * tone_scale,
        r_iii=cell.r_iii * tone_scale,
        g_base=cell.g_base * tone_scale,
    )


def apply_phase_axes(
    cell: CellProfile,
    params: ModelParams,
    kappa_scale: float = 1.0,
    kpna_scale: float = 1.0,
    tone_scale: float = 1.0,
    feedback_scale: float = 1.0,
) -> tuple[CellProfile, ModelParams]:
    """
    Four phase axes (WP1.2 SPEC §3.3):
      kappa_scale    -> multiply BDBV VP24 Kd vector (affinity-weakening)
      kpna_scale     -> multiply the cell's KPNA1/5/6 pool
      tone_scale     -> multiply r_i, r_iii, g_base (baseline IFN tone)
      feedback_scale -> multiply eta_socs1 and eta_usp18 (negative-feedback strength)
    """
    cell2 = dataclasses.replace(
        cell,
        kpna_tot_nM=tuple(x * kpna_scale for x in cell.kpna_tot_nM),
    )
    cell2 = scale_cell_tone(cell2, tone_scale)
    params2 = dataclasses.replace(
        params,
        kd_vp24_bdbv_nM=tuple(x * kappa_scale for x in params.kd_vp24_bdbv_nM),
        eta_socs1=params.eta_socs1 * feedback_scale,
        eta_usp18=params.eta_usp18 * feedback_scale,
    )
    return cell2, params2
