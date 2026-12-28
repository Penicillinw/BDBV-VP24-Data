#!/usr/bin/env python3
"""
WP2.1 hierarchical latent IFN-tone model (empirical-Bayes / Gaussian-posterior).

Model (WP1.2/UPGRADE_PLAN WP2 §1):
    z_{c,a,g} = lambda_g * theta_c + u_{a,g} + eps_{c,a,g}
    theta_c  ~ N(0, 1)
    u_{a,g}  ~ N(0, omega_g^2)         (a in the 18 CELLxGENE atlases; HPA has u = 0)
    eps      ~ N(0, sigma_g^2 + tau_g^2 / n_{c,a})   (HPA: sigma_g^2 only)

z is the per-source standardised log10(CPM+1) gene value (see wp2_1_common.py);
c runs over the 154 HPA cell types (HPA observations exist for all of them,
atlas observations only for the 140 matched B5-hierarchy pairs over 38 types).

Estimation: EM. E-step = exact Gaussian posterior for theta_c given (lambda, u,
variance components); M-step = closed-form updates for lambda, u, and
method-of-moments for sigma^2 / tau^2 / omega^2.  Hyper-parameters are point
estimates (empirical Bayes); reported 95% credible intervals are conditional on
those point estimates (stated as a limitation).

Everything here is deterministic (no random numbers except the posterior
sampling function, which takes a seed).
"""
from __future__ import annotations

import json
import pathlib
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from wp2_1_common import GENES, OUTDIR

N_CELLS_HPA = 10**6
Z_975 = 1.959963984540054


class Obs:
    """Numpy view of the long observation table."""

    def __init__(self, df: pd.DataFrame):
        self.cells = sorted(df["cell"].unique())
        self.atlases = sorted(a for a in df["atlas"].unique() if a != "HPA")
        self.genes = list(GENES)
        self.cell_idx = df["cell"].map({c: i for i, c in enumerate(self.cells)}).to_numpy(int)
        self.atlas_idx = df["atlas"].map({a: i for i, a in enumerate(self.atlases)}).fillna(-1).to_numpy(int)
        self.gene_idx = df["gene"].map({g: i for i, g in enumerate(self.genes)}).to_numpy(int)
        self.z = df["z"].to_numpy(float)
        self.n_cells = df["n_cells"].to_numpy(float)
        self.C = len(self.cells)
        self.A = len(self.atlases)
        self.G = len(self.genes)
        self.is_atlas = self.atlas_idx >= 0
        self.df = df


def _u_terms(u: np.ndarray, obs: Obs) -> np.ndarray:
    out = np.zeros(len(obs.z))
    m = obs.is_atlas
    out[m] = u[obs.atlas_idx[m], obs.gene_idx[m]]
    return out


def fit_model(obs: Obs, n_iter: int = 500, tol: float = 1e-10, theta_init: np.ndarray | None = None,
              verbose: bool = False, extra_var: np.ndarray | None = None) -> dict[str, Any]:
    """EM fit.  Returns a dict with theta posterior + hyper-parameters."""
    C, A, G = obs.C, obs.A, obs.G
    theta_mean = np.zeros(C) if theta_init is None else np.asarray(theta_init, float).copy()
    theta_var = np.ones(C)
    lam = np.ones(G)
    u = np.zeros((A, G))
    var_u = np.zeros((A, G))
    sigma2 = np.full(G, 1.0)
    delta2 = np.full(G, 0.2)   # extra atlas-observer dispersion per gene
    tau2 = np.zeros(G)
    omega2 = np.full(G, 0.5)

    ci = obs.cell_idx
    gi = obs.gene_idx
    ai = obs.atlas_idx
    isat = obs.is_atlas
    z = obs.z
    inv_n = 1.0 / obs.n_cells

    trace: list[float] = []
    for it in range(n_iter):
        # ---------------- E-step: theta_c posterior ----------------
        v = sigma2[gi].copy()
        v[isat] += delta2[gi[isat]]
        v[isat] += tau2[gi[isat]] * inv_n[isat]
        if extra_var is not None:
            v = v + np.asarray(extra_var, dtype=float)
        v = np.maximum(v, 1e-8)
        u_terms = _u_terms(u, obs)
        w = lam[gi] ** 2 / v
        prec = 1.0 + np.bincount(ci, weights=w, minlength=C)
        resid = z - u_terms
        num = lam[gi] * resid / v
        theta_new = np.bincount(ci, weights=num, minlength=C) / prec
        theta_var = 1.0 / prec
        delta_theta = float(np.max(np.abs(theta_new - theta_mean)))
        theta_mean = theta_new

        # ---------------- M-step: lambda_g ----------------
        invv = 1.0 / v
        for g in range(G):
            m = gi == g
            num_l = np.sum(invv[m] * resid[m] * theta_mean[ci[m]])
            den_l = np.sum(invv[m] * (theta_mean[ci[m]] ** 2 + theta_var[ci[m]]))
            lam[g] = num_l / den_l if den_l > 0 else lam[g]

        # ---------------- M-step: u_{a,g} (MAP, shrunk) ----------------
        for a in range(A):
            for g in range(G):
                m = (ai == a) & (gi == g)
                if not m.any():
                    u[a, g] = 0.0
                    var_u[a, g] = omega2[g]
                    continue
                pu = 1.0 / omega2[g] + np.sum(invv[m])
                u[a, g] = np.sum((z[m] - lam[g] * theta_mean[ci[m]]) * invv[m]) / pu
                var_u[a, g] = 1.0 / pu

        # ---------------- M-step: variance components ----------------
        u_terms = _u_terms(u, obs)
        resid_full = z - lam[gi] * theta_mean[ci] - u_terms
        sec = resid_full ** 2 + lam[gi] ** 2 * theta_var[ci]
        for g in range(G):
            m = gi == g
            at = isat[m].astype(float)
            X = np.column_stack([np.ones(m.sum()), at, at * inv_n[m]])
            beta, *_ = np.linalg.lstsq(X, sec[m], rcond=None)
            sigma2[g] = max(float(beta[0]), 1e-4)
            delta2[g] = max(float(beta[1]), 0.0)
            tau2[g] = max(float(beta[2]), 0.0)
        omega2 = np.maximum(np.mean(u ** 2 + var_u, axis=0), 1e-6)

        trace.append(delta_theta)
        if verbose and (it % 50 == 0 or it == n_iter - 1):
            print(f"  iter {it:4d} dtheta={delta_theta:.3e} lam={np.round(lam,3)} sigma2={np.round(sigma2,3)} delta2={np.round(delta2,3)} tau2={np.round(tau2,3)} omega2={np.round(omega2,3)}", flush=True)
        if delta_theta < tol and it > 5:
            break

    return {
        "theta_mean": theta_mean, "theta_sd": np.sqrt(theta_var),
        "lam": lam, "u": u, "var_u": var_u,
        "sigma2": sigma2, "delta2": delta2, "tau2": tau2, "omega2": omega2,
        "cells": obs.cells, "atlases": obs.atlases, "genes": obs.genes,
        "n_iter": it + 1, "trace_tail": trace[-5:], "converged": bool(delta_theta < tol),
    }


def theta_summary(fit: dict[str, Any], hpa_z: pd.DataFrame, n_draws: int = 20000,
                  seed: int = 20261220) -> pd.DataFrame:
    """
    Posterior summary per cell type + Top-20/Bottom-20 posterior membership
    probabilities + comparison with the frozen Delta ordering.
    """
    df = hpa_z[["cell_type", "rank", "delta_frozen", "delta_recomputed", "delta_abs_diff"]].copy()
    mean = pd.Series(fit["theta_mean"], index=fit["cells"])
    sd = pd.Series(fit["theta_sd"], index=fit["cells"])
    df["theta_mean"] = df["cell_type"].map(mean)
    df["theta_sd"] = df["cell_type"].map(sd)
    df["ci95_lo"] = df["theta_mean"] - Z_975 * df["theta_sd"]
    df["ci95_hi"] = df["theta_mean"] + Z_975 * df["theta_sd"]
    df["rank_theta"] = df["theta_mean"].rank(ascending=False, method="min").astype(int)

    rng = np.random.default_rng(seed)
    draws = rng.normal(fit["theta_mean"], fit["theta_sd"],
                       size=(n_draws, len(fit["cells"])))
    order = np.argsort(-draws, axis=1)  # descending
    ranks = np.empty_like(order)
    rows = np.arange(order.shape[0])[:, None]
    ranks[rows, order] = np.arange(1, order.shape[1] + 1)
    top20 = (ranks <= 20).mean(axis=0)
    bot20 = (ranks > order.shape[1] - 20).mean(axis=0)
    idx = pd.Series(np.arange(len(fit["cells"])), index=fit["cells"])
    df["p_top20"] = df["cell_type"].map(pd.Series(top20, index=fit["cells"]))
    df["p_bottom20"] = df["cell_type"].map(pd.Series(bot20, index=fit["cells"]))
    df = df.sort_values("theta_mean", ascending=False).reset_index(drop=True)
    df["rank_theta"] = np.arange(1, len(df) + 1)
    return df


def agreement_with_frozen(theta_df: pd.DataFrame) -> dict[str, Any]:
    rho, p = spearmanr(theta_df["theta_mean"], theta_df["delta_frozen"])
    top_th = set(theta_df.nsmallest(20, "rank_theta")["cell_type"])
    top_fr = set(theta_df.sort_values("delta_frozen", ascending=False).head(20)["cell_type"])
    bot_th = set(theta_df.nlargest(20, "rank_theta")["cell_type"])
    bot_fr = set(theta_df.sort_values("delta_frozen").head(20)["cell_type"])
    # delta_recomputed should equal delta_frozen (frozen definition)
    return {
        "spearman_theta_vs_frozen_delta": float(rho),
        "p": float(p),
        "top20_overlap": len(top_th & top_fr),
        "bottom20_overlap": len(bot_th & bot_fr),
        "n": int(len(theta_df)),
    }


def i2_per_cell(fit: dict[str, Any], obs: Obs) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    Cross-atlas heterogeneity per cell type from atlas-level latent-score
    estimates (GLS over the 6 genes, after removing the atlas gene shift u).

        theta_hat_{c,a} = sum_g (lam_g/sig2_g)(z - u) / sum_g lam_g^2/sig2_g
        var_{c,a}       = 1 / sum_g lam_g^2/sig2_g          (+ tau2_g/n_cells_g terms)
        Q_c             = sum_a (theta_hat_{c,a} - theta_bar)^2 / var_{c,a}; df = k - 1
        I2_c            = max(0, (Q_c - df) / Q_c)
    """
    lam, u = fit["lam"], fit["u"]
    sig2, tau2 = fit["sigma2"], fit["tau2"]
    df = obs.df.copy()
    df["g"] = obs.gene_idx
    df["a"] = obs.atlas_idx
    df["c"] = obs.cell_idx
    atlas = df[df["a"] >= 0].copy()
    out: list[dict[str, Any]] = []
    sumQ = 0.0
    sumdf = 0.0
    for cname in obs.cells:
        sub = atlas[atlas["cell"] == cname]
        if len(sub) == 0:
            continue
        rows = []
        for a in sorted(sub["atlas"].unique()):
            sa = sub[sub["atlas"] == a]
            gi = sa["g"].to_numpy()
            aidx = obs.atlases.index(a)
            val = sa["z"].to_numpy() - u[aidx, gi]
            vv = sig2[gi] + tau2[gi] / sa["n_cells"].to_numpy()
            num = float(np.sum(lam[gi] * val / vv))
            den = float(np.sum(lam[gi] ** 2 / vv))
            rows.append((a, num / den, 1.0 / den, int(sa["n_cells"].iloc[0])))
        s = np.array([r[1] for r in rows]); v = np.array([r[2] for r in rows])
        k = len(rows)
        if k == 1:
            out.append({"cell": cname, "k_atlases": 1, "s_mean": float(s[0]), "s_var": float(v[0]),
                        "I2": np.nan, "Q": np.nan, "df": 0, "atlas_list": ";"})
            continue
        w = 1.0 / v
        sbar = float(np.sum(w * s) / np.sum(w))
        Q = float(np.sum(w * (s - sbar) ** 2))
        dff = k - 1
        I2 = max(0.0, (Q - dff) / Q) if Q > 0 else 0.0
        sumQ += Q; sumdf += dff
        out.append({"cell": cname, "k_atlases": k, "s_mean": sbar, "s_var": float(1.0 / np.sum(w)),
                    "I2": float(I2), "Q": Q, "df": dff,
                    "atlas_list": ";".join(r[0] for r in rows)})
    dfout = pd.DataFrame(out)
    k2 = dfout[dfout["k_atlases"] >= 2]
    pooled = {
        "n_cells_with_k_ge_2": int(len(k2)),
        "sum_Q": float(sumQ), "sum_df": float(sumdf),
        "I2_pooled": float(max(0.0, (sumQ - sumdf) / sumQ)) if sumQ > 0 else None,
        "median_I2": float(k2["I2"].median()) if len(k2) else None,
        "mean_I2": float(k2["I2"].mean()) if len(k2) else None,
        "n_cells_I2_gt_0.5": int((k2["I2"] > 0.5).sum()) if len(k2) else 0,
    }
    return dfout, pooled


def fit_model_fixed_var(obs: "Obs", sigma2, delta2, tau2, omega2, extra_var=None,
                        theta_init=None, n_iter: int = 20000, tol: float = 1e-7):
    """Same E/M loop for theta/lambda/u but with variance components held at the
    supplied values (used for the donor-level random-effect sensitivity refit)."""
    C, A, G = obs.C, obs.A, obs.G
    theta_mean = np.zeros(C) if theta_init is None else np.asarray(theta_init, float).copy()
    theta_var = np.ones(C)
    lam = np.ones(G)
    u = np.zeros((A, G))
    var_u = np.zeros((A, G))
    sigma2 = np.asarray(sigma2, float); delta2 = np.asarray(delta2, float)
    tau2 = np.asarray(tau2, float); omega2 = np.asarray(omega2, float)
    ci, gi, ai, isat = obs.cell_idx, obs.gene_idx, obs.atlas_idx, obs.is_atlas
    z = obs.z; inv_n = 1.0 / obs.n_cells
    trace = []
    for it in range(n_iter):
        v = sigma2[gi].copy()
        v[isat] += delta2[gi[isat]]
        v[isat] += tau2[gi[isat]] * inv_n[isat]
        if extra_var is not None:
            v = v + np.asarray(extra_var, float)
        v = np.maximum(v, 1e-8)
        u_terms = _u_terms(u, obs)
        w = lam[gi] ** 2 / v
        prec = 1.0 + np.bincount(ci, weights=w, minlength=C)
        resid = z - u_terms
        num = lam[gi] * resid / v
        theta_new = np.bincount(ci, weights=num, minlength=C) / prec
        theta_var = 1.0 / prec
        delta_theta = float(np.max(np.abs(theta_new - theta_mean)))
        theta_mean = theta_new
        invv = 1.0 / v
        for g in range(G):
            m = gi == g
            lam[g] = (np.sum(invv[m] * resid[m] * theta_mean[ci[m]])
                      / np.sum(invv[m] * (theta_mean[ci[m]] ** 2 + theta_var[ci[m]])))
        for a in range(A):
            for g in range(G):
                m = (ai == a) & (gi == g)
                if not m.any():
                    continue
                pu = 1.0 / omega2[g] + np.sum(invv[m])
                u[a, g] = np.sum((z[m] - lam[g] * theta_mean[ci[m]]) * invv[m]) / pu
                var_u[a, g] = 1.0 / pu
        trace.append(delta_theta)
        if delta_theta < tol and it > 5:
            break
    return {"theta_mean": theta_mean, "theta_sd": np.sqrt(theta_var),
            "lam": lam, "u": u, "var_u": var_u,
            "sigma2": sigma2, "delta2": delta2, "tau2": tau2, "omega2": omega2,
            "cells": obs.cells, "atlases": obs.atlases, "genes": obs.genes,
            "n_iter": it + 1, "trace_tail": trace[-5:], "converged": bool(delta_theta < tol)}
