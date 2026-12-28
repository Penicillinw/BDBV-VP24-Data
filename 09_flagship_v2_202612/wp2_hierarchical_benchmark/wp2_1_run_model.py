#!/usr/bin/env python3
"""
WP2.1 main run: hierarchical latent IFN-tone model -> posterior tables + summary.
Reproducible, deterministic (seed 20261220 for posterior membership sampling).
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp2_1_common as C  # noqa: E402
import wp2_1_model as M  # noqa: E402

OUT = C.OUTDIR


def main() -> int:
    obs_df = pd.read_csv(OUT / "wp2_1_obs_long.tsv", sep="\t")
    obs = M.Obs(obs_df)
    hz = pd.read_csv(OUT / "wp2_1_hpa_gene_z.tsv", sep="\t")
    init = (hz.set_index("cell_type").loc[obs.cells, "delta_frozen"].to_numpy()
            - hz["delta_frozen"].mean()) / hz["delta_frozen"].std(ddof=0)

    fit = M.fit_model(obs, n_iter=30000, tol=1e-7, theta_init=init, verbose=False)
    th = M.theta_summary(fit, hz, n_draws=20000, seed=C.SEED)
    th.to_csv(OUT / "wp2_1_theta_posterior_154.tsv", sep="\t", index=False, float_format="%.8g")

    i2df, i2pool = M.i2_per_cell(fit, obs)
    i2df.to_csv(OUT / "wp2_1_i2_per_cell.tsv", sep="\t", index=False, float_format="%.8g")

    agree = M.agreement_with_frozen(th)
    summ = {
        "wp": "WP2.1", "model": "z_{c,a,g} = lambda_g*theta_c + u_{a,g} + eps; "
        "theta~N(0,1); u~N(0,omega_g^2); Var(eps)=sigma_g^2 + delta_g^2*1[atlas] + tau_g^2/n_cells "
        "(production fit; donor-level sensitivity separate)",
        "seed": C.SEED,
        "n_obs": int(len(obs_df)), "n_cells": obs.C, "n_atlases": obs.A, "n_genes": obs.G,
        "n_atlas_obs": int(obs.is_atlas.sum()),
        "fit": {"n_iter": fit["n_iter"], "converged": fit["converged"],
                "dtheta_tail": fit["trace_tail"]},
        "hyper": {"lam": dict(zip(M_GENES := obs.genes, map(float, fit["lam"]))),
                  "sigma2": dict(zip(obs.genes, map(float, fit["sigma2"]))),
                  "delta2": dict(zip(obs.genes, map(float, fit["delta2"]))),
                  "tau2": dict(zip(obs.genes, map(float, fit["tau2"]))),
                  "omega2": dict(zip(obs.genes, map(float, fit["omega2"])))},
        "theta": {"mean": float(th["theta_mean"].mean()), "sd": float(th["theta_mean"].std(ddof=1)),
                  "min": float(th["theta_mean"].min()), "max": float(th["theta_mean"].max()),
                  "median_ci_width": float((th["ci95_hi"] - th["ci95_lo"]).median()),
                  "theta_sd_median": float(th["theta_sd"].median())},
        "agreement_with_frozen_delta": agree,
        "i2": i2pool,
        "top10_theta": th.head(10)[["cell_type", "theta_mean", "delta_frozen", "rank_theta", "p_top20"]].to_dict("records"),
        "bottom10_theta": th.tail(10)[["cell_type", "theta_mean", "delta_frozen", "rank_theta", "p_bottom20"]].to_dict("records"),
        "inputs": {
            "obs_long": "wp2_1_obs_long.tsv",
            "hpa_gene_z": "wp2_1_hpa_gene_z.tsv",
            "pair_gene_z": "wp2_1_pair_gene_z.tsv",
        },
    }
    (OUT / "wp2_1_model_summary.json").write_text(json.dumps(summ, ensure_ascii=False, indent=2), encoding="utf-8")
    print("converged:", fit["converged"], "iters:", fit["n_iter"])
    print("lam:", np.round(fit["lam"], 4))
    print("agreement:", agree)
    print("I2:", i2pool)
    print("wrote wp2_1_theta_posterior_154.tsv / wp2_1_i2_per_cell.tsv / wp2_1_model_summary.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
