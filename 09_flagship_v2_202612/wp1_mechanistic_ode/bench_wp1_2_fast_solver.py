#!/usr/bin/env python3
"""WP1.2 solver validation & benchmark: fast Newton QSS vs frozen WP1.1 QSS."""
import importlib
import json
import sys
import time

sys.path.insert(0, r"<WORKSPACE>\analysis\flagship_v2_20261219\wp1_mechanistic_ode")
import wp1_1_ode_model as w1  # noqa: E402

m2 = importlib.import_module("wp1_2_model")

p = w1.ModelParams()
profiles, audit = w1.load_hpa_cell_profiles(p)
cell = next(c for c in profiles if c.cell_type == "enterocytes")

t0 = time.time()
r_ref = w1.solve_qss_ode(cell, "bdbv", p, rtol=1e-10, atol=1e-12)
t_ref = time.time() - t0
t0 = time.time()
r_fast = m2.solve_qss_fast(cell, "bdbv", p, rtol=1e-10, atol=1e-12)
t_fast = time.time() - t0
print(f"ref L={r_ref['L_isg']:.10f} fast L={r_fast['L_isg']:.10f} reldiff={abs(r_ref['L_isg']-r_fast['L_isg'])/r_ref['L_isg']:.3e}")
print(f"times ref={t_ref:.3f}s fast={t_fast:.4f}s")

for rtol, atol in [(1e-8, 1e-10), (1e-6, 1e-8), (1e-10, 1e-12)]:
    t0 = time.time()
    for _ in range(5):
        m2.solve_qss_fast(cell, "bdbv", p, rtol=rtol, atol=atol, n_eval=73)
    print(f"rtol={rtol} per-solve={((time.time()-t0)/5):.4f}s")

mx = 0.0
cells = profiles[::8]
t0 = time.time()
for c in cells:
    for v in ["mock", "ebov", "bdbv"]:
        a = w1.solve_qss_ode(c, v, p, rtol=1e-10, atol=1e-12)
        b = m2.solve_qss_fast(c, v, p, rtol=1e-10, atol=1e-12)
        mx = max(mx, abs(a["L_isg"] - b["L_isg"]) / max(a["L_isg"], 1e-12))
print(f"n_cells={len(cells)} max_rel_diff_L_isg={mx:.3e} elapsed={time.time()-t0:.1f}s")

# Validate receptor variant loader reproduces WP1.1 nominal exactly
prof2, audit2 = m2.load_hpa_cell_profiles_variant(p, "sqrt")
max_cell_diff = 0.0
for a, b in zip(profiles, prof2):
    assert a.cell_type == b.cell_type
    for f in ["r_i", "r_iii", "g_base", "stat1_tot_nM", "kpna_axis_z", "delta_frozen"]:
        max_cell_diff = max(max_cell_diff, abs(getattr(a, f) - getattr(b, f)))
    max_cell_diff = max(max_cell_diff, max(abs(x - y) for x, y in zip(a.kpna_tot_nM, b.kpna_tot_nM)))
print(f"sqrt variant max cell-profile diff vs WP1.1 = {max_cell_diff:.3e}")

# benchmark full pipeline on median cell (3 viruses) at production tolerances
med = m2.make_median_cell(profiles)
t0 = time.time()
for _ in range(5):
    m2.delta_r_of(med, p, rtol=1e-8, atol=1e-10, n_eval=73)
print(f"delta_r_of (3 solves, rtol 1e-8, n_eval 73, median cell) = {(time.time()-t0)/5:.4f}s")

out = {
    "ref_vs_fast_reldiff": abs(r_ref["L_isg"] - r_fast["L_isg"]) / r_ref["L_isg"],
    "time_ref_s": t_ref,
    "time_fast_s": t_fast,
    "max_rel_diff_subset20": mx,
    "sqrt_variant_max_diff": max_cell_diff,
    "median_cell": {
        "r_i": med.r_i, "r_iii": med.r_iii, "g_base": med.g_base,
        "kpna_tot_nM": med.kpna_tot_nM, "stat1_tot_nM": med.stat1_tot_nM,
    },
}
print(json.dumps(out, indent=2))
