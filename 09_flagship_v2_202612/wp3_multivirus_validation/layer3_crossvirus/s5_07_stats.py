# -*- coding: utf-8 -*-
"""S5 (step 3): exploratory enrichment of ISG17 / DELTA6 members among strong antiviral hits
in the Schoggins 2011/2014 cross-virus ISG overexpression screens.
Exploratory only (S5); NOT part of the m=9 confirmatory family.
"""
import csv, json, os, math, zlib, collections
import numpy as np
from scipy import stats

BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
SEED = 20261220
B = 10000
TOP_N = 30

ISG17_FROZEN = ["ISG15","MX1","MX2","OAS1","OAS2","IFIT1","IFIT2","IFIT3","BST2","RSAD2","USP18",
                "STAT1","IRF7","IFI27","IFI6","DDX58","IFIH1"]
ISG17_ALT = ["ISG15","MX1","MX2","OAS1","OAS2","OAS3","OASL","IFIT1","IFIT2","IFIT3","IFITM1","IFITM3",
             "RSAD2","IFI44","IFI44L","STAT1","DDX58"]
DELTA6 = ["IFNAR1","IFNAR2","IFNLR1","IL10RB","ISG15","MX1"]
SETS = [("ISG17_FROZEN", ISG17_FROZEN, "prereg v1.0 frozen definition (WP3_PREREGISTRATION_PLAN_v1_0.md S1)"),
        ("ISG17_ALT", ISG17_ALT, "alternative 17-gene list supplied in the task brief (S5 request); reported as sensitivity"),
        ("DELTA6", DELTA6, "frozen DELTA6 (VJ v2 Eq.1)")]
CONTROL_RE_STUB = None

rows = list(csv.DictReader(open(os.path.join(BASE,"s5_long_all.tsv"), encoding="utf-8"), delimiter="\t"))
for r in rows:
    r["rank"] = int(r["rank"]); r["rep"] = float(r["replication_pct_or_value"]); r["z"] = float(r["z_score"])
    r["library_n"] = int(r["library_n"])
    r["is_control"] = r["is_control_construct"] == "True"

by_screen = collections.defaultdict(list)
for r in rows: by_screen[r["screen_key"]].append(r)
screens = sorted(by_screen)

def gene_level(rr, rule="best"):
    """one record per gene symbol; rule best=min rank, worst=max rank"""
    g = collections.defaultdict(list)
    for r in rr:
        if r["gene"]: g[r["gene"]].append(r)
    out = {}
    for k, v in g.items():
        v = sorted(v, key=lambda x: x["rank"])
        out[k] = v[0] if rule == "best" else v[-1]
    return out

def auc_stronger(vals_set, vals_bg):
    """AUC = P(panel member value < random background value) + 0.5*ties.
    >0.5 means panel members are stronger inhibitors (lower replication)."""
    a = np.asarray(vals_set)[:, None]; b = np.asarray(vals_bg)[None, :]
    return float(((a < b).sum() + 0.5*(a == b).sum()) / (a.shape[0]*b.shape[1]))

def bh(pvals):
    m = len(pvals); order = sorted(range(m), key=lambda i: pvals[i]); q = [0.0]*m; prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank-1]; val = min(prev, pvals[i]*m/rank); q[i] = val; prev = val
    return q

def perm_test(values, mask, rng, B=B):
    """two-sided permutation test on mean difference (set vs rest), fixed seed"""
    obs = values[mask].mean() - values[~mask].mean()
    n1 = int(mask.sum()); N = len(values)
    cnt = 0
    for _ in range(B):
        idx = rng.choice(N, size=n1, replace=False)
        d = values[idx].mean() - (values.sum()-values[idx].sum())/(N-n1)
        if abs(d) >= abs(obs) - 1e-12: cnt += 1
    return obs, (cnt+1)/(B+1)

res = {"meta": {"seed": SEED, "permutations": B, "top_n": TOP_N,
                "units": "gene-level (one record per gene symbol per screen)",
                "primary_dedup_rule": "best occurrence (lowest rank / lowest replication) applied identically to panel members and to the background library",
                "sensitivity_rules": ["worst occurrence (highest rank)", "drop all duplicated gene symbols from foreground AND background"],
                "background": "all gene symbols reported in that screen table, excluding control constructs (Fluc/Gluc)",
                "direction": "lower rank / lower replication = stronger inhibition of virus replication; enrichment among strong inhibitors means AUC > 0.5",
                "scope": "EXPLORATORY S5 only - not part of the m=9 confirmatory BH family"},
       "screen_stats": [], "summary": {}, "member_coverage": {}, "member_ranks": []}

# ---------- primary analysis per screen x set ----------
recs_all = []
for sk in screens:
    rr = by_screen[sk]
    gl = gene_level(rr, "best")
    universe = sorted([g for g in gl if not gl[g]["is_control"]])
    vals = np.array([gl[g]["rep"] for g in universe])
    ranks = np.array([gl[g]["rank"] for g in universe], dtype=float)
    doc_order = np.argsort(ranks, kind="mergesort")   # published ranking order (strongest inhibitors first)
    n_N = len(universe)
    virus = rr[0]["virus"]; paper = rr[0]["paper"]; tid = rr[0]["table_id"]
    for setname, members, src in SETS:
        present = [m for m in members if m in gl]
        mask = np.array([g in members for g in universe])
        n1 = int(mask.sum())
        entry = {"screen_key": sk, "paper": paper, "table_id": rr[0]["table_id"], "virus": virus,
                 "cell_line": rr[0]["cell_line"], "timepoint": rr[0]["timepoint"],
                 "gene_set": setname, "set_size": len(members), "n_in_screen": n1,
                 "n_universe": n_N, "n_background": n_N - n1}
        if n1 == 0:
            entry.update({"status": "NOT_TESTABLE_NO_MEMBER_IN_LIBRARY"}); recs_all.append(entry); continue
        # MWU on replication values (two-sided + one-sided enrichment = set lower)
        u2 = stats.mannwhitneyu(vals[mask], vals[~mask], alternative="two-sided", method="asymptotic")
        u1 = stats.mannwhitneyu(vals[mask], vals[~mask], alternative="less", method="asymptotic")
        # NOTE: scipy returns U for the "x > y" side; AUC in the enrichment direction is 1-U/(n1*n0)
        auc = auc_stronger(vals[mask], vals[~mask])
        auc_from_U = 1.0 - float(u2.statistic) / (n1 * (n_N - n1))
        assert abs(auc - auc_from_U) < 1e-9, (auc, auc_from_U)
        rr_bis = 2*auc - 1
        rng = np.random.default_rng(SEED + (zlib.crc32(("%s|%s" % (sk, setname)).encode()) % 100000))
        obs_d, perm_p = perm_test(vals, mask, rng)
        # top-N hits by replication value (ties broken by table order = rank)
        top_idx = set(doc_order[:TOP_N].tolist())
        top_hits = [universe[i] for i in top_idx if mask[i]]
        exp_hits = TOP_N * n1 / n_N
        hyp_p = stats.hypergeom.sf(len(top_hits)-1, n_N, TOP_N, n1) if n1 > 0 else float("nan")
        top10 = max(1, int(round(0.10 * n_N)))
        idx10 = set(doc_order[:top10].tolist())
        hits10 = [universe[i] for i in idx10 if mask[i]]
        hyp10 = stats.hypergeom.sf(len(hits10)-1, n_N, top10, n1)
        entry.update({
            "status": "TESTED",
            "n_set_in_top10pct": len(hits10), "top10pct_n": top10,
            "expected_in_top10pct": round(top10*n1/n_N, 3),
            "top10pct_hypergeom_p_enrich": float(hyp10),
            "top10pct_hits": "|".join(sorted(hits10)),
            "n_set_in_top30": len(top_hits), "expected_in_top30": round(exp_hits, 3),
            "top30_hypergeom_p_enrich": float(hyp_p), "top30_hits": "|".join(sorted(top_hits)),
            "auc": round(float(auc), 6), "rank_biserial_r": round(float(rr_bis), 6),
            "mean_rep_set": round(float(vals[mask].mean()), 4), "mean_rep_background": round(float(vals[~mask].mean()), 4),
            "median_rep_set": round(float(np.median(vals[mask])), 4),
            "median_rep_background": round(float(np.median(vals[~mask])), 4),
            "mean_rank_set": round(float(ranks[mask].mean()), 3),
            "mean_rank_background": round(float(ranks[~mask].mean()), 3),
            "p_mwu_two_sided": float(u2.pvalue), "p_mwu_one_sided_enrich": float(u1.pvalue),
            "perm_mean_diff_rep": round(float(obs_d), 4), "p_perm_two_sided": float(perm_p),
            "members_present": "|".join(present),
            "members_absent": "|".join([m for m in members if m not in gl]),
        })
        recs_all.append(entry)

# ---------- BH within each gene-set family (per-screen tests) ----------
for setname, _, _ in SETS:
    idx = [i for i, e in enumerate(recs_all) if e["gene_set"] == setname and e.get("status") == "TESTED"]
    for key, qkey in [("p_mwu_two_sided","q_bh_mwu_two_sided"), ("p_mwu_one_sided_enrich","q_bh_mwu_one_sided"),
                      ("p_perm_two_sided","q_bh_perm_two_sided"), ("top30_hypergeom_p_enrich","q_bh_top30"),
                      ("top10pct_hypergeom_p_enrich","q_bh_top10pct")]:
        pv = [recs_all[i][key] for i in idx]
        qq = bh(pv)
        for i, q in zip(idx, qq): recs_all[i][qkey] = float(q)
    res["summary"].setdefault(setname, {})["bh_family_size"] = len(idx)

res["screen_stats"] = recs_all

# ---------- per-member coverage + per-member ranks ----------
cov = {}
for setname, members, src in SETS:
    cov[setname] = {"definition_source": src, "members": members, "n_members": len(members),
                    "per_member": {}}
    for m in members:
        scr = sorted([e["screen_key"] for e in recs_all if e["gene_set"] == setname and e.get("status")=="TESTED"
                      and m in e["members_present"].split("|")])
        cov[setname]["per_member"][m] = {"n_screens_present": len(scr), "screens_present": scr}
    res["member_coverage"] = cov

member_long = []
for setname, members, src in SETS:
    for sk in screens:
        rr = by_screen[sk]
        gl = gene_level(rr, "best")
        for m in members:
            present = m in gl
            rec = {"gene": m, "gene_set": setname, "screen_key": sk, "paper": rr[0]["paper"],
                   "table_id": rr[0]["table_id"], "virus": rr[0]["virus"],
                   "cell_line": rr[0]["cell_line"], "timepoint": rr[0]["timepoint"],
                   "present_in_library": present}
            if present:
                r0 = gl[m]
                rec.update({"rank": r0["rank"], "replication_pct_or_value": r0["replication_pct_or_value"],
                            "z_score": r0["z_score"], "library_n": r0["library_n"],
                            "rank_pct": round(r0["rank"]/r0["library_n"], 6),
                            "n_occurrences": sum(1 for x in rr if x["gene"] == m)})
            member_long.append(rec)
res["member_ranks"] = member_long

# ---------- summary across screens ----------
def summarize(setname):
    ents = [e for e in recs_all if e["gene_set"] == setname and e.get("status") == "TESTED"]
    aucs = np.array([e["auc"] for e in ents])
    q2 = np.array([e["q_bh_mwu_two_sided"] for e in ents])
    p1 = np.array([e["p_mwu_one_sided_enrich"] for e in ents])
    p2 = np.array([e["p_mwu_two_sided"] for e in ents])
    z = np.array([stats.norm.isf(p) for p in p1])  # one-sided z in enrichment direction
    stouffer_z = z.sum()/math.sqrt(len(z))
    out = {"n_screens_tested": len(ents), "n_members_mean_in_screen": round(float(np.mean([e["n_in_screen"] for e in ents])), 3),
           "mean_auc": round(float(aucs.mean()), 6), "median_auc": round(float(np.median(aucs)), 6),
           "min_auc": round(float(aucs.min()), 6), "max_auc": round(float(aucs.max()), 6),
           "n_screens_auc_gt_0.5": int((aucs > 0.5).sum()),
           "sign_test_p_two_sided": float(stats.binomtest(int((aucs>0.5).sum()), len(aucs), 0.5, alternative="two-sided").pvalue),
           "n_screens_q_bh_two_sided_lt_0.05": int((q2 < 0.05).sum()),
           "n_screens_q_bh_one_sided_lt_0.05": int((np.array([e["q_bh_mwu_one_sided"] for e in ents]) < 0.05).sum()),
           "n_screens_p_two_sided_lt_0.05": int((p2 < 0.05).sum()),
           "stouffer_z_one_sided": round(float(stouffer_z), 4),
           "stouffer_p_two_sided": float(2*stats.norm.sf(abs(stouffer_z))),
           "stouffer_note": "screens share the same ISG library and are NOT independent; treat as descriptive",
           "total_top30_hits": int(sum(e["n_set_in_top30"] for e in ents)),
           "expected_top30_hits": round(float(sum(e["expected_in_top30"] for e in ents)), 3),
           "n_screens_top30_q_lt_0.05": int(sum(1 for e in ents if e.get("q_bh_top30", 1) < 0.05)),
           "total_top10pct_hits": int(sum(e["n_set_in_top10pct"] for e in ents)),
           "expected_top10pct_hits": round(float(sum(e["expected_in_top10pct"] for e in ents)), 3),
           "n_screens_top10pct_q_lt_0.05": int(sum(1 for e in ents if e.get("q_bh_top10pct", 1) < 0.05)),
           }
    return out
res["summary_overall"] = {s: summarize(s) for s, _, _ in SETS}

# ---------- pooled (descriptive, non-independent) ----------
pooled = {}
for setname, members, src in SETS:
    v_all, m_all = [], []
    for sk in screens:
        gl = gene_level(by_screen[sk], "best")
        uni = sorted([g for g in gl if not gl[g]["is_control"]])
        reps = np.array([gl[g]["rep"] for g in uni])
        pct = stats.rankdata(reps, method="average")/len(reps)
        for g, p in zip(uni, pct):
            v_all.append(p); m_all.append(g in members)
    v_all = np.array(v_all); m_all = np.array(m_all)
    U = stats.mannwhitneyu(v_all[m_all], v_all[~m_all], alternative="two-sided")
    auc = auc_stronger(v_all[m_all], v_all[~m_all])
    pooled[setname] = {"n_units": int(len(v_all)), "n_set_units": int(m_all.sum()),
                       "auc_pooled_percentile": round(float(auc), 6),
                       "p_mwu_two_sided_pooled": float(U.pvalue),
                       "note": "pooled across 23 screens; (gene,screen) units are NOT independent (same library re-screened) - descriptive only"}
res["pooled_descriptive"] = pooled

# ---------- sensitivity analyses (worst occurrence; drop duplicates) ----------
sens = {}
for tag in ["worst", "drop_dup"]:
    sens[tag] = {}
    for setname, members, src in SETS:
        aucs=[]; ps=[]
        for sk in screens:
            rr = by_screen[sk]
            gl = gene_level(rr, "worst") if tag == "worst" else gene_level(rr, "best")
            if tag == "drop_dup":
                cnt = collections.Counter(r["gene"] for r in rr if r["gene"])
                keep = {g for g, c in cnt.items() if c == 1}
            else:
                keep = set(gl)
            uni = sorted([g for g in gl if g in keep and not gl[g]["is_control"]])
            vals = np.array([gl[g]["rep"] for g in uni])
            mask = np.array([g in members for g in uni])
            n1 = int(mask.sum())
            if n1 == 0 or n1 == len(uni): continue
            U = stats.mannwhitneyu(vals[mask], vals[~mask], alternative="two-sided")
            aucs.append(auc_stronger(vals[mask], vals[~mask])); ps.append(float(U.pvalue))
        sens[tag][setname] = {"n_screens": len(aucs), "mean_auc": round(float(np.mean(aucs)), 6) if aucs else None,
                              "n_screens_auc_gt_0.5": int(sum(1 for a in aucs if a > 0.5)),
                              "n_screens_p_two_sided_lt_0.05": int(sum(1 for p in ps if p < 0.05)),
                              "min_p_two_sided": float(min(ps)) if ps else None}
res["sensitivity"] = sens

with open(os.path.join(BASE,"s5_results.json"), "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2, default=float)

# ---------- TSV outputs ----------
cols = ["screen_key","paper","table_id","virus","cell_line","timepoint","gene_set","set_size","n_in_screen",
        "n_universe","n_background","auc","rank_biserial_r","mean_rep_set","mean_rep_background",
        "median_rep_set","median_rep_background","mean_rank_set","mean_rank_background",
        "p_mwu_two_sided","p_mwu_one_sided_enrich","q_bh_mwu_two_sided","q_bh_mwu_one_sided",
        "perm_mean_diff_rep","p_perm_two_sided","q_bh_perm_two_sided",
        "n_set_in_top30","expected_in_top30","top30_hypergeom_p_enrich","q_bh_top30","top30_hits",
        "n_set_in_top10pct","top10pct_n","expected_in_top10pct","top10pct_hypergeom_p_enrich","q_bh_top10pct","top10pct_hits",
        "members_present","members_absent","status"]
with open(os.path.join(BASE,"s5_screen_level_stats.tsv"),"w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=cols,delimiter="\t",extrasaction="ignore"); w.writeheader()
    for e in recs_all: w.writerow(e)

mcols = ["gene","gene_set","screen_key","paper","table_id","virus","cell_line","timepoint",
         "present_in_library","n_occurrences","rank","replication_pct_or_value","z_score","library_n","rank_pct"]
with open(os.path.join(BASE,"s5_panel_member_ranks.tsv"),"w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=mcols,delimiter="\t",extrasaction="ignore"); w.writeheader()
    for e in member_long: w.writerow(e)

# summary table
with open(os.path.join(BASE,"s5_summary.tsv"),"w",newline="",encoding="utf-8") as f:
    keys=["n_screens_tested","n_members_mean_in_screen","mean_auc","median_auc","min_auc","max_auc",
          "n_screens_auc_gt_0.5","sign_test_p_two_sided","n_screens_p_two_sided_lt_0.05",
          "n_screens_q_bh_two_sided_lt_0.05","n_screens_q_bh_one_sided_lt_0.05","stouffer_z_one_sided",
          "stouffer_p_two_sided","total_top30_hits","expected_top30_hits","n_screens_top30_q_lt_0.05"]
    w=csv.writer(f,delimiter="\t"); w.writerow(["gene_set"]+keys)
    for s,_,_ in SETS:
        w.writerow([s]+[res["summary_overall"][s].get(k,"") for k in keys])

print("=== summary ===")
for s,_,_ in SETS:
    o=res["summary_overall"][s]
    print("%-14s screens=%d n_set=%s meanAUC=%.4f median=%.4f AUC>0.5: %d/%d sign_p=%.3g | p2<0.05:%d q2<0.05:%d q1<0.05:%d | stouffer z=%.3f p=%.3g | top30 %d vs exp %.1f" % (
        s, o["n_screens_tested"], o["n_members_mean_in_screen"], o["mean_auc"], o["median_auc"],
        o["n_screens_auc_gt_0.5"], o["n_screens_tested"], o["sign_test_p_two_sided"],
        o["n_screens_p_two_sided_lt_0.05"], o["n_screens_q_bh_two_sided_lt_0.05"],
        o["n_screens_q_bh_one_sided_lt_0.05"], o["stouffer_z_one_sided"], o["stouffer_p_two_sided"],
        o["total_top30_hits"], o["expected_top30_hits"]))
print("pooled:", json.dumps({k: {kk:vv for kk,vv in v.items() if kk!="note"} for k,v in pooled.items()}, ensure_ascii=False))
print("sens:", json.dumps(sens, ensure_ascii=False))
print("wrote s5_results.json / s5_screen_level_stats.tsv / s5_panel_member_ranks.tsv / s5_summary.tsv")
