# -*- coding: utf-8 -*-
import csv, json, os, collections, statistics
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
res = json.load(open(os.path.join(BASE,"s5_results.json"), encoding="utf-8"))
mr = list(csv.DictReader(open(os.path.join(BASE,"s5_panel_member_ranks.tsv"), encoding="utf-8"), delimiter="\t"))
st = list(csv.DictReader(open(os.path.join(BASE,"s5_screen_level_stats.tsv"), encoding="utf-8"), delimiter="\t"))

# per-member summary across screens
summary = []
for setname, cov in res["member_coverage"].items():
    for gene, info in cov["per_member"].items():
        rs = [r for r in mr if r["gene_set"]==setname and r["gene"]==gene and r["present_in_library"]=="True"]
        pcts = [float(r["rank_pct"]) for r in rs]
        reps = [float(r["replication_pct_or_value"]) for r in rs]
        ranks = [int(r["rank"]) for r in rs]
        in30 = sum(1 for e in st if e["gene_set"]==setname and e["status"]=="TESTED" and gene in (e["top30_hits"] or "").split("|"))
        summary.append({"gene_set":setname, "gene":gene,
            "n_screens_present": len(rs), "n_screens_absent": 23-len(rs),
            "median_rank_pct": round(statistics.median(pcts),4) if pcts else "",
            "mean_rank_pct": round(statistics.mean(pcts),4) if pcts else "",
            "min_rank": min(ranks) if ranks else "", "max_rank": max(ranks) if ranks else "",
            "median_replication": round(statistics.median(reps),2) if reps else "",
            "n_times_in_top30": in30,
            "absent_in_screens": ";".join(sorted(set(r["screen_key"] for r in mr if r["gene_set"]==setname and r["gene"]==gene and r["present_in_library"]=="False")))})
with open(os.path.join(BASE,"s5_member_summary.tsv"),"w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f, fieldnames=list(summary[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(summary)

print("%-14s %-8s %5s %8s %8s %7s %6s" % ("set","gene","nScr","medRank%","meanRk%","minRank","inTop30"))
for s in sorted(summary, key=lambda x:(x["gene_set"], -(float(x["median_rank_pct"]) if x["median_rank_pct"]!="" else -1))):
    print("%-14s %-8s %5d %8s %8s %7s %6s" % (s["gene_set"], s["gene"], s["n_screens_present"], s["median_rank_pct"], s["mean_rank_pct"], s["min_rank"], s["n_times_in_top30"]))

# top-30 hit tallies (ISG17_FROZEN)
tally = collections.Counter()
for e in st:
    if e["gene_set"]=="ISG17_FROZEN" and e["top30_hits"]:
        for g in e["top30_hits"].split("|"): tally[g]+=1
print("\ntop-30 hit tally (ISG17_FROZEN, 57 hits across 23 screens):")
for g,c in tally.most_common(): print("   %-8s %d" % (g,c))
# background top-30 composition: which genes dominate
bg=collections.Counter()
for e in st:
    if e["gene_set"]=="ISG17_FROZEN" and e["top30_hits"]:
        pass
print("\nabsent members (ISG17_FROZEN):", {s["gene"]:s["n_screens_absent"] for s in summary if s["gene_set"]=="ISG17_FROZEN" and s["n_screens_absent"]>0})
print("absent members (ISG17_ALT):", {s["gene"]:s["n_screens_absent"] for s in summary if s["gene_set"]=="ISG17_ALT" and s["n_screens_absent"]>0})
print("absent members (DELTA6):", {s["gene"]:s["n_screens_absent"] for s in summary if s["gene_set"]=="DELTA6" and s["n_screens_absent"]>0})
# z-score orientation check: is z monotonically related to replication?
print("\ncorrelation replication vs z (all rows pooled): cannot be computed across screens; per-screen examples:")
for sk in ["S2011_T2_HCV_Huh-7.5_cells","S2014_T1_VV"]:
    xs=[(float(r["replication_pct_or_value"]), float(r["z_score"])) for r in
        csv.DictReader(open(os.path.join(BASE,"s5_long_all.tsv"),encoding="utf-8"),delimiter="\t") if r["screen_key"]==sk]
    xs.sort()
    print("  ", sk, "first", xs[:2], "last", xs[-2:], "n", len(xs))
