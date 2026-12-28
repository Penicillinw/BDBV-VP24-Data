# -*- coding: utf-8 -*-
"""S5 extra robustness: leave-one-member-out, 2011 vs 2014 strata, pooled top-tail hypergeometric."""
import csv, json, os, collections, math
import numpy as np
from scipy import stats
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
ISG17_FROZEN = ["ISG15","MX1","MX2","OAS1","OAS2","IFIT1","IFIT2","IFIT3","BST2","RSAD2","USP18","STAT1","IRF7","IFI27","IFI6","DDX58","IFIH1"]
ISG17_ALT = ["ISG15","MX1","MX2","OAS1","OAS2","OAS3","OASL","IFIT1","IFIT2","IFIT3","IFITM1","IFITM3","RSAD2","IFI44","IFI44L","STAT1","DDX58"]
DELTA6 = ["IFNAR1","IFNAR2","IFNLR1","IL10RB","ISG15","MX1"]
rows=list(csv.DictReader(open(os.path.join(BASE,"s5_long_all.tsv"),encoding="utf-8"),delimiter="\t"))
for r in rows:
    r["rank"]=int(r["rank"]); r["rep"]=float(r["replication_pct_or_value"])
by=collections.defaultdict(list)
for r in rows: by[r["screen_key"]].append(r)
def gene_level(rr):
    g=collections.defaultdict(list)
    for r in rr:
        if r["gene"] and r["is_control_construct"]!="True": g[r["gene"]].append(r)
    return {k:sorted(v,key=lambda x:x["rank"])[0] for k,v in g.items()}
def auc(setv, bgv):
    a=np.asarray(setv)[:,None]; b=np.asarray(bgv)[None,:]
    return float(((a<b).sum()+0.5*(a==b).sum())/(a.shape[0]*b.shape[1]))
out={"leave_one_out":{}, "strata_2011_vs_2014":{}, "pooled_top_tail":{}}
for name, members in [("ISG17_FROZEN",ISG17_FROZEN),("ISG17_ALT",ISG17_ALT),("DELTA6",DELTA6)]:
    loo={}
    for drop in members:
        keep=[m for m in members if m!=drop]
        aucs=[]
        for sk in by:
            gl=gene_level(by[sk]); uni=sorted(gl)
            sv=[gl[g]["rep"] for g in uni if g in keep]; bv=[gl[g]["rep"] for g in uni if g not in keep]
            if len(sv)==0: continue
            aucs.append(auc(sv,bv))
        loo[("drop:"+drop)]={"n_screens":len(aucs),"mean_auc":round(float(np.mean(aucs)),6)}
    aucs=[]
    for sk in by:
        gl=gene_level(by[sk]); uni=sorted(gl)
        sv=[gl[g]["rep"] for g in uni if g in members]; bv=[gl[g]["rep"] for g in uni if g not in members]
        aucs.append(auc(sv,bv))
    loo["ALL"]={"n_screens":len(aucs),"mean_auc":round(float(np.mean(aucs)),6)}
    out["leave_one_out"][name]=loo
    # strata
    for label, pref in [("2011","S2011"),("2014","S2014")]:
        a=[auc([gl["rep"] for g,gl in gene_level(by[sk]).items() if g in members],
               [gl["rep"] for g,gl in gene_level(by[sk]).items() if g not in members])
           for sk in by if sk.startswith(pref)]
        out["strata_2011_vs_2014"].setdefault(name,{})[label]={"n_screens":len(a),"mean_auc":round(float(np.mean(a)),6),
            "n_auc_gt_0.5":int(sum(1 for x in a if x>0.5))}
    # pooled top-tail hypergeometric over (gene,screen) units
    M=sum(len(gene_level(by[sk])) for sk in by)
    N=sum(sum(1 for g in gene_level(by[sk]) if g in members) for sk in by)
    nslots=30*len(by)
    hits=0
    for sk in by:
        gl=gene_level(by[sk]); uni=sorted(gl, key=lambda g: gl[g]["rank"])
        hits+=sum(1 for g in uni[:30] if g in members)
    out["pooled_top_tail"][name]={"M_units":M,"n_set_units":N,"n_top30_slots":nslots,
        "hits":hits,"expected":round(nslots*N/M,3),
        "hypergeom_p_enrich": float(stats.hypergeom.sf(hits-1, M, nslots, N)),
        "note":"(gene,screen) units not independent; descriptive"}
res=json.load(open(os.path.join(BASE,"s5_results.json"),encoding="utf-8"))
res["robustness_extra"]=out
json.dump(res, open(os.path.join(BASE,"s5_results.json"),"w",encoding="utf-8"), ensure_ascii=False, indent=2, default=float)

for name in out["leave_one_out"]:
    loo=out["leave_one_out"][name]; base=loo["ALL"]["mean_auc"]
    print("%s ALL mean AUC=%.4f" % (name, base))
    deltas=sorted(((k, v["mean_auc"], v["mean_auc"]-base) for k,v in loo.items() if k!="ALL"), key=lambda x:-x[2])
    for k,mv,d in deltas[:4]: print("    %-14s %.4f  (%+0.4f)" % (k,mv,d))
    print("    ... least: %-14s %.4f (%+0.4f)" % (deltas[-1][0], deltas[-1][1], deltas[-1][2]))
print()
for name, d in out["strata_2011_vs_2014"].items():
    print("%-14s 2011: n=%d AUC=%.3f (>0.5 %d) | 2014: n=%d AUC=%.3f (>0.5 %d)" % (name,
        d["2011"]["n_screens"], d["2011"]["mean_auc"], d["2011"]["n_auc_gt_0.5"],
        d["2014"]["n_screens"], d["2014"]["mean_auc"], d["2014"]["n_auc_gt_0.5"]))
print()
for name,d in out["pooled_top_tail"].items():
    print("%-14s units=%d set=%d slots=%d hits=%d exp=%.1f p=%.4g" % (name, d["M_units"], d["n_set_units"],
        d["n_top30_slots"], d["hits"], d["expected"], d["hypergeom_p_enrich"]))
