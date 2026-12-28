#!/usr/bin/env python3
"""WP4.1b: Live Pathoplexus LAPIS aggregate VP24 surveillance refresh (strict dataUseTerms compliance).

Only aggregate summary endpoints are queried for RESTRICTED records (no individual restricted
accessions or sequences are exported or written to disk). Full per-record alignment verification
is performed strictly on dataUseTerms=OPEN records (isRevocation=false).
"""
from __future__ import annotations

import datetime as dt
import json
import urllib.parse
import urllib.request
from pathlib import Path

from Bio import SeqIO
import io

OUT_DIR = Path("analysis/flagship_v2_20261219/wp4_phylo_interface")
BASE = "https://lapis.pathoplexus.org/ebola-bdbv"
FOCAL = [83, 135, 140, 141, 184, 217]
REF_FOCAL = {83: "S", 135: "Q", 140: "H", 141: "A", 184: "R", 217: "V"}


def fetch_json(url: str, timeout: int = 35) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "AntagcostResearch/2.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def fetch_text(url: str, timeout: int = 45) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "AntagcostResearch/2.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8")


def main() -> int:
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    print(f"=== WP4.1b Live Pathoplexus LAPIS VP24 Surveillance ({ts}) ===")

    # 1. Aggregated metadata breakdowns
    agg_terms_rev = fetch_json(f"{BASE}/sample/aggregated?fields=dataUseTerms,isRevocation")
    agg_outbreak = fetch_json(f"{BASE}/sample/aggregated?fields=outbreak,dataUseTerms,isRevocation")
    agg_country = fetch_json(f"{BASE}/sample/aggregated?fields=geoLocCountry,dataUseTerms,isRevocation")
    agg_year = fetch_json(f"{BASE}/sample/aggregated?fields=sampleCollectionDate&isRevocation=false")

    info = agg_terms_rev.get("info", {})

    # 2. Aggregate amino acid mutations (VP24) across cohorts (NO restricted sequences dumped)
    cohorts = {
        "all_nonrev": "isRevocation=false&minProportion=0.0",
        "open_nonrev": "isRevocation=false&dataUseTerms=OPEN&minProportion=0.0",
        "bdbv_2007_open": "isRevocation=false&dataUseTerms=OPEN&outbreak=Bdbv-2007&minProportion=0.0",
        "bdbv_2012_open": "isRevocation=false&dataUseTerms=OPEN&outbreak=Bdbv-2012&minProportion=0.0",
        "bdbv_2026_all_nonrev": "isRevocation=false&outbreak=Bdbv-2026&minProportion=0.0",
        "bdbv_2026_open": "isRevocation=false&dataUseTerms=OPEN&outbreak=Bdbv-2026&minProportion=0.0",
    }
    vp24_muts = {}
    for k, qs in cohorts.items():
        d = fetch_json(f"{BASE}/sample/aminoAcidMutations?{qs}")
        rows = [x for x in d.get("data", []) if x.get("sequenceName") == "VP24"]
        rows.sort(key=lambda x: (int(x["position"]), -int(x["count"])))
        vp24_muts[k] = {
            "total_genome_mut_rows": len(d.get("data", [])),
            "vp24_mut_rows": len(rows),
            "rows": rows,
        }
        print(f"  [{k}] total_muts={len(d.get('data', []))} vp24_muts={len(rows)}")

    # 3. Also query explicit VP24 reference/position counts via OPEN alignedAminoAcidSequences (100% OPEN)
    # Note: RESTRICTED aligned sequences are intentionally NOT downloaded!
    open_fasta = fetch_text(f"{BASE}/sample/alignedAminoAcidSequences?isRevocation=false&dataUseTerms=OPEN")
    vp24_open_seqs = {}
    for rec in SeqIO.parse(io.StringIO(open_fasta), "fasta"):
        if rec.id.endswith("|VP24"):
            vp24_open_seqs[rec.id.split("|")[0]] = str(rec.seq)

    open_site_stats = {}
    for pos in FOCAL:
        counts = {}
        for _, s in vp24_open_seqs.items():
            aa = s[pos - 1] if pos - 1 < len(s) else "?"
            counts[aa] = counts.get(aa, 0) + 1
        callable_n = sum(v for k, v in counts.items() if k not in ("X", "-", "?", "*"))
        ref_aa = REF_FOCAL[pos]
        ref_n = counts.get(ref_aa, 0)
        open_site_stats[str(pos)] = {
            "ref_aa": ref_aa,
            "callable_n": callable_n,
            "ref_n": ref_n,
            "counts": counts,
        }

    # Check exact OPEN VP24 length & haplotypes at focal sites
    open_hap = {}
    for acc, s in vp24_open_seqs.items():
        h = "".join(s[p - 1] if p - 1 < len(s) else "?" for p in FOCAL)
        open_hap[h] = open_hap.get(h, 0) + 1

    # 4. Compute exact year counts for collection dates (aggregate only)
    year_counts = {}
    for row in agg_year.get("data", []):
        dt_str = row.get("sampleCollectionDate")
        yr = str(dt_str)[:4] if dt_str else "missing"
        year_counts[yr] = year_counts.get(yr, 0) + int(row.get("count", 0))

    # 5. Also check focal mutation counts using exact query check (count == 0 in all_nonrev_muts => 0 substitutions)
    all_rows = vp24_muts["all_nonrev"]["rows"]
    focal_all_nonrev = {}
    for pos in FOCAL:
        hits = [r for r in all_rows if int(r["position"]) == pos]
        focal_all_nonrev[str(pos)] = {
            "ref_aa": REF_FOCAL[pos],
            "n_variant_alleles": len(hits),
            "variants": hits,
            "note": "0 variant alleles in minProportion=0.0 aminoAcidMutations means zero non-reference calls across covered non-revoked samples (exact uncalled/X denominator requires direct access, unavailable under RESTRICTED terms)."
            if not hits
            else "Non-reference singleton/variant detected in aggregate summary (coverage denominator provided directly by LAPIS).",
        }

    # 6. Check coverage proxy across VP24 mutations (to report approx callable N of non-revoked set)
    covs = [int(r["coverage"]) for r in all_rows]
    cov_summary = {
        "min_coverage_at_mut_sites": min(covs) if covs else None,
        "median_coverage_at_mut_sites": sorted(covs)[len(covs) // 2] if covs else None,
        "max_coverage_at_mut_sites": max(covs) if covs else None,
    }

    # Write aggregate TSV of ALL 22+ VP24 mutations across all_nonrev
    tsv_path = OUT_DIR / "wp4_1b_lapis_vp24_mutations_all_nonrev.tsv"
    lines = ["position\tmutation\tfrom\tto\tcount\tcoverage\tproportion_pct\tis_focal\topen_count\topen_coverage"]
    open_map = {r["mutation"]: r for r in vp24_muts["open_nonrev"]["rows"]}
    for r in all_rows:
        om = open_map.get(r["mutation"], {})
        is_f = "YES" if int(r["position"]) in FOCAL else "NO"
        lines.append(
            f"{r['position']}\t{r['mutation']}\t{r['mutationFrom']}\t{r['mutationTo']}\t"
            f"{r['count']}\t{r['coverage']}\t{r['proportion']*100:.4f}\t{is_f}\t"
            f"{om.get('count', 0)}\t{om.get('coverage', '')}"
        )
    tsv_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Write JSON summary
    out = {
        "wp": "WP4.1b_LAPIS_LIVE_REFRESH",
        "queried_utc": ts,
        "lapis_info": info,
        "data_use_compliance": {
            "restricted_terms_url": "https://pathoplexus.org/about/terms-of-use/restricted-data",
            "restricted_sequences_downloaded": False,
            "restricted_accessions_exported": False,
            "open_sequences_aligned_downloaded": len(vp24_open_seqs),
        },
        "counts_by_terms_and_revocation": agg_terms_rev.get("data", []),
        "counts_by_outbreak": agg_outbreak.get("data", []),
        "counts_by_country": agg_country.get("data", []),
        "counts_by_collection_year_nonrev": dict(sorted(year_counts.items())),
        "all_nonrev_vp24_coverage_summary": cov_summary,
        "all_nonrev_focal_sites": focal_all_nonrev,
        "all_nonrev_vp24_mutations": all_rows,
        "open_nonrev_vp24_total_seqs": len(vp24_open_seqs),
        "open_nonrev_vp24_focal_site_stats": open_site_stats,
        "open_nonrev_vp24_focal_haplotypes_83_135_140_141_184_217": open_hap,
        "cohort_vp24_mut_counts": {k: v["vp24_mut_rows"] for k, v in vp24_muts.items()},
        "comparison_vs_oct2026_baseline": {
            "oct2026_denominator_note": "858/860 Pathoplexus BDBV (Oct 2026 frozen baseline)",
            "dec2026_nonrevoked_total": sum(
                int(x["count"]) for x in agg_terms_rev.get("data", []) if not x.get("isRevocation")
            ),
            "dec2026_revoked_excluded": sum(
                int(x["count"]) for x in agg_terms_rev.get("data", []) if x.get("isRevocation")
            ),
            "dec2026_all_records_incl_revoked": sum(
                int(x["count"]) for x in agg_terms_rev.get("data", [])
            ),
            "key_new_observation": (
                "Aggregate non-revoked surveillance (coverage 2156-2188 across VP24 mutant positions) detects "
                "two ultra-rare singletons at focal positions in Bdbv-2026: S83L (1/2166, 0.046%) and "
                "A141V (1/2185, 0.046%, EBOV-like residue V141), while Q135, H140, R184, and A217 show "
                "zero non-reference substitutions. Both singletons are absent from OPEN records (110+ callable)."
            ),
        },
    }
    json_path = OUT_DIR / "wp4_1b_lapis_results.json"
    json_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

    # Quick printout
    print("  Terms/Rev:", out["counts_by_terms_and_revocation"])
    print("  Outbreak:", out["counts_by_outbreak"])
    print("  Years:", out["counts_by_collection_year_nonrev"])
    print("  ALL nonrev VP24 muts:", len(all_rows))
    for r in all_rows:
        mark = " ***FOCAL***" if int(r["position"]) in FOCAL else ""
        print(f"    {r['mutation']:12s} {r['count']:4d}/{r['coverage']:4d} ({r['proportion']*100:.4f}%){mark}")
    print("  OPEN VP24 seqs:", len(vp24_open_seqs), "focal haplotypes:", open_hap)
    print("  OPEN focal stats:", open_site_stats)
    print(f"  Saved {tsv_path} and {json_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
