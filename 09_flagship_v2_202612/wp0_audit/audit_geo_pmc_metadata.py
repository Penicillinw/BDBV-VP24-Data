#!/usr/bin/env python3
"""
WP0.2 Stage 1: Read-only metadata, sample-design, and FTP supplementary-file audit
for all candidate WP3 public validation datasets (NCBI GEO, E-utilities, Europe PMC).

Outputs saved strictly under analysis/flagship_v2_20261219/wp0_audit/metadata_raw/
and summarized into wp0_2_metadata_audit.json / wp0_2_metadata_summary.tsv.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import pathlib
import re
import sys
import time
from datetime import datetime, timezone
from html.parser import HTMLParser
from typing import Any

import requests

OUT_DIR = pathlib.Path(r"<WORKSPACE>\analysis\flagship_v2_20261219\wp0_audit")
META_DIR = OUT_DIR / "metadata_raw"
META_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "antagcost-wp0-audit/1.0 (academic reproducible research)"}
TIMEOUT = 45

GEO_CANDIDATES = [
    ("L1_protein_tx", "GSE267610", "40204275"),
    ("L1_multicell_ifn", "GSE166877", "35563635"),
    ("L1_primary_ifn", "GSE163949", "34771433"),
    ("L1_primary_scrna_ifn", "GSE330155", None),
    ("L2_filo_high_delta_organoid", "GSE300073", "41284734"),
    ("L2_filo_high_delta_organoid", "GSE298600", "41284734"),
    ("L2_filo_low_delta_rpe", "GSE100839", None),
    ("L2_filo_vp35m_mddc", "GSE312754", None),
    ("L2_filo_vp35m_a549", "GSE312753", None),
    ("L3_crossvirus_iav_ns1_scrna", "GSE243730", "37876781"),
    ("L3_crossvirus_sarscov2_orf6", "GSE215433", None),
    ("L3_crossvirus_sarscov2_orf6", "GSE249500", None),
    ("L3_crossvirus_sarscov2_orf6_draft", "GSE213759", None),
]

PMC_DIRECT = [
    ("L2_filo_low_delta_rpe_2026", "41953650", "PMC13056009"),
]


class FTPLinkParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.links: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag.lower() == "a":
            for k, v in attrs:
                if k.lower() == "href" and v and not v.startswith("?") and v != "../" and not v.startswith("/"):
                    self.links.append(v)


def fetch_text(url: str, retries: int = 3) -> tuple[int, str, str]:
    last_err = ""
    for attempt in range(retries):
        try:
            r = requests.get(url, headers=HEADERS, timeout=TIMEOUT)
            return r.status_code, r.text, ""
        except Exception as e:
            last_err = repr(e)
            time.sleep(2 * (attempt + 1))
    return -1, "", last_err


def geo_series_bucket(gse: str) -> str:
    num = int(gse[3:])
    if num < 1000:
        return "GSEnnn"
    return f"GSE{num // 1000}nnn"


def list_ftp_dir(url: str) -> list[dict[str, Any]]:
    status, html, err = fetch_text(url)
    if status != 200:
        return [{"error": f"HTTP {status}: {err}", "url": url}]
    parser = FTPLinkParser()
    parser.feed(html)
    entries: list[dict[str, Any]] = []
    # Parse Apache-style directory listing lines for size and date
    line_map: dict[str, str] = {}
    for line in html.splitlines():
        m = re.search(r'href="([^"]+)"[^>]*>.*?</a>\s+(\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2}|\S+\s+\d+\s+\S+)\s+(\S+)', line)
        if m:
            line_map[m.group(1)] = f"{m.group(2)} | {m.group(3)}"
    for name in parser.links:
        file_url = url.rstrip("/") + "/" + name
        if name.endswith("/"):
            entries.append({"name": name, "url": file_url, "type": "dir", "info": line_map.get(name, "")})
        else:
            # Quick HEAD for exact byte size
            size_bytes = None
            try:
                hr = requests.head(file_url, headers=HEADERS, timeout=15, allow_redirects=True)
                cl = hr.headers.get("Content-Length")
                if cl and cl.isdigit():
                    size_bytes = int(cl)
            except Exception:
                pass
            entries.append({
                "name": name,
                "url": file_url,
                "type": "file",
                "size_bytes": size_bytes,
                "size_mb": round(size_bytes / (1024 * 1024), 3) if size_bytes is not None else None,
                "info": line_map.get(name, ""),
            })
    return entries


def parse_soft_brief(soft_text: str) -> dict[str, Any]:
    series: dict[str, list[str]] = {}
    samples: list[dict[str, Any]] = []
    cur_sample: dict[str, Any] | None = None
    in_series = False

    for line in soft_text.splitlines():
        if line.startswith("^SERIES"):
            in_series = True
            cur_sample = None
            continue
        if line.startswith("^SAMPLE"):
            in_series = False
            if cur_sample is not None:
                samples.append(cur_sample)
            gsm = line.split("=", 1)[1].strip() if "=" in line else line
            cur_sample = {"gsm": gsm, "fields": {}}
            continue
        if line.startswith("^PLATFORM") or line.startswith("^DATABASE"):
            in_series = False
            if cur_sample is not None:
                samples.append(cur_sample)
                cur_sample = None
            continue
        if line.startswith("!Series_") and in_series and "=" in line:
            k, v = line[8:].split("=", 1)
            series.setdefault(k.strip(), []).append(v.strip())
        elif line.startswith("!Sample_") and cur_sample is not None and "=" in line:
            k, v = line[8:].split("=", 1)
            cur_sample["fields"].setdefault(k.strip(), []).append(v.strip())
    if cur_sample is not None:
        samples.append(cur_sample)

    sample_rows = []
    for s in samples:
        f = s["fields"]
        sample_rows.append({
            "gsm": s["gsm"],
            "title": " | ".join(f.get("title", [])),
            "source_name": " | ".join(f.get("source_name_ch1", [])),
            "organism": " | ".join(f.get("organism_ch1", [])),
            "molecule": " | ".join(f.get("molecule_ch1", [])),
            "library_strategy": " | ".join(f.get("library_strategy", [])),
            "characteristics": f.get("characteristics_ch1", []),
            "treatment_protocol": " | ".join(f.get("treatment_protocol_ch1", [])),
            "platform_id": " | ".join(f.get("platform_id", [])),
            "supp_files": f.get("supplementary_file_1", []) + f.get("supplementary_file_2", []) + f.get("supplementary_file_3", []),
            "sra_relations": [x for x in f.get("relation", []) if "SRA" in x or "BioSample" in x],
        })

    return {
        "title": " | ".join(series.get("title", [])),
        "status": " | ".join(series.get("status", [])),
        "submission_date": " | ".join(series.get("submission_date", [])),
        "last_update_date": " | ".join(series.get("last_update_date", [])),
        "pubmed_ids": series.get("pubmed_id", []),
        "type": series.get("type", []),
        "summary": " ".join(series.get("summary", [])),
        "overall_design": " ".join(series.get("overall_design", [])),
        "platform_id": series.get("platform_id", []),
        "series_supp_files": series.get("supplementary_file", []),
        "sample_count_parsed": len(sample_rows),
        "samples": sample_rows,
        "relations": series.get("relation", []),
    }


def fetch_epmc_metadata(pmid: str | None = None, pmcid: str | None = None) -> dict[str, Any]:
    if pmcid:
        q = f"PMCID:{pmcid}"
    elif pmid:
        q = f"EXT_ID:{pmid} AND SRC:MED"
    else:
        return {}
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={requests.utils.quote(q)}&format=json&resultType=core"
    st, txt, err = fetch_text(url)
    if st != 200:
        return {"error": f"HTTP {st}: {err}", "query": q}
    data = json.loads(txt)
    res_list = data.get("resultList", {}).get("result", [])
    if not res_list:
        return {"error": "not_found", "query": q}
    rec = res_list[0]
    out = {
        "pmid": rec.get("pmid"),
        "pmcid": rec.get("pmcid"),
        "doi": rec.get("doi"),
        "title": rec.get("title"),
        "authorString": rec.get("authorString"),
        "journalTitle": rec.get("journalInfo", {}).get("journal", {}).get("title"),
        "pubYear": rec.get("pubYear"),
        "isOpenAccess": rec.get("isOpenAccess"),
        "inPMC": rec.get("inPMC"),
        "hasSuppl": rec.get("hasSuppl"),
        "abstractText": rec.get("abstractText"),
    }
    # If open access PMC, try listing supplementary files endpoint
    eff_pmcid = rec.get("pmcid") or pmcid
    if eff_pmcid:
        xml_url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{eff_pmcid}/fullTextXML"
        st2, xml_txt, err2 = fetch_text(xml_url)
        if st2 == 200 and "<article" in xml_txt[:2000]:
            xml_path = META_DIR / f"{eff_pmcid}_fullText.xml"
            xml_path.write_text(xml_txt, encoding="utf-8")
            out["fullTextXML_saved"] = str(xml_path)
            out["fullTextXML_bytes"] = len(xml_txt.encode("utf-8"))
            # Extract data availability, GSE/PRJNA/PXD/MSV/SRX accessions, and supplementary-material tags
            accs = sorted(set(re.findall(r"\b(?:GSE\d{4,7}|PRJNA\d{5,9}|PRJEB\d{4,9}|PXD\d{6}|MSV\d{9}|E-MTAB-\d{3,6}|SRP\d{5,9}|SRR\d{6,9}|10\.5281/zenodo\.\d+|10\.6084/m9\.figshare\.\d+)\b", xml_txt)))
            out["accessions_in_xml"] = accs
            suppl_tags = re.findall(r"<supplementary-material[^>]*>.*?</supplementary-material>", xml_txt, flags=re.S)
            suppl_hrefs = sorted(set(re.findall(r'xlink:href="([^"]+)"', "\n".join(suppl_tags))))
            out["suppl_count_in_xml"] = len(suppl_tags)
            out["suppl_hrefs_in_xml"] = suppl_hrefs
            # Also extract Data Availability section text
            m_da = re.search(r"(<notes[^>]*data-availability[^>]*>.*?</notes>|<sec[^>]*>(?:(?!</sec>).)*?(?:Data availability|Availability of data)(?:(?!</sec>).)*?</sec>)", xml_txt, flags=re.S | re.I)
            if m_da:
                da_plain = re.sub(r"<[^>]+>", " ", m_da.group(1))
                da_plain = re.sub(r"\s+", " ", da_plain).strip()
                out["data_availability_excerpt"] = da_plain[:2500]
        else:
            out["fullTextXML_status"] = f"HTTP {st2}: {err2[:200]}"
    return out


def audit_geo(layer: str, gse: str, hint_pmid: str | None) -> dict[str, Any]:
    print(f"[GEO] Auditing {gse} ({layer}) ...", flush=True)
    bucket = geo_series_bucket(gse)
    self_url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=brief"
    gsm_url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief"
    st_self, self_text, err_self = fetch_text(self_url)
    st_gsm, gsm_text, err_gsm = fetch_text(gsm_url)
    soft_text = (self_text.rstrip() + "\n" + gsm_text.lstrip()) if st_self == 200 else ""
    st = st_self if (st_self == 200 and st_gsm == 200) else (st_self if st_self != 200 else st_gsm)
    err = err_self or err_gsm
    rec: dict[str, Any] = {
        "layer": layer,
        "gse": gse,
        "hint_pmid": hint_pmid,
        "query_utc": datetime.now(timezone.utc).isoformat(),
        "soft_url": f"{self_url} + {gsm_url}",
        "soft_http_status": f"self={st_self},gsm={st_gsm}",
    }
    if st_self == 200 and "^SERIES" in self_text:
        soft_path = META_DIR / f"{gse}_self_gsm.soft"
        soft_path.write_text(soft_text, encoding="utf-8")
        rec["soft_saved"] = str(soft_path)
        parsed = parse_soft_brief(soft_text)
        rec["parsed"] = parsed
    else:
        rec["soft_error"] = f"HTTP {st}: {err}"
        parsed = {}

    suppl_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{bucket}/{gse}/suppl/"
    matrix_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{bucket}/{gse}/matrix/"
    rec["ftp_suppl_url"] = suppl_url
    rec["ftp_suppl_files"] = list_ftp_dir(suppl_url)
    rec["ftp_matrix_url"] = matrix_url
    rec["ftp_matrix_files"] = list_ftp_dir(matrix_url)

    # Check Europe PMC for PMID(s)
    pmids = list(dict.fromkeys(([hint_pmid] if hint_pmid else []) + parsed.get("pubmed_ids", [])))
    rec["epmc_records"] = []
    for pmid in pmids:
        rec["epmc_records"].append(fetch_epmc_metadata(pmid=pmid))
        time.sleep(0.4)
    time.sleep(0.4)
    return rec


def main() -> int:
    all_geo: list[dict[str, Any]] = []
    for layer, gse, pmid in GEO_CANDIDATES:
        all_geo.append(audit_geo(layer, gse, pmid))

    all_pmc: list[dict[str, Any]] = []
    for layer, pmid, pmcid in PMC_DIRECT:
        print(f"[PMC] Auditing {pmcid} / PMID {pmid} ({layer}) ...", flush=True)
        epmc = fetch_epmc_metadata(pmid=pmid, pmcid=pmcid)
        all_pmc.append({
            "layer": layer,
            "pmid": pmid,
            "pmcid": pmcid,
            "query_utc": datetime.now(timezone.utc).isoformat(),
            "epmc": epmc,
        })

    # Search Europe PMC for Schoggins ISG antiviral screening tables
    print("[PMC] Searching Schoggins ISG antiviral screen papers ...", flush=True)
    sch_q = 'AUTH:"Schoggins" AND (TITLE:"interferon-stimulated" OR TITLE:"ISG") AND (TITLE:"broadly acting" OR TITLE:"pan-viral" OR TITLE:"antiviral" OR TITLE:"screen" OR TITLE:"effector")'
    sch_url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={requests.utils.quote(sch_q)}&format=json&pageSize=15&resultType=lite"
    st_s, txt_s, _ = fetch_text(sch_url)
    sch_hits = []
    if st_s == 200:
        for r in json.loads(txt_s).get("resultList", {}).get("result", []):
            sch_hits.append({
                "pmid": r.get("pmid"),
                "pmcid": r.get("pmcid"),
                "doi": r.get("doi"),
                "pubYear": r.get("pubYear"),
                "journalTitle": r.get("journalTitle"),
                "title": r.get("title"),
                "isOpenAccess": r.get("isOpenAccess"),
                "hasSuppl": r.get("hasSuppl"),
                "citedByCount": r.get("citedByCount"),
            })

    out_json = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "geo_count": len(all_geo),
        "geo_records": all_geo,
        "pmc_direct_records": all_pmc,
        "schoggins_isg_candidates": sch_hits,
    }
    json_path = OUT_DIR / "wp0_2_metadata_audit.json"
    json_path.write_text(json.dumps(out_json, ensure_ascii=False, indent=2), encoding="utf-8")

    # Compact TSV summary
    tsv_path = OUT_DIR / "wp0_2_metadata_summary.tsv"
    with tsv_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "layer", "gse", "n_samples", "status", "types", "pmids",
            "n_suppl_files", "suppl_files_mb", "n_matrix_files", "matrix_files_mb",
            "title", "pmcid_oa", "xml_accessions",
        ])
        for r in all_geo:
            p = r.get("parsed", {})
            sup = [x for x in r.get("ftp_suppl_files", []) if x.get("type") == "file"]
            mat = [x for x in r.get("ftp_matrix_files", []) if x.get("type") == "file"]
            sup_str = "; ".join(f"{x['name']} ({x.get('size_mb')}MB)" for x in sup)
            mat_str = "; ".join(f"{x['name']} ({x.get('size_mb')}MB)" for x in mat)
            oa = "; ".join(f"{e.get('pmcid')}(OA={e.get('isOpenAccess')},suppl={e.get('hasSuppl')})" for e in r.get("epmc_records", []) if e.get("pmcid"))
            accs = sorted({a for e in r.get("epmc_records", []) for a in e.get("accessions_in_xml", [])})
            w.writerow([
                r["layer"], r["gse"], p.get("sample_count_parsed", ""), p.get("status", ""),
                "; ".join(p.get("type", [])), "; ".join(p.get("pubmed_ids", [])),
                len(sup), sup_str, len(mat), mat_str,
                p.get("title", ""), oa, "; ".join(accs),
            ])

    print(f"DONE. Wrote {json_path} and {tsv_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
