#!/usr/bin/env python3
"""
Public Data Acquisition Script (gnomAD v4.1, CPIC API, ClinPGx, openFDA SPL):
1. CPIC PostgREST API (full pairs, guidelines, recommendations, alleles,
   sequence locations, population_frequency_view incl. CYP2D6 *5/*xN SVs)
2. gnomAD v4.1 GraphQL (strictly QC-PASS filters==[] across 8 genetic ancestries
   for ALL canonical CPIC functional alleles across DPYD, UGT1A1, TPMT, NUDT15,
   CYP2D6, CYP2C19; both exome & genome layers)
3. ClinPGx / PharmGKB global drugLabels.zip + live /v1/data/label/{id} JSON details
   (FDA, EMA, PMDA, HCSC, Swissmedic testing levels + dated history logs)
4. openFDA SPL Drug Label pharmacogenomics & warning/boxed-warning records
   (strictly capturing openfda.application_number for NDA/BLA originator deduplication)

Downloads primary public datasets directly from official APIs with polite rate limiting.
"""
import json
import os
import time
import zipfile
from io import BytesIO
from pathlib import Path
import requests

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / ("01_raw_data" if (BASE / "01_raw_data").is_dir() else "data")
RAW.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({
    "User-Agent": "AcademicResearch-PGxCalibration/1.0 (mailto:wenpeizhen1996@163.com)",
    "Accept": "application/json",
})

TARGET_GENES = ["DPYD", "UGT1A1", "TPMT", "NUDT15", "CYP2D6", "CYP2C19"]


def get_json(url, params=None, retries=4, sleep_s=0.35, timeout=35):
    for attempt in range(1, retries + 1):
        try:
            r = SESSION.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                time.sleep(sleep_s)
                return r.json()
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(sleep_s * (attempt + 1) * 2)
                continue
            print(f"  WARN GET {url} -> HTTP {r.status_code}")
            return None
        except Exception as e:
            print(f"  RETRY {attempt} GET {url}: {e}")
            time.sleep(sleep_s * attempt * 2)
    return None


def post_gql(query, variables, retries=5, sleep_s=0.45):
    url = "https://gnomad.broadinstitute.org/api"
    for attempt in range(1, retries + 1):
        try:
            r = SESSION.post(url, json={"query": query, "variables": variables}, timeout=40)
            if r.status_code == 200:
                j = r.json()
                if "errors" in j and not j.get("data"):
                    print(f"  GQL error {variables}: {j['errors'][0].get('message', '')[:100]}")
                    time.sleep(sleep_s * attempt)
                    continue
                time.sleep(sleep_s)
                return j.get("data", {})
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(sleep_s * (attempt + 1) * 3)
                continue
            print(f"  WARN GQL HTTP {r.status_code} for {variables}")
            return {}
        except Exception as e:
            print(f"  RETRY {attempt} GQL {variables}: {e}")
            time.sleep(sleep_s * attempt * 2)
    return {}


def fetch_cpic():
    print("\n=== [1/4] Downloading CPIC PostgREST Official Data ===")
    out = {"fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # All pairs, guidelines, drugs
    out["pair_view_all"] = get_json("https://api.cpicpgx.org/v1/pair_view?limit=2000") or []
    out["guideline_all"] = get_json("https://api.cpicpgx.org/v1/guideline?limit=500") or []
    out["recommendation_all"] = get_json("https://api.cpicpgx.org/v1/recommendation_view?limit=5000") or []
    print(f"  CPIC global: {len(out['pair_view_all'])} pairs, {len(out['guideline_all'])} guidelines, {len(out['recommendation_all'])} recs")

    # Per-gene alleles, definitions, sequence locations, population_frequency_view
    out["genes"] = {}
    for g in TARGET_GENES:
        alleles = get_json(f"https://api.cpicpgx.org/v1/allele?genesymbol=eq.{g}&limit=1000") or []
        defs = get_json(f"https://api.cpicpgx.org/v1/allele_definition?genesymbol=eq.{g}&limit=1000") or []
        locs = get_json(f"https://api.cpicpgx.org/v1/sequence_location?genesymbol=eq.{g}&limit=1000") or []
        # Paginate population_frequency_view cleanly
        pop_freq = []
        offset = 0
        while True:
            chunk = get_json(
                f"https://api.cpicpgx.org/v1/population_frequency_view?genesymbol=eq.{g}&limit=1000&offset={offset}",
                sleep_s=0.25,
            ) or []
            pop_freq.extend(chunk)
            if len(chunk) < 1000:
                break
            offset += 1000
        out["genes"][g] = {
            "alleles": alleles,
            "allele_definitions": defs,
            "sequence_locations": locs,
            "population_frequency_view": pop_freq,
        }
        print(f"  CPIC {g}: {len(alleles)} alleles, {len(defs)} defs, {len(locs)} seq_locs, {len(pop_freq)} pop_freq rows")

    p = RAW / "cpic_official_api.json"
    p.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(f"  Saved {p.name} ({p.stat().st_size:,} bytes)")
    return out


# Curated canonical CPIC functional allele panel (100% backed by CPIC Clinical Function Assignment)
# Includes BOTH Eurocentric conventional narrow panel alleles AND ancestry-enriched / rare CPIC alleles.
# Cis-haplotype proxies & structural-variant caveats are explicitly annotated in metadata!
CURATED_VARIANTS = [
    # --- DPYD (Fluoropyrimidines: 5-FU, Capecitabine) ---
    # Eurocentric 4-variant conventional panel: *2A, *13, c.2846A>T, HapB3 (causal rs75017182)
    {"gene": "DPYD", "allele": "c.1905+1G>A (*2A)", "rsid": "rs3918290", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": True, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1679T>G (*13)", "rsid": "rs55886062", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": True, "role": "primary"},
    {"gene": "DPYD", "allele": "c.2846A>T", "rsid": "rs67376798", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": True, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1129-5923C>G (HapB3 causal)", "rsid": "rs75017182", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": True, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1236G>A (HapB3 LD proxy)", "rsid": "rs56038477", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": True, "role": "ld_proxy_audit_only"},
    # Non-Eurocentric & additional CPIC-curated functional DPYD variants
    {"gene": "DPYD", "allele": "c.557A>G (p.Y186C)", "rsid": "rs115232898", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.2279C>T", "rsid": "rs112766203", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1156G>T (*12)", "rsid": "rs78060119", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.703C>T (*8)", "rsid": "rs1801266", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.2983G>T (*10)", "rsid": "rs1801268", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1314T>G", "rsid": "rs186169810", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.868A>G", "rsid": "rs146356975", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1774C>T", "rsid": "rs59086055", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.2639G>T", "rsid": "rs55674432", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.61C>T (*11)", "rsid": "rs72549310", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1475C>T", "rsid": "rs72549304", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.2933A>G", "rsid": "rs72547601", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1898delC (*3)", "rsid": "rs72549303", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1024G>A", "rsid": "rs183385770", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.601A>C", "rsid": "rs72549308", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1777G>A", "rsid": "rs145773863", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "DPYD", "allele": "c.1601G>A (*4, Uncertain)", "rsid": "rs1801158", "cpic_func": "Normal function", "as_val": 1.0, "narrow_panel": False, "role": "negative_control_allele"},

    # --- UGT1A1 (Irinotecan) ---
    # Conventional narrow panel: *28 only (TA7 repeat; WGS genome layer primary!)
    {"gene": "UGT1A1", "allele": "*28 (TA7 promoter)", "rsid": "rs3064744", "target_alt_hint": "CAT", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": True, "role": "primary_wgs"},
    {"gene": "UGT1A1", "allele": "*37 (TA8 promoter)", "rsid": "rs3064744", "target_alt_hint": "CATAT", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary_wgs"},
    {"gene": "UGT1A1", "allele": "*80 (-364C>T LD proxy)", "rsid": "rs887829", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": True, "role": "ld_proxy_sensitivity"},
    {"gene": "UGT1A1", "allele": "*6 (c.211G>A)", "rsid": "rs4148323", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},
    {"gene": "UGT1A1", "allele": "*27 (c.686C>A)", "rsid": "rs35350960", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},

    # --- TPMT (Thiopurines: 6-MP, Thioguanine, Azathioprine) ---
    # Conventional narrow panel: TPMT *2, *3A (*3B+*3C in cis), *3C (NO NUDT15!)
    {"gene": "TPMT", "allele": "*2 (c.238G>C)", "rsid": "rs1800462", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": True, "role": "primary"},
    {"gene": "TPMT", "allele": "*3B_tag (c.460G>A; cis in *3A)", "rsid": "rs1800460", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": True, "role": "cis_phased_3A"},
    {"gene": "TPMT", "allele": "*3C_tag (c.719A>G; cis in *3A)", "rsid": "rs1142345", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": True, "role": "cis_phased_3A"},
    {"gene": "TPMT", "allele": "*4 (c.626-1G>A)", "rsid": "rs1800584", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "TPMT", "allele": "*8 (c.644G>A)", "rsid": "rs56161402", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},

    # --- NUDT15 (Thiopurines — COMPLETELY MISSED by conventional TPMT-only narrow panel!) ---
    {"gene": "NUDT15", "allele": "*3 (c.415C>T, p.R139C; also in *2)", "rsid": "rs116855232", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "NUDT15", "allele": "*4 (c.416G>A, p.Arg139His)", "rsid": "rs147390019", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "NUDT15", "allele": "*5 (c.52G>A, p.V18I)", "rsid": "rs186364861", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},
    {"gene": "NUDT15", "allele": "*6/*2_indel (c.55_56insGAGTCG)", "rsid": "rs746071566", "cpic_func": "Decreased/No (*2 cis *3)", "as_val": 0.5, "narrow_panel": False, "role": "cis_phased_nudt15"},
    {"gene": "NUDT15", "allele": "*9 (c.50_55delGAGTCG)", "rsid": "rs746071566", "target_alt_hint": "del", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},

    # --- CYP2D6 (Supportive Oncology / Endocrine — Short-read SNPs + CPIC SV sensitivity!) ---
    {"gene": "CYP2D6", "allele": "*3 (c.2549delA)", "rsid": "rs35742686", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": True, "role": "primary"},
    {"gene": "CYP2D6", "allele": "*4 (c.1846G>A)", "rsid": "rs3892097", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": True, "role": "cis_phased_cyp2d6"},
    {"gene": "CYP2D6", "allele": "*6 (c.1707delT)", "rsid": "rs5030655", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": True, "role": "primary"},
    {"gene": "CYP2D6", "allele": "*10_tag (c.100C>T; subtract *4)", "rsid": "rs1065852", "cpic_func": "Decreased function", "as_val": 0.25, "narrow_panel": False, "role": "cis_phased_cyp2d6"},
    {"gene": "CYP2D6", "allele": "*17 (c.1023C>T)", "rsid": "rs28371706", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},
    {"gene": "CYP2D6", "allele": "*29 (c.1012G>A)", "rsid": "rs59421388", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},
    {"gene": "CYP2D6", "allele": "*41 (c.2988G>A)", "rsid": "rs28371725", "cpic_func": "Decreased function", "as_val": 0.5, "narrow_panel": False, "role": "primary"},
    {"gene": "CYP2D6", "allele": "*9 (c.2615_2617delAAG)", "rsid": "rs5030656", "cpic_func": "Decreased function", "as_val": 0.25, "narrow_panel": False, "role": "primary"},

    # --- CYP2C19 (Supportive Oncology: Voriconazole, Clopidogrel, PPIs, SSRIs) ---
    {"gene": "CYP2C19", "allele": "*2 (c.681G>A)", "rsid": "rs4244285", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": True, "role": "primary"},
    {"gene": "CYP2C19", "allele": "*17 (c.-806C>T, Increased)", "rsid": "rs12248560", "cpic_func": "Increased function", "as_val": 1.5, "narrow_panel": True, "role": "increased_func"},
    {"gene": "CYP2C19", "allele": "*3 (c.636G>A)", "rsid": "rs4986893", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "CYP2C19", "allele": "*4 (c.1A>G)", "rsid": "rs28399504", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "CYP2C19", "allele": "*8 (c.358T>C)", "rsid": "rs41291556", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "primary"},
    {"gene": "CYP2C19", "allele": "*35 (c.332-23A>G)", "rsid": "rs12769205", "cpic_func": "No function", "as_val": 0.0, "narrow_panel": False, "role": "cis_phased_cyp2c19"},
]

GQL_SEARCH = """
query VariantSearch($q: String!) {
  variant_search(query: $q, dataset: gnomad_r4) {
    variant_id
  }
}
"""

GQL_DETAIL = """
query VariantDetail($vid: String!) {
  variant(variantId: $vid, dataset: gnomad_r4) {
    variant_id
    chrom
    pos
    ref
    alt
    rsids
    exome {
      ac
      an
      homozygote_count
      filters
      populations {
        id
        ac
        an
        homozygote_count
      }
    }
    genome {
      ac
      an
      homozygote_count
      filters
      populations {
        id
        ac
        an
        homozygote_count
      }
    }
    transcript_consequences {
      gene_symbol
      major_consequence
      hgvsc
      hgvsp
      canonical
    }
  }
}
"""


def fetch_gnomad():
    print("\n=== [2/4] Downloading gnomAD v4.1 (807,162 inds) Strict QC-PASS Allele Frequencies ===")
    # Deduplicate rsids for variant_search
    unique_rsids = []
    for item in CURATED_VARIANTS:
        if item["rsid"] not in unique_rsids:
            unique_rsids.append(item["rsid"])

    rsid_to_vids = {}
    for rsid in unique_rsids:
        d = post_gql(GQL_SEARCH, {"q": rsid})
        vids = [x["variant_id"] for x in (d.get("variant_search") or [])]
        rsid_to_vids[rsid] = vids
        print(f"  search {rsid} -> {len(vids)} variant_ids: {vids[:4]}")

    # Fetch full detail for all candidate variant_ids
    vid_details = {}
    all_vids = []
    for rsid, vids in rsid_to_vids.items():
        # For multiallelic rs3064744 / rs746071566 / standard SNPs, pull up to 6 variant_ids
        for v in vids[:6]:
            if v not in all_vids:
                all_vids.append(v)

    for idx, vid in enumerate(all_vids, 1):
        d = post_gql(GQL_DETAIL, {"vid": vid})
        vobj = d.get("variant")
        if vobj:
            vid_details[vid] = vobj
            ex = vobj.get("exome") or {}
            ge = vobj.get("genome") or {}
            ex_f = ex.get("filters")
            ge_f = ge.get("filters")
            print(
                f"  [{idx}/{len(all_vids)}] {vid} ({','.join(vobj.get('rsids') or [])}) "
                f"EX: ac={ex.get('ac')} an={ex.get('an')} filt={ex_f} | "
                f"GE: ac={ge.get('ac')} an={ge.get('an')} filt={ge_f}"
            )

    out = {
        "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "dataset": "gnomad_r4 (v4.1, N=807,162)",
        "curated_panel_spec": CURATED_VARIANTS,
        "rsid_to_vids": rsid_to_vids,
        "variant_details": vid_details,
    }
    p = RAW / "gnomad_v4_1_pgx_variants.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"  Saved {p.name} ({p.stat().st_size:,} bytes, {len(vid_details)} variants)")
    return out


def fetch_clinpgx():
    print("\n=== [3/4] Downloading ClinPGx Global Drug Labels (ZIP + Live API History) ===")
    # 1. Official bulk ZIP
    zip_url = "https://s3.pgkb.org/data/drugLabels.zip"
    r = SESSION.get(zip_url, timeout=45)
    r.raise_for_status()
    zip_path = RAW / "clinpgx_drugLabels.zip"
    zip_path.write_bytes(r.content)
    print(f"  Saved {zip_path.name} ({len(r.content):,} bytes)")
    with zipfile.ZipFile(BytesIO(r.content)) as zf:
        print("  ZIP contents:", zf.namelist())

    # 2. Live API label details with exact history timestamps for key oncology/supportive drugs
    drugs = [
        "fluorouracil", "capecitabine", "irinotecan",
        "mercaptopurine", "azathioprine", "thioguanine",
        "tamoxifen",
        "ondansetron", "clopidogrel", "voriconazole",
        "codeine", "tramadol", "omeprazole", "amitriptyline",
        "escitalopram", "citalopram", "sertraline", "pantoprazole",
    ]
    labels_by_drug = {}
    label_details = {}
    for d in drugs:
        j = get_json(f"https://api.clinpgx.org/v1/data/label?relatedChemicals.name={d}", sleep_s=0.25)
        arr = (j or {}).get("data", [])
        labels_by_drug[d] = [x.get("id") for x in arr]
        for x in arr:
            lid = x.get("id")
            if lid and lid not in label_details:
                det = get_json(f"https://api.clinpgx.org/v1/data/label/{lid}", sleep_s=0.20)
                if det and det.get("data"):
                    label_details[lid] = det["data"]
        print(f"  ClinPGx API {d}: {len(arr)} labels")

    out = {
        "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "labels_by_drug": labels_by_drug,
        "label_details": label_details,
    }
    p = RAW / "clinpgx_label_api_details.json"
    p.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(f"  Saved {p.name} ({p.stat().st_size:,} bytes, {len(label_details)} detailed labels)")
    return out


def fetch_openfda_spl():
    print("\n=== [4/4] Downloading openFDA SPL Drug Labels (Originator NDA/BLA Deduplication) ===")
    # Query 1: structured pharmacogenomics section mentioning any of the 6 genes
    q_pgx = "pharmacogenomics:(DPYD+OR+UGT1A1+OR+TPMT+OR+NUDT15+OR+CYP2D6+OR+CYP2C19)"
    # Query 2: boxed_warning or warnings_and_cautions mentioning core oncology PGx genes
    q_warn = "(boxed_warning:(DPYD+OR+UGT1A1+OR+TPMT+OR+NUDT15)+OR+warnings_and_cautions:(DPYD+OR+UGT1A1+OR+TPMT+OR+NUDT15))"

    def paginate_spl(query_str, max_records=1000):
        rows = []
        skip = 0
        total = None
        while skip < max_records:
            url = f"https://api.fda.gov/drug/label.json?search={query_str}&limit=100&skip={skip}"
            j = get_json(url, sleep_s=0.30)
            if not j or "results" not in j:
                break
            if total is None:
                total = j.get("meta", {}).get("results", {}).get("total", 0)
            batch = j["results"]
            for rec in batch:
                ofda = rec.get("openfda") or {}
                rows.append({
                    "id": rec.get("id"),
                    "set_id": rec.get("set_id"),
                    "effective_time": rec.get("effective_time"),
                    "application_number": ofda.get("application_number") or [],
                    "brand_name": ofda.get("brand_name") or [],
                    "generic_name": ofda.get("generic_name") or [],
                    "substance_name": ofda.get("substance_name") or [],
                    "manufacturer_name": ofda.get("manufacturer_name") or [],
                    "product_type": ofda.get("product_type") or [],
                    "has_boxed_warning": bool(rec.get("boxed_warning")),
                    "boxed_warning_snip": " ".join(rec.get("boxed_warning") or [])[:1200],
                    "pharmacogenomics_snip": " ".join(rec.get("pharmacogenomics") or [])[:2500],
                    "warnings_snip": " ".join(rec.get("warnings_and_cautions") or rec.get("warnings") or [])[:1500],
                    "dosage_snip": " ".join(rec.get("dosage_and_administration") or [])[:1200],
                })
            skip += len(batch)
            if skip >= (total or 0) or len(batch) < 100:
                break
        return total or len(rows), rows

    tot_pgx, rows_pgx = paginate_spl(q_pgx, max_records=1000)
    tot_warn, rows_warn = paginate_spl(q_warn, max_records=1000)
    print(f"  openFDA SPL pharmacogenomics: total={tot_pgx}, downloaded={len(rows_pgx)}")
    print(f"  openFDA SPL boxed/warnings (DPYD/UGT1A1/TPMT/NUDT15): total={tot_warn}, downloaded={len(rows_warn)}")

    # Also query specific NDA/BLA originator labels for core drugs directly so none are missed
    core_generic_queries = [
        "fluorouracil", "capecitabine", "irinotecan",
        "mercaptopurine", "azathioprine", "thioguanine",
        "tamoxifen", "ondansetron", "clopidogrel", "voriconazole",
    ]
    core_originators = {}
    for gname in core_generic_queries:
        url = f'https://api.fda.gov/drug/label.json?search=openfda.generic_name:"{gname}"+AND+openfda.application_number:NDA*&limit=25'
        j = get_json(url, sleep_s=0.25)
        res = (j or {}).get("results") or []
        kept = []
        for rec in res:
            ofda = rec.get("openfda") or {}
            kept.append({
                "id": rec.get("id"),
                "effective_time": rec.get("effective_time"),
                "application_number": ofda.get("application_number") or [],
                "brand_name": ofda.get("brand_name") or [],
                "generic_name": ofda.get("generic_name") or [],
                "has_boxed_warning": bool(rec.get("boxed_warning")),
                "boxed_warning_snip": " ".join(rec.get("boxed_warning") or [])[:1500],
                "pharmacogenomics_snip": " ".join(rec.get("pharmacogenomics") or [])[:2500],
                "warnings_snip": " ".join(rec.get("warnings_and_cautions") or rec.get("warnings") or [])[:2000],
                "dosage_snip": " ".join(rec.get("dosage_and_administration") or [])[:1500],
            })
        core_originators[gname] = kept
        print(f"  openFDA NDA originator {gname}: {len(kept)} NDA records")

    out = {
        "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "pgx_section_total": tot_pgx,
        "pgx_section_records": rows_pgx,
        "warnings_core4_total": tot_warn,
        "warnings_core4_records": rows_warn,
        "core_nda_originators": core_originators,
    }
    p = RAW / "openfda_spl_pgx_labels.json"
    p.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(f"  Saved {p.name} ({p.stat().st_size:,} bytes)")
    return out


if __name__ == "__main__":
    fetch_cpic()
    fetch_gnomad()
    fetch_clinpgx()
    fetch_openfda_spl()
    print("\n=== PUBLIC DATA DOWNLOAD COMPLETE ===")
