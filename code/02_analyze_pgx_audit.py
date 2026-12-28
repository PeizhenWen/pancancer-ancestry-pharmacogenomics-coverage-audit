#!/usr/bin/env python3
"""
Cross-Ancestry Oncology Pharmacogenomic Variant Coverage (gnomAD v4.1, N = 807,162)
and Multi-Agency Regulatory Knowledgebase / Drug-Label Annotation Audit.

Implements:
  - Strict QC-PASS (filters == []) extraction across 8 gnomAD v4.1 genetic ancestries
    for 47 CPIC-curated functional variants (46 unique rsIDs), including NUDT15*4
    (rs147390019, c.416G>A, p.Arg139His) as CPIC 2025 No Function, plus linkage-proxy,
    negative-control (DPYD c.1601G>A), increased-function (CYP2C19*17), NUDT15*8,
    and NUDT15*6 sensitivities.
  - Authoritative single-mapping variant selection ledger (reconciling 56 raw archive
    queries / 53 unique pharmacogenomic candidates / 72 gnomAD alternate-allele records).
  - Single-step Decimal(ROUND_HALF_UP) rounding from unrounded raw quantities everywhere.
  - Coupled shared-variant 10,000-draw parametric bootstrap CIs (including coupled nested
    CYP2C19 *2/*35 bootstrap across all 8 ancestries).
  - Pure WGS-only (N = 76,215) zero-fallback UGT1A1 PM sensitivity, DPYD CPIC Activity
    Score stratification (AS <= 0.5 PM vs AS 1.0-1.5 IM), CYP2C19 IM/PM + *17 split,
    and per-10,000 treated patients additionally identified.
  - Full per-layer (Exome/Genome/Pooled) AC/AN/homozygote/Wilson CI/329 qBH archive table.
  - Pillar 2 dual-coding ClinPGx audit (primary: systemic pre-treatment on-label coding
    excluding conditional topical/brivudine Swissmedic fluorouracil PA166184450 and
    reactive post-myelosuppression FDA mercaptopurine PA166104810; sensitivity: unmodified
    all-record highest-rank archive coding), 10-pair fixed 0-4 linear-weighted Cohen's
    kappa, leave-one-out FDA-EMA stability, EMA Article 31 sensitivity, and openFDA SPL
    array-level + unlinked-record therapeutic/route stratification.
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import zipfile
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP
from io import TextIOWrapper
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def resolve_dirs() -> tuple[Path, Path, Path, Path, Path]:
    script_dir = Path(__file__).resolve().parent
    parent = script_dir.parent
    if (parent / "01_raw_data").is_dir():
        base = parent
        raw = base / "01_raw_data"
        res = base / "03_results"
        ver = base / "06_verification"
    else:
        base = parent
        raw = base / "data"
        res = base / "results"
        ver = base / "environment"
    res.mkdir(parents=True, exist_ok=True)
    ver.mkdir(parents=True, exist_ok=True)
    return base, raw, res, ver, script_dir


BASE, RAW, RES, VER, CODE = resolve_dirs()

ANCESTRIES = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas"]
AMP_TIER1_DPYD_RSIDS = {
    "rs3918290",    # *2A c.1905+1G>A
    "rs55886062",   # *13 c.1679T>G
    "rs67376798",   # c.2846A>T
    "rs75017182",   # HapB3 c.1129-5923C>G
    "rs115232898",  # c.557A>G (p.Tyr186Cys)
    "rs146356975",  # c.868A>G (p.Lys290Glu)
    "rs112766203",  # c.2279C>T
}

# Verified GRCh38 variant_ids with authoritative single-mapping canonical RefSeq coding HGVS
# (47 primary strict QC-PASS functional variants spanning 46 unique rsIDs)
VARIANT_SPEC = [
    ("DPYD", "*2A (c.1905+1G>A)", "rs3918290", "1-97450058-C-T", "No function", 0.0, True, "pooled", "AMP Tier 1"),
    ("DPYD", "*13 (c.1679T>G)", "rs55886062", "1-97515787-A-C", "No function", 0.0, True, "pooled", "AMP Tier 1"),
    ("DPYD", "c.2846A>T (p.Asp949Val)", "rs67376798", "1-97082391-T-A", "Decreased function", 0.5, True, "pooled", "AMP Tier 1"),
    ("DPYD", "HapB3 causal (c.1129-5923C>G)", "rs75017182", "1-97579893-G-C", "Decreased function", 0.5, True, "genome", "AMP Tier 1; WGS"),
    ("DPYD", "c.557A>G (p.Tyr186Cys)", "rs115232898", "1-97699474-T-C", "Decreased function", 0.5, False, "pooled", "AMP Tier 1"),
    ("DPYD", "c.868A>G (p.Lys290Glu)", "rs146356975", "1-97595149-T-C", "Decreased function", 0.5, False, "pooled", "AMP Tier 1"),
    ("DPYD", "c.2279C>T", "rs112766203", "1-97305279-G-A", "Decreased function", 0.5, False, "pooled", "AMP Tier 1"),
    ("DPYD", "c.1314T>G", "rs186169810", "1-97573785-A-C", "Decreased function", 0.5, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.1774C>T", "rs59086055", "1-97450190-G-A", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.703C>T (*8)", "rs1801266", "1-97691776-G-A", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.1156G>T (*12)", "rs78060119", "1-97573943-C-A", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.2983G>T (*10)", "rs1801268", "1-97079071-C-A", "No function", 0.0, False, "pooled", "CPIC Expanded (AC=4 global; 3 NFE)"),
    ("DPYD", "c.2639G>T", "rs55674432", "1-97098616-C-A", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.61C>T (*11)", "rs72549310", "1-97883353-G-A", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.1475C>T", "rs72549304", "1-97549609-G-A", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.1898delC (*3)", "rs72549303", "1-97450065-TG-T", "No function", 0.0, False, "genome", "WGS-only QC-PASS"),
    ("DPYD", "c.1024G>A", "rs183385770", "1-97593322-C-T", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.601A>C", "rs72549308", "1-97699430-T-G", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.1057C>T", "rs143154602", "1-97593289-G-A", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.1775G>A", "rs138616379", "1-97450189-C-T", "No function", 0.0, False, "pooled", "CPIC Expanded"),
    ("DPYD", "c.2933A>G", "rs72547601", "1-97079121-T-C", "No function", 0.0, False, "genome", "WGS-only QC-PASS"),

    ("UGT1A1", "*28 (TA7 promoter)", "rs3064744", "2-233760233-C-CAT", "Decreased function", 0.5, True, "genome", "Promoter WGS"),
    ("UGT1A1", "*37 (TA8 promoter)", "rs3064744", "2-233760233-C-CATAT", "Decreased function", 0.5, False, "genome", "Promoter WGS"),
    ("UGT1A1", "*6 (c.211G>A)", "rs4148323", "2-233760498-G-A", "Decreased function", 0.5, False, "pooled", ""),
    ("UGT1A1", "*27 (c.686C>A)", "rs35350960", "2-233760973-C-A", "Decreased function", 0.5, False, "pooled", ""),

    ("TPMT", "*2 (c.238G>C)", "rs1800462", "6-18143724-C-G", "No function", 0.0, True, "pooled", ""),
    ("TPMT", "*3B_tag (c.460G>A)", "rs1800460", "6-18138997-C-T", "No function", 0.0, True, "pooled", ""),
    ("TPMT", "*3C_tag (c.719A>G)", "rs1142345", "6-18130687-T-C", "No function", 0.0, True, "pooled", ""),
    ("TPMT", "*4 (c.626-1G>A)", "rs1800584", "6-18130781-C-T", "No function", 0.0, False, "pooled", ""),
    ("TPMT", "*8 (c.644G>A)", "rs56161402", "6-18130762-C-T", "Decreased function", 0.5, False, "pooled", "Het = NM per CPIC 2025"),

    ("NUDT15", "c.415C>T (shared *3/*2 marker)", "rs116855232", "13-48045719-C-T", "No function", 0.0, False, "pooled", "*2 subsumed in c.415C>T"),
    ("NUDT15", "*4 (c.416G>A, p.Arg139His)", "rs147390019", "13-48045720-G-A", "No function", 0.0, False, "pooled", "CPIC 2025 No function"),
    ("NUDT15", "*5 (c.52G>A)", "rs186364861", "13-48037798-G-A", "Decreased function", 0.5, False, "pooled", "Het = NM per CPIC 2025"),
    ("NUDT15", "*9 (c.50_55del)", "rs746071566", "13-48037782-AGGAGTC-A", "No function", 0.0, False, "pooled", ""),

    # CYP2D6: canonical NM_000106.6 coding HGVS + GRCh38 coordinates
    ("CYP2D6", "c.775del (*3 probe)", "rs35742686", "22-42128241-CT-C", "No function marker", 0.0, True, "pooled", "NM_000106.6"),
    ("CYP2D6", "c.506-1G>A (*4 probe)", "rs3892097", "22-42128945-C-T", "No function marker", 0.0, True, "pooled", "NM_000106.6"),
    ("CYP2D6", "c.454del (*6 probe)", "rs5030655", "22-42129083-CA-C", "No function marker", 0.0, True, "pooled", "NM_000106.6"),
    ("CYP2D6", "c.100C>T (*10/*4 shared probe)", "rs1065852", "22-42130692-G-A", "Shared decreased/*4 marker", 0.25, False, "pooled", "NM_000106.6"),
    ("CYP2D6", "c.320C>T (*17 probe)", "rs28371706", "22-42129770-G-A", "Decreased function marker", 0.5, False, "pooled", "NM_000106.6"),
    ("CYP2D6", "c.1012G>A (p.Val338Met; *29 probe)", "rs59421388", "22-42127608-C-T", "Partial *29 haplotype marker", 0.5, False, "pooled", "NG_008376.4:g.8203G>A"),
    ("CYP2D6", "c.985+39G>A (*41 probe)", "rs28371725", "22-42127803-C-T", "Decreased function marker", 0.25, False, "pooled", "NM_000106.6"),
    ("CYP2D6", "c.841_843del (*9 probe)", "rs5030656", "22-42128173-CCTT-C", "Decreased function marker", 0.25, False, "pooled", "NM_000106.6"),

    ("CYP2C19", "*2 (c.681G>A)", "rs4244285", "10-94781859-G-A", "No function", 0.0, True, "pooled", ""),
    ("CYP2C19", "*3 (c.636G>A)", "rs4986893", "10-94780653-G-A", "No function", 0.0, False, "pooled", ""),
    ("CYP2C19", "*4 (c.1A>G)", "rs28399504", "10-94762706-A-G", "No function", 0.0, False, "pooled", ""),
    ("CYP2C19", "*8 (c.358T>C)", "rs41291556", "10-94775416-T-C", "No function", 0.0, False, "pooled", ""),
    ("CYP2C19", "*35_tag (c.332-23A>G)", "rs12769205", "10-94775367-A-G", "No function", 0.0, False, "pooled", "Coupled nested cis-overlap"),
]

SENSITIVITY_VARIANTS = {
    "DPYD_HapB3_exonic_proxy": "1-97573863-C-T",      # rs56038477 c.1236G>A
    "UGT1A1_star80_proxy": "2-233759924-C-T",         # rs887829
    "DPYD_c1601GA_neg_control": "1-97515865-C-T",     # rs1801158 normal function
    "CYP2C19_star17_inc_func": "10-94761900-C-T",     # rs12248560 increased function (WGS)
    "NUDT15_c50_55dup_star2_star6": "13-48037782-A-AGGAGTC",  # rs746071566 c.50_55dup (*2/*6)
}

TESTING_RANK = {
    "Testing Required": 4, "Testing Recommended": 3, "Actionable PGx": 2,
    "Informative PGx": 1, "No Clinical PGx": 0, "": 0,
}

# Non-systemic-pretreatment conditional ClinPGx records excluded in primary on-label coding
CONDITIONAL_EXCLUDE_PIDS = {
    "PA166184450",  # Swissmedic fluorouracil (Efudix topical / prior brivudine exposure)
    "PA166104810",  # FDA mercaptopurine (reactive testing after severe myelosuppression)
}

DPWG_PUBLISHED_ONCO = {
    ("fluorouracil", "DPYD"): {"tier": "Testing Essential (Published DPWG)", "rank": 4, "pmid": "31745289"},
    ("capecitabine", "DPYD"): {"tier": "Testing Essential (Published DPWG)", "rank": 4, "pmid": "31745289"},
    ("irinotecan", "UGT1A1"): {"tier": "Testing Essential (Published DPWG)", "rank": 4, "pmid": "36443464"},
}


def rhu_float(val: float, nd: int = 1) -> float:
    q = Decimal("1") if nd == 0 else Decimal("1." + "0" * nd)
    return float(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def rhu_ratio_pct_float(num: int, den: int, nd: int = 1) -> float:
    if den <= 0:
        return 0.0
    val = (Decimal(int(num)) * Decimal(100)) / Decimal(int(den))
    q = Decimal("1") if nd == 0 else Decimal("1." + "0" * nd)
    return float(val.quantize(q, rounding=ROUND_HALF_UP))


def wilson_ci(ac: int, an: int, z: float = 1.959963984540054):
    if an <= 0:
        return None, None
    p = ac / an
    denom = 1.0 + (z * z) / an
    ctr = (p + (z * z) / (2.0 * an)) / denom
    hlf = (z * math.sqrt((p * (1.0 - p) + (z * z) / (4.0 * an)) / an)) / denom
    return max(0.0, ctr - hlf), min(1.0, ctr + hlf)


def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return []
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for r in range(n - 1, -1, -1):
        idx = order[r]
        val = min(prev, p[idx] * n / (r + 1))
        q[idx] = val
        prev = val
    return q.tolist()


def get_qc_pass_af(vobj, mode="pooled"):
    ex = vobj.get("exome") or {}
    ge = vobj.get("genome") or {}
    ex_pass = (ex.get("filters") == []) and (ex.get("an") or 0) > 0
    ge_pass = (ge.get("filters") == []) and (ge.get("an") or 0) > 0
    ex_pops = {p["id"]: p for p in (ex.get("populations") or [])} if ex_pass else {}
    ge_pops = {p["id"]: p for p in (ge.get("populations") or [])} if ge_pass else {}

    out = {}
    for anc in ANCESTRIES:
        ac = an = hom = 0
        if mode == "pooled":
            if anc in ex_pops:
                ac += ex_pops[anc]["ac"]; an += ex_pops[anc]["an"]; hom += int(ex_pops[anc].get("homozygote_count") or 0)
            if anc in ge_pops:
                ac += ge_pops[anc]["ac"]; an += ge_pops[anc]["an"]; hom += int(ge_pops[anc].get("homozygote_count") or 0)
        elif mode == "exome" and anc in ex_pops:
            ac, an, hom = ex_pops[anc]["ac"], ex_pops[anc]["an"], int(ex_pops[anc].get("homozygote_count") or 0)
        elif mode == "genome" and anc in ge_pops:
            ac, an, hom = ge_pops[anc]["ac"], ge_pops[anc]["an"], int(ge_pops[anc].get("homozygote_count") or 0)
        if an > 0:
            af = ac / an
            lo, hi = wilson_ci(ac, an)
        else:
            af, lo, hi = None, None, None
        assert (an > 0) == (af is not None)
        out[anc] = {"ac": int(ac), "an": int(an), "hom": int(hom), "af": af, "ci_lo": lo, "ci_hi": hi}

    g_ac = g_an = g_hom = 0
    if mode in ("pooled", "exome") and ex_pass:
        g_ac += ex["ac"]; g_an += ex["an"]; g_hom += int(ex.get("homozygote_count") or 0)
    if mode in ("pooled", "genome") and ge_pass:
        g_ac += ge["ac"]; g_an += ge["an"]; g_hom += int(ge.get("homozygote_count") or 0)
    g_af, g_lo, g_hi = (g_ac / g_an, *wilson_ci(g_ac, g_an)) if g_an > 0 else (None, None, None)
    assert (g_an > 0) == (g_af is not None)
    out["global"] = {"ac": int(g_ac), "an": int(g_an), "hom": int(g_hom), "af": g_af, "ci_lo": g_lo, "ci_hi": g_hi}
    out["_meta"] = {"exome_pass": ex_pass, "genome_pass": ge_pass, "mode_used": mode}
    return out


def cohen_kappa_fixed_ordinal(y1, y2, weights="linear", max_cat=4):
    """Fixed 0..max_cat ordinal linear-weighted Cohen's kappa; returns None when denominator == 0."""
    y1, y2 = np.asarray(y1, dtype=int), np.asarray(y2, dtype=int)
    n = len(y1)
    if n < 2:
        return None
    k = max_cat + 1
    O = np.zeros((k, k), dtype=float)
    for a, b in zip(y1, y2):
        O[a, b] += 1.0
    O /= n
    E = np.outer(O.sum(axis=1), O.sum(axis=0))
    W = np.zeros((k, k), dtype=float)
    for i in range(k):
        for j in range(k):
            W[i, j] = abs(i - j) / float(max_cat) if weights == "linear" else (0.0 if i == j else 1.0)
    den = float((W * E).sum())
    if den <= 1e-12:
        return None
    return float(1.0 - float((W * O).sum()) / den)


def compute_gnomad_pillar(gnomad_raw, cpic_raw, nudt8_raw=None):
    vdet = gnomad_raw["variant_details"]
    v594 = vdet["22-42127608-C-T"]
    canon_tcs = [tc for tc in (v594.get("transcript_consequences") or []) if tc.get("canonical") and tc.get("gene_symbol") == "CYP2D6"]
    assert canon_tcs and canon_tcs[0].get("hgvsc") == "c.1012G>A"

    # Wider retrieval archive QC audit (72 retrieved variants -> 5 non-PASS exome variant-layer records)
    qc_audit = {"total_variants_queried_archive": len(vdet), "non_pass_archive_layers": []}
    for vid, v in vdet.items():
        for layer in ("exome", "genome"):
            obj = v.get(layer) or {}
            filt = obj.get("filters")
            if filt is not None and filt != []:
                qc_audit["non_pass_archive_layers"].append({"variant_id": vid, "layer": layer, "filters": filt})

    variant_table, vmap = [], {}
    an_zero_anc, an_zero_glob = 0, 0
    for gene, allele, rsid, vid, func, as_val, narrow, mode, note in VARIANT_SPEC:
        vobj = vdet[vid]
        tcs = [tc for tc in (vobj.get("transcript_consequences") or []) if tc.get("canonical") and tc.get("gene_symbol") == gene]
        hgvsc = (tcs[0].get("hgvsc") or "") if tcs else ""
        hgvsp = (tcs[0].get("hgvsp") or "") if tcs else ""
        prim = get_qc_pass_af(vobj, mode=mode)
        ex_only = get_qc_pass_af(vobj, mode="exome")
        ge_only = get_qc_pass_af(vobj, mode="genome")
        for ld in (prim, ex_only, ge_only):
            for anc in ANCESTRIES:
                if ld[anc]["an"] == 0:
                    assert ld[anc]["af"] is None
                    an_zero_anc += 1
            if ld["global"]["an"] == 0:
                assert ld["global"]["af"] is None
                an_zero_glob += 1
        row = {
            "gene": gene, "allele": allele, "rsid": rsid, "variant_id": vid,
            "hgvsc_canonical": hgvsc, "hgvsp_canonical": hgvsp,
            "cpic_func": func, "as_val": as_val, "narrow_panel": narrow,
            "amp_tier1_dpyd": (gene == "DPYD" and rsid in AMP_TIER1_DPYD_RSIDS),
            "primary_layer": mode, "note": note,
            "primary": prim, "exome": ex_only, "genome": ge_only,
        }
        variant_table.append(row)
        vmap[(gene, allele)] = row

    sens_vmap = {
        k: {
            "variant_id": vid,
            "pooled": get_qc_pass_af(vdet[vid], "pooled"),
            "exome": get_qc_pass_af(vdet[vid], "exome"),
            "genome": get_qc_pass_af(vdet[vid], "genome"),
        }
        for k, vid in SENSITIVITY_VARIANTS.items()
    }
    if nudt8_raw and nudt8_raw.get("variant"):
        v8 = nudt8_raw["variant"]
        sens_vmap["NUDT15_star8_dec_func"] = {
            "variant_id": v8["variant_id"],
            "pooled": get_qc_pass_af(v8, "pooled"),
            "exome": get_qc_pass_af(v8, "exome"),
            "genome": get_qc_pass_af(v8, "genome"),
        }

    # Exact 329 observed allele-level Fisher tests vs NFE (47 variants x 7 non-NFE ancestries) + BH-FDR
    enrich_records = []
    for r in variant_table:
        nfe_ac, nfe_an, nfe_af = r["primary"]["nfe"]["ac"], r["primary"]["nfe"]["an"], r["primary"]["nfe"]["af"]
        for anc in [a for a in ANCESTRIES if a != "nfe"]:
            ac, an, af = r["primary"][anc]["ac"], r["primary"][anc]["an"], r["primary"][anc]["af"]
            if an > 0 and nfe_an > 0:
                _, pval = stats.fisher_exact([[ac, an - ac], [nfe_ac, nfe_an - nfe_ac]], alternative="two-sided")
                if nfe_af and nfe_af > 0:
                    fold = af / nfe_af; is_haldane = False
                elif ac > 0:
                    fold = ((ac + 0.5) / (an + 1.0)) / (0.5 / (nfe_an + 1.0)); is_haldane = True
                else:
                    fold = 1.0; is_haldane = False
            else:
                pval, fold, is_haldane = None, None, False
            enrich_records.append({
                "gene": r["gene"], "allele": r["allele"], "rsid": r["rsid"], "anc": anc,
                "ac": ac, "an": an, "af": af, "nfe_af": nfe_af, "fold_vs_nfe": fold,
                "is_haldane": is_haldane, "p_fisher": float(pval) if pval is not None else None,
            })
    valid_i = [i for i, e in enumerate(enrich_records) if e["p_fisher"] is not None]
    assert len(valid_i) == 47 * 7 == 329
    for i, qv in zip(valid_i, bh_adjust([enrich_records[i]["p_fisher"] for i in valid_i])):
        enrich_records[i]["q_bh"] = float(qv)
    enrich_lookup = {(e["rsid"], e["allele"], e["anc"]): e for e in enrich_records}

    # Empirical observed homozygote_count check vs HWE (store exact unrounded rates + single-step ROUND_HALF_UP!)
    hom_calibration = []
    for gene, allele, anc_list in [
        ("UGT1A1", "*6 (c.211G>A)", ["eas", "sas", "amr", "nfe"]),
        ("NUDT15", "c.415C>T (shared *3/*2 marker)", ["eas", "sas", "amr", "nfe"]),
        ("CYP2C19", "*2 (c.681G>A)", ["eas", "sas", "afr", "nfe"]),
    ]:
        r = vmap[(gene, allele)]
        for anc in anc_list:
            c = r["primary"][anc]
            dip_n = c["an"] // 2
            obs_hom_rate = c["hom"] / dip_n if dip_n > 0 else None
            exp_hwe_rate = (c["af"] ** 2) if c["af"] is not None else None
            car_hwe_rate = (1.0 - (1.0 - c["af"]) ** 2) if c["af"] is not None else None
            car_obs_rate = (2.0 * c["af"] - obs_hom_rate) if (obs_hom_rate is not None and c["af"] is not None) else None
            hom_calibration.append({
                "gene": gene, "allele": allele, "anc": anc.upper(),
                "observed_hom": c["hom"], "diploid_equiv_n": dip_n,
                "obs_hom_rate": obs_hom_rate,
                "exp_hwe_rate": exp_hwe_rate,
                "ratio_obs_to_hwe_exact": (obs_hom_rate / exp_hwe_rate) if (obs_hom_rate is not None and exp_hwe_rate and exp_hwe_rate > 0) else None,
                "car_hwe_rate": car_hwe_rate,
                "car_obs_rate": car_obs_rate,
                "obs_hom_pct": rhu_float(100.0 * obs_hom_rate, 3) if obs_hom_rate is not None else None,
                "hwe_exp_pct": rhu_float(100.0 * exp_hwe_rate, 3) if exp_hwe_rate is not None else None,
                "ratio_obs_to_hwe": rhu_float(obs_hom_rate / exp_hwe_rate, 3) if (obs_hom_rate is not None and exp_hwe_rate and exp_hwe_rate > 0) else None,
                "car_hwe_pct": rhu_float(100.0 * car_hwe_rate, 2) if car_hwe_rate is not None else None,
                "car_obs_pct": rhu_float(100.0 * car_obs_rate, 2) if car_obs_rate is not None else None,
                "car_hwe_minus_obs_pp": rhu_float(100.0 * (car_hwe_rate - car_obs_rate), 2) if (car_hwe_rate is not None and car_obs_rate is not None) else None,
            })

    # Conditional HWE modeling with AMP Tier 1 7-var DPYD, CPIC 2025 NUDT15*4-inclusive thiopurines,
    # DPYD CPIC Activity Score (AS<=0.5 PM vs AS 1.0-1.5 IM), CYP2C19 coupled nested bootstrap + IM/PM/*17,
    # and per-10,000 rescued metrics.
    def calc_hwe(layer_override=None, ugt_use_star80=False, dpyd_hapb3_exome_proxy=False,
                 matched_17site_dpyd=False, ugt27_nested_in_28=False,
                 include_nudt15_star4=True, include_nudt15_star8=False,
                 extra_nudt15_star6_by_anc=None, run_mc=False):
        rng = np.random.default_rng(20261229)
        B = 10000 if run_mc else 0
        res = {g: {} for g in ["DPYD", "UGT1A1", "THIOPURINE_VARIANT", "THIOPURINE_CPIC2025_PHENO", "CYP2C19"]}
        fallbacks_used = set()

        def get_cell(gene, allele, anc):
            r = vmap[(gene, allele)]
            if layer_override in ("exome", "genome"):
                c = r[layer_override][anc]
                if c["an"] == 0:
                    fallbacks_used.add(f"{gene}:{allele} ({layer_override}->primary)")
                    return r["primary"][anc]
                return c
            return r["primary"][anc]

        def draw_p(cell):
            return rng.binomial(cell["an"], cell["af"], size=B) / float(cell["an"])

        for anc in ANCESTRIES:
            # --- 1. DPYD (Legacy 4-var vs 2024 AMP Tier 1 7-var vs Expanded 21-var + Activity Score) ---
            dpyd_rows = [r for r in variant_table if r["gene"] == "DPYD"]
            if matched_17site_dpyd:
                skip_rs = {"rs72549303", "rs72547601", "rs1801268", "rs55674432"}
                dpyd_rows = [r for r in dpyd_rows if r["rsid"] not in skip_rs]

            def dpyd_cell(r):
                if r["rsid"] == "rs75017182" and (dpyd_hapb3_exome_proxy or matched_17site_dpyd):
                    lay = layer_override if layer_override in ("exome", "genome") else "pooled"
                    return sens_vmap["DPYD_HapB3_exonic_proxy"][lay][anc]
                return get_cell("DPYD", r["allele"], anc)

            nar_rows = [r for r in dpyd_rows if r["narrow_panel"]]
            amp_rows = [r for r in dpyd_rows if r["amp_tier1_dpyd"]]

            def dpyd_as_decomp(sub_rows):
                q0 = sum(dpyd_cell(r)["af"] for r in sub_rows if r["as_val"] == 0.0)
                q5 = sum(dpyd_cell(r)["af"] for r in sub_rows if r["as_val"] == 0.5)
                q_tot = q0 + q5
                p1 = max(0.0, 1.0 - q_tot)
                pm = q0 ** 2 + 2.0 * q0 * q5          # AS 0.0 (NF/NF) + AS 0.5 (NF/DF): contraindicated PM
                as10 = 2.0 * p1 * q0 + q5 ** 2        # AS 1.0 (NF/Normal + DF/DF): IM (50% reduction)
                as15 = 2.0 * p1 * q5                  # AS 1.5 (DF/Normal): IM (50% reduction)
                im = as10 + as15
                car = 1.0 - (1.0 - q_tot) ** 2
                assert abs((pm + im) - car) < 1e-12
                return {"q_nf": q0, "q_df": q5, "pm_as_le_05": pm, "im_as_10": as10, "im_as_15": as15, "im_as_10_15": im, "carrier": car}

            as_nar = dpyd_as_decomp(nar_rows)
            as_amp = dpyd_as_decomp(amp_rows)
            as_exp = dpyd_as_decomp(dpyd_rows)
            car_nar, car_amp, car_exp = as_nar["carrier"], as_amp["carrier"], as_exp["carrier"]
            fnr_nar = max(0.0, 1.0 - car_nar / car_exp) if car_exp > 0 else None
            fnr_amp = max(0.0, 1.0 - car_amp / car_exp) if car_exp > 0 else None

            d_out = {
                "carrier_narrow": car_nar, "carrier_amp_tier1": car_amp, "carrier_expanded": car_exp,
                "abs_gap_legacy_pp": (car_exp - car_nar) * 100.0,
                "abs_gap_amp_pp": (car_exp - car_amp) * 100.0,
                "rescued_per_10k_amp_vs_legacy": (car_amp - car_nar) * 10000.0,
                "rescued_per_10k_exp_vs_legacy": (car_exp - car_nar) * 10000.0,
                "fnr_missed": fnr_nar, "fnr_amp_tier1_residual": fnr_amp,
                "activity_score": {"legacy": as_nar, "amp_tier1": as_amp, "expanded": as_exp},
            }
            if run_mc:
                p_draws = [draw_p(dpyd_cell(r)) for r in dpyd_rows]
                qn_b = sum((p_draws[i] for i, r in enumerate(dpyd_rows) if r["narrow_panel"]), np.zeros(B, dtype=float))
                qa_b = sum((p_draws[i] for i, r in enumerate(dpyd_rows) if r["amp_tier1_dpyd"]), np.zeros(B, dtype=float))
                qe_b = sum(p_draws, np.zeros(B, dtype=float))
                assert int(np.sum(qn_b > qa_b + 1e-15)) == 0 and int(np.sum(qa_b > qe_b + 1e-15)) == 0
                cn_b = 1.0 - (1.0 - np.clip(qn_b, 0, 1)) ** 2
                ca_b = 1.0 - (1.0 - np.clip(qa_b, 0, 1)) ** 2
                ce_b = 1.0 - (1.0 - np.clip(qe_b, 0, 1)) ** 2
                fnr_b = np.where(ce_b > 0, np.clip(1.0 - cn_b / ce_b, 0, 1), np.nan)
                fnra_b = np.where(ce_b > 0, np.clip(1.0 - ca_b / ce_b, 0, 1), np.nan)
                d_out["nesting_violations_out_of_10000"] = 0
                d_out["carrier_expanded_ci"] = [float(np.nanpercentile(ce_b, 2.5)), float(np.nanpercentile(ce_b, 97.5))]
                d_out["carrier_amp_ci"] = [float(np.nanpercentile(ca_b, 2.5)), float(np.nanpercentile(ca_b, 97.5))]
                d_out["fnr_ci"] = [float(np.nanpercentile(fnr_b, 2.5)), float(np.nanpercentile(fnr_b, 97.5))]
                d_out["fnr_amp_ci"] = [float(np.nanpercentile(fnra_b, 2.5)), float(np.nanpercentile(fnra_b, 97.5))]
            res["DPYD"][anc] = d_out

            # --- 2. UGT1A1 (*28-only vs *28+*37+*6+*27) ---
            c_u28 = sens_vmap["UGT1A1_star80_proxy"]["genome"][anc] if ugt_use_star80 else get_cell("UGT1A1", "*28 (TA7 promoter)", anc)
            c_u37 = None if ugt_use_star80 else get_cell("UGT1A1", "*37 (TA8 promoter)", anc)
            c_u6 = get_cell("UGT1A1", "*6 (c.211G>A)", anc)
            c_u27 = get_cell("UGT1A1", "*27 (c.686C>A)", anc)
            u28 = c_u28["af"]
            u37 = 0.0 if c_u37 is None else c_u37["af"]
            u6 = c_u6["af"]
            u27_add = 0.0 if ugt27_nested_in_28 else c_u27["af"]
            pm_nar = u28 ** 2
            pm_exp = (u28 + u37 + u6 + u27_add) ** 2
            fnr_u = max(0.0, 1.0 - pm_nar / pm_exp) if pm_exp > 0 else None
            u_out = {
                "pm_narrow": pm_nar, "pm_expanded": pm_exp,
                "abs_gap_pp": (pm_exp - pm_nar) * 100.0,
                "rescued_per_10k": (pm_exp - pm_nar) * 10000.0,
                "compound_28_6": 2.0 * u28 * u6, "hom_6_6": u6 ** 2,
                "fnr_missed": fnr_u,
            }
            if run_mc:
                p28 = draw_p(c_u28)
                p37 = np.zeros(B) if c_u37 is None else draw_p(c_u37)
                p6 = draw_p(c_u6)
                p27 = np.zeros(B) if ugt27_nested_in_28 else draw_p(c_u27)
                pmn_b = np.clip(p28, 0, 1) ** 2
                pme_b = np.clip(p28 + p37 + p6 + p27, 0, 1) ** 2
                fnru_b = np.where(pme_b > 0, np.clip(1.0 - pmn_b / pme_b, 0, 1), np.nan)
                u_out["pm_expanded_ci"] = [float(np.nanpercentile(pme_b, 2.5)), float(np.nanpercentile(pme_b, 97.5))]
                u_out["fnr_ci"] = [float(np.nanpercentile(fnru_b, 2.5)), float(np.nanpercentile(fnru_b, 97.5))]
            res["UGT1A1"][anc] = u_out

            # --- 3. Thiopurines: Variant-Carriage AND CPIC 2025 Phenotype-Actionable (incorporating NUDT15*4!) ---
            c_t2, c_t3b, c_t3c, c_t4, c_t8 = [
                get_cell("TPMT", a, anc)
                for a in ("*2 (c.238G>C)", "*3B_tag (c.460G>A)", "*3C_tag (c.719A>G)", "*4 (c.626-1G>A)", "*8 (c.644G>A)")
            ]
            c_n3 = get_cell("NUDT15", "c.415C>T (shared *3/*2 marker)", anc)
            c_n4 = get_cell("NUDT15", "*4 (c.416G>A, p.Arg139His)", anc)
            c_n5 = get_cell("NUDT15", "*5 (c.52G>A)", anc)
            c_n9 = get_cell("NUDT15", "*9 (c.50_55del)", anc)
            af_n4 = c_n4["af"] if include_nudt15_star4 else 0.0
            af_n8 = 0.0
            if include_nudt15_star8 and "NUDT15_star8_dec_func" in sens_vmap:
                af_n8 = sens_vmap["NUDT15_star8_dec_func"]["pooled"][anc]["af"] or 0.0
            af_n6 = float((extra_nudt15_star6_by_anc or {}).get(anc, 0.0))

            qt_nofunc_nar = c_t2["af"] + max(c_t3b["af"], c_t3c["af"])
            qt_nofunc_exp = qt_nofunc_nar + c_t4["af"]
            qt_dec = c_t8["af"]
            qn_nofunc = c_n3["af"] + af_n4 + c_n9["af"] + af_n6
            qn_dec = c_n5["af"] + af_n8

            # (A) Any variant carriage (>=1 functional allele)
            pt_nar_v = 1.0 - (1.0 - qt_nofunc_nar) ** 2
            pt_exp_v = 1.0 - (1.0 - (qt_nofunc_exp + qt_dec)) ** 2
            pn_exp_v = 1.0 - (1.0 - (qn_nofunc + qn_dec)) ** 2
            pj_exp_v = 1.0 - (1.0 - pt_exp_v) * (1.0 - pn_exp_v)
            fnr_v = max(0.0, 1.0 - pt_nar_v / pj_exp_v) if pj_exp_v > 0 else None

            # (B) CPIC 2025 phenotype-actionable: 1 - (1 - q_NF)^2 + q_DF^2
            # Note: 1 - (1 - q_NF)^2 = q_NF^2 + 2*(1-q_NF-q_DF)*q_NF + 2*q_NF*q_DF already includes NF/DF compound hets!
            pt_exp_ph = min(1.0, (1.0 - (1.0 - qt_nofunc_exp) ** 2) + (qt_dec ** 2))
            pn_exp_ph = min(1.0, (1.0 - (1.0 - qn_nofunc) ** 2) + (qn_dec ** 2))
            pj_exp_ph = 1.0 - (1.0 - pt_exp_ph) * (1.0 - pn_exp_ph)
            fnr_ph = max(0.0, 1.0 - pt_nar_v / pj_exp_ph) if pj_exp_ph > 0 else None

            tv_out = {
                "carrier_narrow": pt_nar_v, "carrier_expanded": pj_exp_v,
                "abs_gap_pp": (pj_exp_v - pt_nar_v) * 100.0,
                "rescued_per_10k": (pj_exp_v - pt_nar_v) * 10000.0,
                "fnr_missed": fnr_v,
            }
            tp_out = {
                "actionable_narrow": pt_nar_v, "actionable_expanded": pj_exp_ph,
                "abs_gap_pp": (pj_exp_ph - pt_nar_v) * 100.0,
                "rescued_per_10k": (pj_exp_ph - pt_nar_v) * 10000.0,
                "fnr_missed": fnr_ph,
            }
            if run_mc:
                pt2, pt3b, pt3c, pt4, pt8 = [draw_p(x) for x in (c_t2, c_t3b, c_t3c, c_t4, c_t8)]
                pn3, pn4, pn5, pn9 = [draw_p(x) for x in (c_n3, c_n4, c_n5, c_n9)]
                if not include_nudt15_star4:
                    pn4 = np.zeros(B, dtype=float)
                qtn = np.clip(pt2 + np.maximum(pt3b, pt3c), 0, 1)
                qte_nf = np.clip(qtn + pt4, 0, 1)
                qne_nf = np.clip(pn3 + pn4 + pn9 + af_n6, 0, 1)
                cn_b = 1.0 - (1.0 - qtn) ** 2
                cv_b = 1.0 - ((1.0 - np.clip(qte_nf + pt8, 0, 1)) ** 2) * ((1.0 - np.clip(qne_nf + pn5 + af_n8, 0, 1)) ** 2)
                fnrv_b = np.where(cv_b > 0, np.clip(1.0 - cn_b / cv_b, 0, 1), np.nan)
                tv_out["carrier_expanded_ci"] = [float(np.nanpercentile(cv_b, 2.5)), float(np.nanpercentile(cv_b, 97.5))]
                tv_out["fnr_ci"] = [float(np.nanpercentile(fnrv_b, 2.5)), float(np.nanpercentile(fnrv_b, 97.5))]

                ptp = np.clip((1.0 - (1.0 - qte_nf) ** 2) + pt8 ** 2, 0, 1)
                pnp = np.clip((1.0 - (1.0 - qne_nf) ** 2) + (pn5 + af_n8) ** 2, 0, 1)
                cp_b = 1.0 - (1.0 - ptp) * (1.0 - pnp)
                fnrp_b = np.where(cp_b > 0, np.clip(1.0 - cn_b / cp_b, 0, 1), np.nan)
                tp_out["actionable_expanded_ci"] = [float(np.nanpercentile(cp_b, 2.5)), float(np.nanpercentile(cp_b, 97.5))]
                tp_out["fnr_ci"] = [float(np.nanpercentile(fnrp_b, 2.5)), float(np.nanpercentile(fnrp_b, 97.5))]
            res["THIOPURINE_VARIANT"][anc] = tv_out
            res["THIOPURINE_CPIC2025_PHENO"][anc] = tp_out

            # --- 4. CYP2C19 (Coupled nested *2/*35 primary CI + IM/PM split + *17 sensitivity!) ---
            c_c2, c_c3, c_c4, c_c8, c_c35 = [
                get_cell("CYP2C19", a, anc)
                for a in ("*2 (c.681G>A)", "*3 (c.636G>A)", "*4 (c.1A>G)", "*8 (c.358T>C)", "*35_tag (c.332-23A>G)")
            ]
            c_c17 = sens_vmap["CYP2C19_star17_inc_func"]["genome"][anc]
            qc_n = c_c2["af"]
            p_ex = max(0.0, c_c35["af"] - qc_n)
            qc_e = qc_n + c_c3["af"] + c_c4["af"] + c_c8["af"] + p_ex
            cc_n, cc_e = 1.0 - (1.0 - qc_n) ** 2, 1.0 - (1.0 - qc_e) ** 2
            pm_n, pm_e = qc_n ** 2, qc_e ** 2
            im_n, im_e = 2.0 * qc_n * (1.0 - qc_n), 2.0 * qc_e * (1.0 - qc_e)
            fnr_c = max(0.0, 1.0 - cc_n / cc_e) if cc_e > 0 else None
            fnr_pm = max(0.0, 1.0 - pm_n / pm_e) if pm_e > 0 else None
            q17 = c_c17["af"] or 0.0
            p1_19 = max(0.0, 1.0 - qc_e - q17)
            rm_17 = 2.0 * p1_19 * q17
            um_17 = q17 ** 2
            lof_17 = 2.0 * qc_e * q17

            c19_out = {
                "carrier_narrow": cc_n, "carrier_expanded": cc_e,
                "abs_gap_pp": (cc_e - cc_n) * 100.0,
                "rescued_per_10k": (cc_e - cc_n) * 10000.0,
                "fnr_missed_carrier": fnr_c,
                "pm_narrow": pm_n, "pm_expanded": pm_e, "pm_gap": fnr_pm,
                "im_narrow": im_n, "im_expanded": im_e,
                "star17_wgs_af": q17, "rm_star1_star17": rm_17, "um_star17_star17": um_17, "im_lof_star17": lof_17,
            }
            if run_mc:
                pc2, pc3, pc4, pc8 = [draw_p(x) for x in (c_c2, c_c3, c_c4, c_c8)]
                # Coupled nested bootstrap for pure *35 excess (eliminates independent max(0, pc35-pc2) truncation bias!)
                n_ex = min(c_c2["an"], c_c35["an"])
                pex_b = rng.binomial(n_ex, p_ex, size=B) / float(n_ex)
                qcn_b = np.clip(pc2, 0, 1)
                qce_cpl = np.clip(pc2 + pc3 + pc4 + pc8 + pex_b, 0, 1)
                ccn_b, cce_cpl = 1.0 - (1.0 - qcn_b) ** 2, 1.0 - (1.0 - qce_cpl) ** 2
                fnrc_cpl = np.where(cce_cpl > 0, np.clip(1.0 - ccn_b / cce_cpl, 0, 1), np.nan)
                c19_out["carrier_expanded_ci"] = [float(np.nanpercentile(cce_cpl, 2.5)), float(np.nanpercentile(cce_cpl, 97.5))]
                c19_out["fnr_ci"] = [float(np.nanpercentile(fnrc_cpl, 2.5)), float(np.nanpercentile(fnrc_cpl, 97.5))]
                # Also record independent-draw CI for methodological transparency
                pc35_ind = draw_p(c_c35)
                qce_ind = np.clip(pc2 + pc3 + pc4 + pc8 + np.maximum(0.0, pc35_ind - pc2), 0, 1)
                fnrc_ind = np.where(qce_ind > 0, np.clip(1.0 - (1.0 - (1.0 - qcn_b) ** 2) / (1.0 - (1.0 - qce_ind) ** 2), 0, 1), np.nan)
                c19_out["fnr_ci_indep_sensitivity"] = [float(np.nanpercentile(fnrc_ind, 2.5)), float(np.nanpercentile(fnrc_ind, 97.5))]
            res["CYP2C19"][anc] = c19_out

        res["_fallbacks_used"] = sorted(fallbacks_used)
        return res

    primary = calc_hwe(run_mc=True)
    sens_exome_m02 = calc_hwe(layer_override="exome", dpyd_hapb3_exome_proxy=True)
    sens_genome_m03 = calc_hwe(layer_override="genome")
    sens_ugt_exome = calc_hwe(layer_override="exome")
    sens_ugt_wgs_only = calc_hwe(layer_override="genome")  # Zero fallback across all 4 UGT1A1 loci (N = 76,215 WGS)!
    sens_ugt_star80 = calc_hwe(ugt_use_star80=True)
    sens_ugt27_nested = calc_hwe(ugt27_nested_in_28=True)
    sens_dpyd_17_ex = calc_hwe(layer_override="exome", matched_17site_dpyd=True)
    sens_dpyd_17_ge = calc_hwe(layer_override="genome", matched_17site_dpyd=True)
    sens_dpyd_17_pl = calc_hwe(matched_17site_dpyd=True)

    # Thiopurine sensitivities: (1) excluding NUDT15*4, (2) adding NUDT15*8, (3) adding CPIC NUDT15*6, (4) gnomAD c.50_55dup *6 lower-bound
    sens_thio_no_star4 = calc_hwe(include_nudt15_star4=False, run_mc=True)
    sens_thio_with_star8 = calc_hwe(include_nudt15_star4=True, include_nudt15_star8=True)
    cpic_n6_freq = {"eas": 0.013, "amr": 0.0015, "nfe": 0.003, "sas": 0.002}
    sens_thio_cpic_star6 = calc_hwe(include_nudt15_star4=True, extra_nudt15_star6_by_anc=cpic_n6_freq)
    gnomad_n6_lb = {
        a: max(0.0, (sens_vmap["NUDT15_c50_55dup_star2_star6"]["pooled"][a]["af"] or 0.0)
               - (vmap[("NUDT15", "c.415C>T (shared *3/*2 marker)")]["primary"][a]["af"] or 0.0))
        for a in ANCESTRIES
    }
    sens_thio_gnomad_star6_lb = calc_hwe(include_nudt15_star4=True, extra_nudt15_star6_by_anc=gnomad_n6_lb)

    # Verify zero fallback in pure WGS-only UGT1A1!
    assert not any(fb.startswith("UGT1A1:") for fb in sens_ugt_wgs_only["_fallbacks_used"])

    # Constant 5-marker TPMT vs 5-marker TPMT + 4-marker NUDT15 (*3/*2, *4, *5, *9) sensitivity
    rng_sens = np.random.default_rng(20261230)
    B_sens = 10000
    thiopurine_const_tpmt5 = {}
    for anc in ANCESTRIES:
        c_t2, c_t3b, c_t3c, c_t4, c_t8 = [
            vmap[("TPMT", a)]["primary"][anc]
            for a in ("*2 (c.238G>C)", "*3B_tag (c.460G>A)", "*3C_tag (c.719A>G)", "*4 (c.626-1G>A)", "*8 (c.644G>A)")
        ]
        c_n3 = vmap[("NUDT15", "c.415C>T (shared *3/*2 marker)")]["primary"][anc]
        c_n4 = vmap[("NUDT15", "*4 (c.416G>A, p.Arg139His)")]["primary"][anc]
        c_n5 = vmap[("NUDT15", "*5 (c.52G>A)")]["primary"][anc]
        c_n9 = vmap[("NUDT15", "*9 (c.50_55del)")]["primary"][anc]

        qt_nf5 = c_t2["af"] + max(c_t3b["af"], c_t3c["af"]) + c_t4["af"]
        qt_dec = c_t8["af"]
        qn_nf = c_n3["af"] + c_n4["af"] + c_n9["af"]
        qn_dec = c_n5["af"]

        pt5_v = 1.0 - (1.0 - (qt_nf5 + qt_dec)) ** 2
        pn_v = 1.0 - (1.0 - (qn_nf + qn_dec)) ** 2
        pj_v = 1.0 - (1.0 - pt5_v) * (1.0 - pn_v)
        gap_t5_v = max(0.0, 1.0 - pt5_v / pj_v) if pj_v > 0 else None

        pt5_ph = min(1.0, (1.0 - (1.0 - qt_nf5) ** 2) + (qt_dec ** 2))
        pn_ph = min(1.0, (1.0 - (1.0 - qn_nf) ** 2) + (qn_dec ** 2))
        pj_ph = 1.0 - (1.0 - pt5_ph) * (1.0 - pn_ph)
        gap_t5_ph = max(0.0, 1.0 - pt5_ph / pj_ph) if pj_ph > 0 else None

        def _ds(cell):
            return rng_sens.binomial(cell["an"], cell["af"], size=B_sens) / float(cell["an"])

        pt2, pt3b, pt3c, pt4, pt8 = [_ds(x) for x in (c_t2, c_t3b, c_t3c, c_t4, c_t8)]
        pn3, pn4, pn5, pn9 = [_ds(x) for x in (c_n3, c_n4, c_n5, c_n9)]
        qtnf5_b = np.clip(pt2 + np.maximum(pt3b, pt3c) + pt4, 0, 1)
        qnnf_b = np.clip(pn3 + pn4 + pn9, 0, 1)
        ct5_vb = 1.0 - (1.0 - np.clip(qtnf5_b + pt8, 0, 1)) ** 2
        cj_vb = 1.0 - ((1.0 - np.clip(qtnf5_b + pt8, 0, 1)) ** 2) * ((1.0 - np.clip(qnnf_b + pn5, 0, 1)) ** 2)
        gt5_vb = np.where(cj_vb > 0, np.clip(1.0 - ct5_vb / cj_vb, 0, 1), np.nan)
        ct5_pb = np.clip((1.0 - (1.0 - qtnf5_b) ** 2) + pt8 ** 2, 0, 1)
        cn_pb = np.clip((1.0 - (1.0 - qnnf_b) ** 2) + pn5 ** 2, 0, 1)
        cj_pb = 1.0 - (1.0 - ct5_pb) * (1.0 - cn_pb)
        gt5_pb = np.where(cj_pb > 0, np.clip(1.0 - ct5_pb / cj_pb, 0, 1), np.nan)

        thiopurine_const_tpmt5[anc] = {
            "tpmt5_variant_carrier": pt5_v, "expanded_variant_carrier": pj_v,
            "nudt15_only_variant_gap": gap_t5_v, "nudt15_only_variant_abs_pp": (pj_v - pt5_v) * 100.0,
            "nudt15_only_variant_gap_ci": [float(np.nanpercentile(gt5_vb, 2.5)), float(np.nanpercentile(gt5_vb, 97.5))],
            "tpmt5_cpic2025_actionable": pt5_ph, "expanded_cpic2025_actionable": pj_ph,
            "nudt15_only_pheno_gap": gap_t5_ph, "nudt15_only_pheno_abs_pp": (pj_ph - pt5_ph) * 100.0,
            "nudt15_only_pheno_gap_ci": [float(np.nanpercentile(gt5_pb, 2.5)), float(np.nanpercentile(gt5_pb, 97.5))],
        }

    # CYP2D6 Single-Marker Audit (all 8 ancestries, including ASJ and FIN!)
    cyp2d6_rows = [r for r in variant_table if r["gene"] == "CYP2D6"]
    cyp2d6_audit = {}
    for anc in ANCESTRIES:
        m_dict = {}
        nar_sum = raw_exp_sum = cis_exp_sum = 0.0
        d4_af = vmap[("CYP2D6", "c.506-1G>A (*4 probe)")]["primary"][anc]["af"]
        for r in cyp2d6_rows:
            c = r["primary"][anc]
            m_dict[r["rsid"]] = {"allele": r["allele"], "hgvsc": r["hgvsc_canonical"], "ac": c["ac"], "an": c["an"], "af": c["af"], "ci_lo": c["ci_lo"], "ci_hi": c["ci_hi"]}
            if r["narrow_panel"]:
                nar_sum += c["af"]
            raw_exp_sum += c["af"]
            cis_exp_sum += max(0.0, c["af"] - d4_af) if r["rsid"] == "rs1065852" else c["af"]
        cyp2d6_audit[anc] = {
            "markers": m_dict,
            "unadjusted_af_weighted_marker_gap": max(0.0, 1.0 - nar_sum / raw_exp_sum) if raw_exp_sum > 0 else None,
            "cis_adjusted_marker_gap_sens": max(0.0, 1.0 - nar_sum / cis_exp_sum) if cis_exp_sum > 0 else None,
            "rs59421388_c1012GA_af": m_dict["rs59421388"]["af"],
            "rs59421388_c1012GA_ci": [m_dict["rs59421388"]["ci_lo"], m_dict["rs59421388"]["ci_hi"]],
            "phenotype_calling_performed": False, "rescaling_applied": False,
        }

    # CPIC SV inventory (preserving missing frequencies as None!)
    cpic_pf = cpic_raw["genes"]["CYP2D6"]["population_frequency_view"]
    cpic_to_g = {
        "Sub-Saharan African": "afr", "African American/Afro-Caribbean": "afr",
        "Latino": "amr", "East Asian": "eas", "European": "nfe",
        "Near Eastern": "mid", "Central/South Asian": "sas",
    }
    sv_by_group = defaultdict(dict)
    for row in cpic_pf:
        pg, al = row.get("population_group"), row.get("name")
        if pg in cpic_to_g and al in ("*5", "*1x2", "*2x2", "*1x≥3", "*2x≥3", "*4x2", "*10x2"):
            val = row.get("freq_weighted_avg")
            sv_by_group[pg][al] = {"freq": float(val) if val is not None else None, "n_subj": int(row.get("subjectcount") or 0)}
    cyp2d6_sv = {}
    for pg, d in sorted(sv_by_group.items()):
        dup_vals = [d[k]["freq"] for k in ("*1x2", "*2x2", "*1x≥3", "*2x≥3") if k in d and d[k]["freq"] is not None]
        miss_dups = [k for k in ("*1x2", "*2x2", "*1x≥3", "*2x≥3") if k not in d or d[k]["freq"] is None]
        cyp2d6_sv[pg] = {
            "mapped_gnomad_anc": cpic_to_g[pg],
            "star5_del_freq": d.get("*5", {}).get("freq"),
            "active_dup_observed_sum": sum(dup_vals) if dup_vals else None,
            "missing_dup_components": miss_dups,
            "n_cpic_subjects": d.get("*5", {}).get("n_subj", 0),
        }

    # UGT1A1*28 WGS vs Exome & DPYD HapB3 marginal concordance
    ugt28_comp, hapb3_comp = {}, {}
    for anc in ANCESTRIES:
        w, e = vmap[("UGT1A1", "*28 (TA7 promoter)")]["genome"][anc]["af"], vmap[("UGT1A1", "*28 (TA7 promoter)")]["exome"][anc]["af"]
        s80 = sens_vmap["UGT1A1_star80_proxy"]["genome"][anc]["af"]
        ugt28_comp[anc] = {"wgs_af": w, "exome_af": e, "star80_wgs_af": s80, "wgs_minus_exome_pp": (w - e) * 100.0}
        c_w = vmap[("DPYD", "HapB3 causal (c.1129-5923C>G)")]["genome"][anc]["af"]
        p_w = sens_vmap["DPYD_HapB3_exonic_proxy"]["genome"][anc]["af"]
        hapb3_comp[anc] = {"causal_wgs_af": c_w, "proxy_1236_wgs_af": p_w, "abs_diff_wgs_pp": abs(c_w - p_w) * 100.0}

    # DPYD c.1601G>A (rs1801158) normal-function negative control + NUDT15*8 summary
    dpyd_neg_ctrl = {anc: sens_vmap["DPYD_c1601GA_neg_control"]["pooled"][anc] for anc in ANCESTRIES + ["global"]}
    nudt15_star8_summary = (
        {anc: sens_vmap["NUDT15_star8_dec_func"]["pooled"][anc] for anc in ANCESTRIES + ["global"]}
        if "NUDT15_star8_dec_func" in sens_vmap else {}
    )

    # Flat primary variant table (47 variants) AND full per-layer wide table (Exome/Genome/Pooled + hom + Wilson CI + 329 qBH!)
    variant_summary = []
    per_layer_rows = []
    for r in variant_table:
        entry = {
            "gene": r["gene"], "allele": r["allele"], "rsid": r["rsid"], "variant_id": r["variant_id"],
            "hgvsc_canonical": r["hgvsc_canonical"], "hgvsp_canonical": r["hgvsp_canonical"],
            "cpic_func": r["cpic_func"], "as_val": r["as_val"], "narrow_panel": r["narrow_panel"],
            "amp_tier1_dpyd": r["amp_tier1_dpyd"], "primary_layer": r["primary_layer"], "note": r["note"],
            "global_ac": r["primary"]["global"]["ac"], "global_an": r["primary"]["global"]["an"],
            "global_hom": r["primary"]["global"]["hom"], "global_af": r["primary"]["global"]["af"],
        }
        for anc in ANCESTRIES:
            c = r["primary"][anc]
            entry[f"ac_{anc}"] = c["ac"]; entry[f"an_{anc}"] = c["an"]; entry[f"hom_{anc}"] = c["hom"]
            entry[f"af_{anc}"] = c["af"]; entry[f"ci_lo_{anc}"] = c["ci_lo"]; entry[f"ci_hi_{anc}"] = c["ci_hi"]
            if anc != "nfe":
                er = enrich_lookup.get((r["rsid"], r["allele"], anc))
                entry[f"p_fisher_{anc}"] = er["p_fisher"] if er else None
                entry[f"q_bh_{anc}"] = er["q_bh"] if er else None
        variant_summary.append(entry)

        for layer_name in ("primary", "exome", "genome"):
            ld = r[layer_name]
            lrow = {
                "gene": r["gene"], "allele": r["allele"], "rsid": r["rsid"], "variant_id": r["variant_id"],
                "hgvsc_canonical": r["hgvsc_canonical"], "cpic_func": r["cpic_func"],
                "narrow_panel": r["narrow_panel"], "amp_tier1_dpyd": r["amp_tier1_dpyd"],
                "primary_layer": r["primary_layer"], "layer": layer_name,
                "global_ac": ld["global"]["ac"], "global_an": ld["global"]["an"],
                "global_hom": ld["global"]["hom"], "global_af": ld["global"]["af"],
                "global_ci_lo": ld["global"]["ci_lo"], "global_ci_hi": ld["global"]["ci_hi"],
            }
            for anc in ANCESTRIES:
                c = ld[anc]
                lrow[f"ac_{anc}"] = c["ac"]; lrow[f"an_{anc}"] = c["an"]; lrow[f"hom_{anc}"] = c["hom"]
                lrow[f"af_{anc}"] = c["af"]; lrow[f"ci_lo_{anc}"] = c["ci_lo"]; lrow[f"ci_hi_{anc}"] = c["ci_hi"]
                if layer_name == "primary" and anc != "nfe":
                    er = enrich_lookup.get((r["rsid"], r["allele"], anc))
                    lrow[f"p_fisher_{anc}"] = er["p_fisher"] if er else None
                    lrow[f"q_bh_{anc}"] = er["q_bh"] if er else None
                else:
                    lrow[f"p_fisher_{anc}"] = None
                    lrow[f"q_bh_{anc}"] = None
            per_layer_rows.append(lrow)

    # Hard check of locked AFR allele frequencies + AMR NUDT15*4
    afr_y186c = vmap[("DPYD", "c.557A>G (p.Tyr186Cys)")]["primary"]["afr"]
    afr_c868 = vmap[("DPYD", "c.868A>G (p.Lys290Glu)")]["primary"]["afr"]
    afr_d6 = vmap[("CYP2D6", "c.1012G>A (p.Val338Met; *29 probe)")]["primary"]["afr"]
    amr_n4 = vmap[("NUDT15", "*4 (c.416G>A, p.Arg139His)")]["primary"]["amr"]
    assert afr_y186c["ac"] == 1542 and afr_y186c["an"] == 75006 and rhu_float(afr_y186c["af"] * 100, 3) == 2.056
    assert afr_c868["ac"] == 175 and afr_c868["an"] == 75024 and rhu_float(afr_c868["af"] * 100, 3) == 0.233
    assert afr_d6["ac"] == 6517 and afr_d6["an"] == 74326 and rhu_float(afr_d6["af"] * 100, 3) == 8.768
    assert amr_n4["ac"] == 1083 and amr_n4["an"] == 59718 and rhu_float(amr_n4["af"] * 100, 3) == 1.814

    # Authoritative single-mapping genomic selection ledger (exact 72-record reconciliation, zero double counting!)
    v47_vids = {v["variant_id"] for v in variant_summary}
    proxy_vids = {"1-97573863-C-T", "2-233759924-C-T"}
    p47_rsids = {v["rsid"] for v in variant_summary}
    nontarget_multiallelic = [
        vid for vid in vdet
        if vid not in v47_vids and vid not in proxy_vids
        and any(rs in p47_rsids for rs in (vdet[vid].get("rsids") or []))
    ]
    nonprimary_distinct = sorted(set(vdet.keys()) - v47_vids - proxy_vids - set(nontarget_multiallelic))
    assert len(v47_vids) == 47
    assert len(p47_rsids) == 46
    assert len(nontarget_multiallelic) == 19
    assert len(nonprimary_distinct) == 4
    assert len(v47_vids) + len(proxy_vids) + len(nontarget_multiallelic) + len(nonprimary_distinct) == len(vdet) == 72

    genomic_selection_ledger = {
        "raw_archive_queries": len(gnomad_raw.get("curated_panel_spec", [])),
        "superseded_or_mismapped_initial_queries": 3,
        "authoritative_unique_candidates": 53,
        "authoritative_unique_rsids": 51,
        "authoritative_rsids_resolved_in_gnomad": 50,
        "authoritative_rsids_absent_in_gnomad": ["rs145773863"],  # DPYD c.1777G>A
        "superseded_initial_dpyd_queries_note": (
            "Initial archive retrieval queried rs72549302 (KIT locus; deleted), rs56276561 (DPYD c.483+18G>A, "
            "intronic HapB3 proxy), and rs140114515 (DPYD c.3049G>A, CPIC normal function), which were replaced "
            "by CPIC-verified authoritative single mappings: c.2933A>G=rs72547601 (included), "
            "c.1314T>G=rs186169810 (included), and c.1777G>A=rs145773863 (absent in gnomAD v4.1)."
        ),
        "total_gnomad_alt_allele_records": len(vdet),
        "primary_qc_pass_variants": len(v47_vids),
        "primary_unique_rsids": len(p47_rsids),
        "observed_allele_fisher_tests": len(valid_i),
        "linkage_proxy_sensitivity_variants": len(proxy_vids),
        "nontarget_multiallelic_alt_records": len(nontarget_multiallelic),
        "nonprimary_distinct_records": len(nonprimary_distinct),
        "nonprimary_distinct_vids": nonprimary_distinct,
        "exome_layer_qc_failed_records": len(qc_audit["non_pass_archive_layers"]),
        "supplemental_sensitivity_loci": ["13-48037847-G-C (NUDT15*8, rs766023281)"] if nudt8_raw else [],
    }

    return {
        "gnomad_fetched_utc": gnomad_raw.get("fetched_utc", "2026-12-14T13:36:56Z"),
        "qc_pass_audit": qc_audit,
        "genomic_selection_ledger": genomic_selection_ledger,
        "an_zero_cells_audited": {"total": an_zero_anc + an_zero_glob, "ancestry_cells": an_zero_anc, "global_cells": an_zero_glob},
        "locked_sentinel_verification": {
            "DPYD_rs115232898_c557AG": afr_y186c,
            "DPYD_rs146356975_c868AG": afr_c868,
            "CYP2D6_rs59421388_c1012GA": afr_d6,
            "NUDT15_rs147390019_star4_AMR": amr_n4,
        },
        "observed_homozygote_calibration": hom_calibration,
        "variant_summary": variant_summary,
        "per_layer_rows": per_layer_rows,
        "primary_calibration": primary,
        "thiopurine_constant_tpmt5_sensitivity": thiopurine_const_tpmt5,
        "thiopurine_excluding_star4_sensitivity": sens_thio_no_star4,
        "thiopurine_including_star8_sensitivity": sens_thio_with_star8,
        "thiopurine_cpic_star6_sensitivity": sens_thio_cpic_star6,
        "thiopurine_gnomad_star6_lb_sensitivity": sens_thio_gnomad_star6_lb,
        "gnomad_nudt15_star6_lb_af": gnomad_n6_lb,
        "dpyd_c1601GA_negative_control": dpyd_neg_ctrl,
        "nudt15_star8_gnomad": nudt15_star8_summary,
        "cyp2d6_marker_level_audit": cyp2d6_audit,
        "cyp2d6_cpic_sv_blindspot": cyp2d6_sv,
        "sens_exome_m02": sens_exome_m02,
        "sens_genome_m03": sens_genome_m03,
        "sens_ugt_exome": sens_ugt_exome,
        "sens_ugt_wgs_only": sens_ugt_wgs_only,
        "sens_ugt_star80": sens_ugt_star80,
        "sens_ugt27_nested": sens_ugt27_nested,
        "sens_dpyd_matched17": {
            "exome": sens_dpyd_17_ex["DPYD"]["afr"]["fnr_missed"],
            "genome": sens_dpyd_17_ge["DPYD"]["afr"]["fnr_missed"],
            "pooled": sens_dpyd_17_pl["DPYD"]["afr"]["fnr_missed"],
        },
        "ugt28_wgs_vs_exome": ugt28_comp,
        "hapb3_wgs_concordance": hapb3_comp,
    }


def classify_unlinked_openfda(records):
    """Stratify openFDA SPL records lacking application_number by metadata block, boxed warning, route, and therapeutic class."""
    miss = [r for r in records if not (r.get("application_number") or [])]
    empty_openfda_all = sum(
        1 for r in miss
        if not (r.get("product_type") or r.get("brand_name") or r.get("generic_name") or r.get("substance_name") or r.get("manufacturer_name"))
    )
    boxed_warn = sum(1 for r in miss if r.get("has_boxed_warning"))

    route_counts = Counter()
    class_counts = Counter()
    gene_counts = Counter()
    systemic_oncology_n = 0
    core4_gene_records = 0

    for r in miss:
        pgx = (r.get("pharmacogenomics_snip") or "").lower()
        dos = (r.get("dosage_snip") or "").lower()
        warn = (r.get("warnings_snip") or "").lower()
        bw = (r.get("boxed_warning_snip") or "").lower()
        all_txt = f"{pgx} {dos} {warn} {bw}"

        hits = [g for g in ("dpyd", "ugt1a1", "tpmt", "nudt15", "cyp2d6", "cyp2c19") if g in all_txt]
        for g in hits:
            gene_counts[g.upper()] += 1
        if any(g in hits for g in ("dpyd", "ugt1a1", "tpmt", "nudt15")):
            core4_gene_records += 1

        # Route from dosage_snip (falling back to drug-specific route if unambiguous in dosage text)
        if re.search(r"\b(?:apply\s+topically|topical|cream|ointment|thin\s+film)\b", dos):
            route = "Topical"
        elif re.search(r"\b(?:inhalation|nebuliz|inhaler|inhale)\b", dos):
            route = "Inhalation"
        elif re.search(r"\b(?:intravenous|infusion|inject|vial|bolus|\biv\b|parenteral|subcutaneous|intramuscular|platinol|onivyde|irinotecan)\b", dos):
            route = "Parenteral/IV"
        elif re.search(r"\b(?:oral|tablet|capsule|swallow|suspension|delayed-release|before\s+a\s+meal|once\s+daily|twice\s+daily|1,250\s+mg/m|mg\s+per\s+day|mg/day|welireg|tasigna|nilceya|pazopanib|mercaptopurine|tamoxifen)\b", dos):
            route = "Oral"
        else:
            route = "Unspecified in dosage snippet"
        route_counts[route] += 1

        # Drug / therapeutic class strictly from primary subject text (dosage + first 500 chars of PGx)
        head = f"{dos[:300]} {pgx[:500]}"
        if re.search(r"\b(?:omeprazole|esomeprazole|rabeprazole|pantoprazole|lansoprazole|dexlansoprazole|aciphex|prilosec|nexium|protonix|prevacid)\b", all_txt):
            dclass = "Proton Pump Inhibitors (CYP2C19)"
        elif re.search(r"\b(?:1,250\s+mg/m|capecitabine|xeloda)\b", head):
            dclass = "Systemic Capecitabine (DPYD)"
            systemic_oncology_n += 1
        elif re.search(r"\b(?:irinotecan|onivyde|sn-38)\b", head):
            dclass = "Systemic Irinotecan (UGT1A1)"
            systemic_oncology_n += 1
        elif re.search(r"\b(?:mercaptopurine|purinethol|purixan)\b", head):
            dclass = "Systemic Mercaptopurine (TPMT/NUDT15)"
            systemic_oncology_n += 1
        elif re.search(r"\b(?:platinol|cisplatin)\b", head):
            dclass = "Systemic Cisplatin (TPMT ototoxicity)"
            systemic_oncology_n += 1
        elif re.search(r"\b(?:tamoxifen|nolvadex)\b", head):
            dclass = "Oncology Endocrine — Tamoxifen (CYP2D6)"
            systemic_oncology_n += 1
        elif re.search(r"\b(?:welireg|belzutifan|nilotinib|tasigna|nilceya|pazopanib)\b", head):
            dclass = "Systemic Targeted Oncology (UGT1A1/CYP2C19)"
            systemic_oncology_n += 1
        elif re.search(r"\b(?:voriconazole|vfend)\b", all_txt):
            dclass = "Voriconazole Antifungal (CYP2C19)"
        elif re.search(r"\b(?:clopidogrel|plavix)\b", all_txt):
            dclass = "Clopidogrel Antiplatelet (CYP2C19)"
        elif re.search(r"\b(?:citalopram|escitalopram|amitriptyline|nortriptyline|sertraline|paroxetine|venlafaxine|atomoxetine|aripiprazole|risperidone|iloperidone|pimozide|clobazam|brivaracetam|lacosamide|valbenazine|deutetrabenazine|tetrabenazine|dextromethorphan|eliglustat|pitolisant|codeine|tramadol|metoclopramide|fluvoxamine|vortioxetine|doxepin|modafinil|fexinidazole)\b", all_txt):
            dclass = "CNS / Psychiatric / Supportive (CYP2D6/CYP2C19)"
        else:
            dclass = "Other Non-Oncology (Respiratory/HIV/Cardiovascular)"
        class_counts[dclass] += 1

    return {
        "total_missing_app_id": len(miss),
        "empty_openfda_harmonized_block": empty_openfda_all,
        "with_boxed_warning": boxed_warn,
        "core4_oncology_gene_mentions": core4_gene_records,
        "systemic_oncology_drugs": systemic_oncology_n,
        "topical_formulations": route_counts.get("Topical", 0),
        "route_breakdown": dict(route_counts.most_common()),
        "therapeutic_class_breakdown": dict(class_counts.most_common()),
        "gene_mention_counts": dict(gene_counts.most_common()),
    }


def compute_regulatory_pillar(cpic_raw, spl_raw, clinpgx_api_raw):
    target_genes = {"DPYD", "UGT1A1", "TPMT", "NUDT15", "CYP2D6", "CYP2C19"}
    all_pairs = cpic_raw["pair_view_all"]
    t_pairs = [p for p in all_pairs if p.get("genesymbol") in target_genes]

    def audit_spl_array(records):
        all_apps, nda_bla_apps, generic_strings = set(), set(), set()
        with_app = missing_app = anda_rec = nda_bla_rec = multi_app_rec = 0
        for r in records:
            apps = r.get("application_number") or []
            if not apps:
                missing_app += 1
                continue
            with_app += 1
            if len(apps) > 1:
                multi_app_rec += 1
            if any(a.startswith("ANDA") for a in apps):
                anda_rec += 1
            if any(a.startswith("NDA") or a.startswith("BLA") for a in apps):
                nda_bla_rec += 1
                gns = [g.lower().strip() for g in (r.get("generic_name") or r.get("substance_name") or [])]
                if gns:
                    generic_strings.add(gns[0])
            for a in apps:
                all_apps.add(a)
                if a.startswith("NDA") or a.startswith("BLA"):
                    nda_bla_apps.add(a)
        return {
            "raw_records": len(records),
            "records_with_app_id": with_app,
            "records_missing_app_id": missing_app,
            "missing_app_id_pct": rhu_ratio_pct_float(missing_app, len(records), 1),
            "records_with_anda": anda_rec,
            "records_with_nda_bla": nda_bla_rec,
            "records_multi_app": multi_app_rec,
            "distinct_applications": len(all_apps),
            "distinct_nda_bla_applications": len(nda_bla_apps),
            "distinct_nda_bla_generic_strings": len(generic_strings),
            "generic_string_normalization_rule": (
                "Lowercase whitespace-trimmed first element of openfda.generic_name (fallback openfda.substance_name) "
                "across NDA/BLA-linked records, preserving salt and combination product formulations."
            ),
            "distinct_nda_bla_generic_list": sorted(generic_strings),
        }

    spl_pgx = audit_spl_array(spl_raw["pgx_section_records"])
    spl_pgx["unlinked_stratification"] = classify_unlinked_openfda(spl_raw["pgx_section_records"])
    spl_warn = audit_spl_array(spl_raw["warnings_core4_records"])

    clin_rows = []
    with zipfile.ZipFile(RAW / "clinpgx_drugLabels.zip") as zf:
        with zf.open("drugLabels.tsv") as f:
            for row in csv.DictReader(TextIOWrapper(f, encoding="utf-8"), delimiter="\t"):
                clin_rows.append(row)

    t_labels = []
    for row in clin_rows:
        genes = [g.strip() for g in (row.get("Genes") or "").split(";") if g.strip()]
        hit = [g for g in genes if g in target_genes]
        if hit:
            row["_hit_genes"] = hit
            t_labels.append(row)

    agencies = ["FDA", "EMA", "PMDA", "HCSC", "Swissmedic"]
    agency_summary = {
        ag: {
            "total_all_labels_clinpgx": sum(1 for r in clin_rows if r.get("Source") == ag),
            "total_6gene_labels": len([r for r in t_labels if r.get("Source") == ag]),
        }
        for ag in agencies
    }

    core_pairs = [
        ("fluorouracil", "DPYD", "Oncology Cytotoxic"), ("capecitabine", "DPYD", "Oncology Cytotoxic"),
        ("irinotecan", "UGT1A1", "Oncology Cytotoxic"), ("mercaptopurine", "TPMT", "Oncology Cytotoxic"),
        ("mercaptopurine", "NUDT15", "Oncology Cytotoxic"), ("thioguanine", "TPMT", "Oncology Cytotoxic"),
        ("thioguanine", "NUDT15", "Oncology Cytotoxic"), ("azathioprine", "TPMT", "Oncology-Adjacent Immunosuppressant"),
        ("azathioprine", "NUDT15", "Oncology-Adjacent Immunosuppressant"), ("tamoxifen", "CYP2D6", "Oncology Endocrine"),
        ("ondansetron", "CYP2D6", "Oncology Supportive"), ("voriconazole", "CYP2C19", "Oncology Supportive"),
        ("clopidogrel", "CYP2C19", "Cardiovascular Co-Medication"), ("codeine", "CYP2D6", "Analgesic Supportive"),
        ("tramadol", "CYP2D6", "Analgesic Supportive"), ("omeprazole", "CYP2C19", "GI Supportive"),
        ("pantoprazole", "CYP2C19", "GI Supportive"), ("amitriptyline", "CYP2D6", "Neuropathic Supportive"),
        ("amitriptyline", "CYP2C19", "Neuropathic Supportive"), ("escitalopram", "CYP2C19", "Psychosocial Supportive"),
        ("citalopram", "CYP2C19", "Psychosocial Supportive"),
    ]
    cpic_lvl_map = {(p["drugname"].lower(), p["genesymbol"]): p.get("cpiclevel") for p in t_pairs}

    def build_matrix_and_kappa(exclude_pids: set[str]):
        label_lookup = {}
        for row in t_labels:
            ag = row.get("Source")
            pid = row.get("PharmGKB ID")
            if ag not in agencies or pid in exclude_pids:
                continue
            chems = [c.strip().lower() for c in (row.get("Chemicals") or "").split(";") if c.strip()]
            lvl = row.get("Testing Level") or ""
            rk = TESTING_RANK.get(lvl, 0)
            for ch in chems:
                for g in row["_hit_genes"]:
                    k = (ch, g, ag)
                    if k not in label_lookup or rk > label_lookup[k]["rank"]:
                        label_lookup[k] = {"testing_level": lvl or "Absent", "rank": rk, "pharmgkb_id": pid}

        mrows = []
        for drug, gene, cat in core_pairs:
            dpwg = DPWG_PUBLISHED_ONCO.get((drug, gene))
            r = {
                "drug": drug, "gene": gene, "category": cat,
                "cpic_level": cpic_lvl_map.get((drug, gene), "Guideline"),
                "dpwg_onco_benchmark": dpwg["tier"] if dpwg else "Outside DPYD/UGT1A1 scope",
                "dpwg_pmid": dpwg["pmid"] if dpwg else "",
            }
            for ag in agencies:
                hit = label_lookup.get((drug, gene, ag))
                if hit:
                    r[ag] = hit["testing_level"]; r[f"{ag}_rank"] = hit["rank"]; r[f"{ag}_indexed"] = True
                    r[f"{ag}_pid"] = hit["pharmgkb_id"]
                else:
                    r[ag] = "Not Indexed"; r[f"{ag}_rank"] = -1; r[f"{ag}_indexed"] = False
                    r[f"{ag}_pid"] = ""
            mrows.append(r)

        cov = {
            ag: {
                "indexed_n": sum(1 for r in mrows if r[f"{ag}_indexed"]),
                "indexed_pct": rhu_ratio_pct_float(sum(1 for r in mrows if r[f"{ag}_indexed"]), 21, 1),
                "req_or_rec_n": sum(1 for r in mrows if r[f"{ag}_rank"] >= 3),
            }
            for ag in agencies
        }

        kpairs = {}
        for i, ag1 in enumerate(agencies):
            for ag2 in agencies[i + 1:]:
                v1_all = [max(0, r[f"{ag1}_rank"]) for r in mrows]
                v2_all = [max(0, r[f"{ag2}_rank"]) for r in mrows]
                co = [r for r in mrows if r[f"{ag1}_indexed"] and r[f"{ag2}_indexed"]]
                v1_co = [r[f"{ag1}_rank"] for r in co]
                v2_co = [r[f"{ag2}_rank"] for r in co]
                exact_n = sum(1 for a, b in zip(v1_co, v2_co) if a == b)
                entry = {
                    "n_cocurated": len(co),
                    "cocurated_pct_of_21": rhu_ratio_pct_float(len(co), 21, 1),
                    "cocurated_weighted_kappa": cohen_kappa_fixed_ordinal(v1_co, v2_co, "linear", 4),
                    "cocurated_exact_agree_n": exact_n,
                    "cocurated_exact_agree_pct": rhu_ratio_pct_float(exact_n, max(1, len(co)), 1),
                    "full21_archive_weighted_kappa": cohen_kappa_fixed_ordinal(v1_all, v2_all, "linear", 4),
                }
                if ag1 == "FDA" and ag2 == "EMA":
                    loo = [cohen_kappa_fixed_ordinal(v1_co[:j] + v1_co[j+1:], v2_co[:j] + v2_co[j+1:], "linear", 4) for j in range(len(co))]
                    loo_valid = [x for x in loo if x is not None]
                    entry["loo_min_kappa"] = min(loo_valid)
                    entry["loo_max_kappa"] = max(loo_valid)
                    entry["ema_art31_n"] = len(co) + 1
                    entry["ema_art31_rank4_kappa"] = cohen_kappa_fixed_ordinal(v1_co + [4], v2_co + [4], "linear", 4)
                    entry["ema_art31_rank3_kappa"] = cohen_kappa_fixed_ordinal(v1_co + [4], v2_co + [3], "linear", 4)
                kpairs[f"{ag1}_vs_{ag2}"] = entry
        return mrows, cov, kpairs

    # Primary coding: systemic pre-treatment on-label (excluding conditional PA166184450 & PA166104810)
    mat_primary, cov_primary, kappa_primary = build_matrix_and_kappa(CONDITIONAL_EXCLUDE_PIDS)
    # Sensitivity coding: unmodified all-record highest-rank archive
    mat_unmod, cov_unmod, kappa_unmod = build_matrix_and_kappa(set())

    # Combine into unified matrix CSV containing both primary and unmodified ranks for transparent dual-coding R crossverify
    combined_csv_rows = []
    for rp, ru in zip(mat_primary, mat_unmod):
        row = {
            "drug": rp["drug"], "gene": rp["gene"], "category": rp["category"],
            "cpic_level": rp["cpic_level"], "dpwg_onco_benchmark": rp["dpwg_onco_benchmark"],
        }
        for ag in agencies:
            row[f"{ag}_primary"] = rp[ag]
            row[f"{ag}_primary_rank"] = rp[f"{ag}_rank"]
            row[f"{ag}_unmodified"] = ru[ag]
            row[f"{ag}_unmodified_rank"] = ru[f"{ag}_rank"]
            row[f"{ag}_unmodified_pid"] = ru[f"{ag}_pid"]
        combined_csv_rows.append(row)

    return {
        "cpic_fetched_utc": cpic_raw.get("fetched_utc", "2026-12-14"),
        "spl_fetched_utc": spl_raw.get("fetched_utc", "2026-12-14"),
        "clinpgx_release_date": "2026-12-05",
        "cpic_total_pairs_global": len(all_pairs),
        "cpic_6gene_pairs": len(t_pairs),
        "openfda_spl_pgx_audit": spl_pgx,
        "openfda_spl_warnings_audit": spl_warn,
        "clinpgx_total_labels_global": len(clin_rows),
        "clinpgx_6gene_labels_total": len(t_labels),
        "agency_summary": agency_summary,
        "conditional_records_excluded_in_primary": sorted(CONDITIONAL_EXCLUDE_PIDS),
        "primary_systemic_pretreatment": {
            "coverage_21pair": cov_primary,
            "core_21pair_matrix": mat_primary,
            "inter_agency_kappa": kappa_primary,
        },
        "unmodified_archive_sensitivity": {
            "coverage_21pair": cov_unmod,
            "core_21pair_matrix": mat_unmod,
            "inter_agency_kappa": kappa_unmod,
        },
        "combined_21pair_dual_matrix": combined_csv_rows,
    }


def build_multiverse_sensitivity(p1):
    """14 prespecified genomic multiverse sensitivity specifications (M01-M14)."""
    specs = [
        {"id": "M01", "domain": "DPYD AFR Modeled Gap", "spec": "Primary (Pooled QC-PASS + WGS HapB3, 21 variants)", "est": p1["primary_calibration"]["DPYD"]["afr"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M02", "domain": "DPYD AFR Modeled Gap", "spec": "Exome-Only + c.1236G>A HapB3 Proxy (2 WGS-only fallback)", "est": p1["sens_exome_m02"]["DPYD"]["afr"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M03", "domain": "DPYD AFR Modeled Gap", "spec": "Genome-Only WGS (2 exome-only rare variants fallback)", "est": p1["sens_genome_m03"]["DPYD"]["afr"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M04", "domain": "UGT1A1 EAS PM Gap", "spec": "Primary (*28/*37 WGS + *6/*27 Pooled)", "est": p1["primary_calibration"]["UGT1A1"]["eas"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M05", "domain": "UGT1A1 EAS PM Gap", "spec": "Exome-Only (*28/*6/*27 Exome; *37 WGS fallback)", "est": p1["sens_ugt_exome"]["UGT1A1"]["eas"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M06", "domain": "UGT1A1 EAS PM Gap", "spec": "Pure WGS-Only Same-Cohort (N = 76,215; zero fallback)", "est": p1["sens_ugt_wgs_only"]["UGT1A1"]["eas"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M07", "domain": "UGT1A1 EAS PM Gap", "spec": "*80 (rs887829) LD Proxy for *28 (*37 explicitly excluded)", "est": p1["sens_ugt_star80"]["UGT1A1"]["eas"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M08", "domain": "Thiopurine EAS Gap", "spec": "Variant-Carriage (legacy 3-marker TPMT vs 5-TPMT + 4-NUDT15)", "est": p1["primary_calibration"]["THIOPURINE_VARIANT"]["eas"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M09", "domain": "Thiopurine EAS Gap", "spec": "CPIC 2025 Phenotype-Actionable Primary (incl. NUDT15*4)", "est": p1["primary_calibration"]["THIOPURINE_CPIC2025_PHENO"]["eas"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M10", "domain": "Thiopurine SAS Gap", "spec": "CPIC 2025 Phenotype-Actionable Primary (incl. NUDT15*4)", "est": p1["primary_calibration"]["THIOPURINE_CPIC2025_PHENO"]["sas"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M11", "domain": "Thiopurine AMR Gap", "spec": "CPIC 2025 Phenotype-Actionable Primary (incl. NUDT15*4)", "est": p1["primary_calibration"]["THIOPURINE_CPIC2025_PHENO"]["amr"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M12", "domain": "Thiopurine AMR Gap", "spec": "Sensitivity Excluding NUDT15*4 (legacy 3-NUDT15 catalog)", "est": p1["thiopurine_excluding_star4_sensitivity"]["THIOPURINE_CPIC2025_PHENO"]["amr"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M13", "domain": "Thiopurine EAS Gap", "spec": "Sensitivity Adding CPIC NUDT15*6 (EAS CPIC AF 1.30%)", "est": p1["thiopurine_cpic_star6_sensitivity"]["THIOPURINE_CPIC2025_PHENO"]["eas"]["fnr_missed"] * 100, "unit": "%"},
        {"id": "M14", "domain": "Thiopurine EAS Gap", "spec": "Sensitivity Adding NUDT15*8 (rs766023281, Decreased Func.)", "est": p1["thiopurine_including_star8_sensitivity"]["THIOPURINE_CPIC2025_PHENO"]["eas"]["fnr_missed"] * 100, "unit": "%"},
    ]
    assert len(specs) == 14
    return specs


def main():
    gnomad_path = RAW / "gnomad_v4_1_pgx_variants.json"
    if not gnomad_path.is_file():
        print(
            f"[INFO] Raw archive files not found in {RAW}. Run code/01_download_public_data.py first, "
            "or run code/04_reproduce_from_frozen_results.py to verify directly from frozen results/.",
            file=sys.stderr,
        )
        sys.exit(0)

    gnomad_raw = json.loads(gnomad_path.read_text(encoding="utf-8"))
    cpic_raw = json.loads((RAW / "cpic_official_api.json").read_text(encoding="utf-8"))
    spl_raw = json.loads((RAW / "openfda_spl_pgx_labels.json").read_text(encoding="utf-8"))
    clinpgx_api_raw = json.loads((RAW / "clinpgx_label_api_details.json").read_text(encoding="utf-8"))
    nudt8_path = RAW / "gnomad_v4_1_nudt15_star8_supplement.json"
    nudt8_raw = json.loads(nudt8_path.read_text(encoding="utf-8")) if nudt8_path.is_file() else None

    p1 = compute_gnomad_pillar(gnomad_raw, cpic_raw, nudt8_raw=nudt8_raw)
    p2 = compute_regulatory_pillar(cpic_raw, spl_raw, clinpgx_api_raw)
    mv = build_multiverse_sensitivity(p1)

    pd.DataFrame(p1["variant_summary"]).to_csv(RES / "gnomad_variants_qcpass.csv", index=False)
    pd.DataFrame(p1["per_layer_rows"]).to_csv(RES / "gnomad_variants_per_layer_qcpass.csv", index=False)
    pd.DataFrame(p2["combined_21pair_dual_matrix"]).to_csv(RES / "clinpgx_21pair_agency_matrix.csv", index=False)
    pd.DataFrame(mv).to_csv(RES / "multiverse_sensitivity.csv", index=False)

    # Exclude large redundant per_layer_rows from master_results.json (archived in gnomad_variants_per_layer_qcpass.csv)
    p1_json = {k: v for k, v in p1.items() if k != "per_layer_rows"}
    master = {
        "study": "Cross-Ancestry Oncology Pharmacogenomic Variant Coverage and Multi-Agency Regulatory Knowledgebase Audit",
        "version": "v5.1",
        "pillar1_gnomad_calibration": p1_json,
        "pillar2_regulatory_labeling": p2,
        "multiverse_sensitivity": mv,
        "quality_assertions": {
            "an_zero_to_na_asserted": True,
            "an_zero_cells_audited": p1["an_zero_cells_audited"],
            "observed_allele_fisher_tests": p1["genomic_selection_ledger"]["observed_allele_fisher_tests"],
            "cyp2d6_single_marker_only": True,
            "rs59421388_canonical_hgvs": "NM_000106.6:c.1012G>A (p.Val338Met); NG_008376.4:g.8203G>A",
            "nudt15_star4_included_primary": True,
            "clinpgx_dual_coding_enabled": True,
            "single_step_round_half_up": True,
            "multiverse_ids": [s["id"] for s in mv],
        },
    }
    (RES / "master_results.json").write_text(json.dumps(master, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    r_script = CODE / "02b_r_crossverify.R"
    if r_script.is_file():
        env_r = dict(os.environ)
        r_bin = shutil.which("Rscript") or ("/opt/homebrew/bin/Rscript" if Path("/opt/homebrew/bin/Rscript").is_file() else "Rscript")
        r_out = subprocess.check_output([r_bin, str(r_script), str(BASE)], env=env_r, text=True)
        print(r_out.strip())
        r_ver = json.loads((RES / "r_crossverify.json").read_text(encoding="utf-8"))
        assert r_ver["failed"] == 0, f"R cross-verification failed: {r_ver['failed']}"

    print(
        f"Analysis v5.1 complete: {len(p1['variant_summary'])} primary variants, "
        f"{len(p1['per_layer_rows'])} per-layer rows, {p1['genomic_selection_ledger']['observed_allele_fisher_tests']} Fisher tests."
    )


if __name__ == "__main__":
    main()
