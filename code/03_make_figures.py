#!/usr/bin/env python3
"""
Vector PDF & 300-DPI PNG Generator for Figures 1–3 (v5.1).

Key visual & statistical standards:
  - TrueType Arial across all text and mathtext (Type 3 = 0)
  - All human gene symbols italicized (HGNC standard)
  - Single-step Decimal(ROUND_HALF_UP) directly from unrounded raw data
  - Fig 1A: 20 representative variants (incl. NUDT15*4 c.416G>A) with harmonized decimal formatting
    (0 for zero AC, <0.01 for positive <0.01%, 2 decimals for 0.01–9.99%, 1 decimal for >=10%)
  - Fig 1B: 11 observed non-European allele enrichments vs NFE (incl. NUDT15*4 in AMR)
  - Fig 2A: Updated CPIC 2025 thiopurine gaps (incl. NUDT15*4); y-axis ticks strictly 0–100% (no 120% tick!)
  - Fig 2C: Strictly descending by unadjusted marker gap (AMR 62.7% above NFE 61.8%); x-axis ticks 0–100%
  - Fig 3A: Conditional flags on Swissmedic fluorouracil (‡) and FDA mercaptopurine (§)
  - Fig 3B: Dual-coding concordance (Primary systemic pre-treatment vs Unmodified archive) + explicit 0.48 callout
  - Fig 3C: Strictly 0–100% y-axis ticks + primary vs unmodified indexing annotations + openFDA SPL stratification
"""
from __future__ import annotations

import csv
import json
import math
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap, BoundaryNorm
import numpy as np

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "font.size": 8.0,
    "axes.titlesize": 9.0,
    "axes.labelsize": 8.0,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 6.8,
    "axes.grid": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
})

SCRIPT_DIR = Path(__file__).resolve().parent
BASE = SCRIPT_DIR.parent
if (BASE / "03_results").is_dir():
    RES = BASE / "03_results"
    FIG_WORK = BASE / "04_figures"
    ART_ROOT = BASE.parent
    FIG_SUB = ART_ROOT / "SUBMISSION" / "00_通用母版" / "Figure"
    FIG_CPT = BASE / "submit_CPT_20261225" / "Figure"
    OUT_PDF_DIRS = [FIG_SUB, FIG_WORK, FIG_CPT]
    OUT_PNG_DIRS = [FIG_WORK, BASE / "04_figures_png"]
else:
    RES = BASE / "results"
    FIG_WORK = BASE / "figures"
    OUT_PDF_DIRS = [FIG_WORK]
    OUT_PNG_DIRS = [FIG_WORK]

for d in OUT_PDF_DIRS + OUT_PNG_DIRS:
    d.mkdir(parents=True, exist_ok=True)

master = json.loads((RES / "master_results.json").read_text(encoding="utf-8"))
p1 = master["pillar1_gnomad_calibration"]
p2 = master["pillar2_regulatory_labeling"]
with (RES / "gnomad_variants_qcpass.csv").open(encoding="utf-8") as _f:
    var_rows = list(csv.DictReader(_f))

var_lookup = {}
for _r in var_rows:
    _k = (_r["gene"], _r["rsid"])
    if _k not in var_lookup:
        var_lookup[_k] = _r
    var_lookup[(_r["gene"], _r["rsid"], _r["allele"])] = _r

ANCS = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas"]
ANC_SHORT = ["AFR", "AMR", "ASJ", "EAS", "FIN", "MID", "NFE", "SAS"]
C_NAVY, C_BLUE, C_TEAL, C_ORANGE, C_RED, C_PURPLE = "#1B365D", "#2B6CB0", "#0F766E", "#D97706", "#C53030", "#6B46C1"


def rhu(val, nd=1):
    q = Decimal("1") if nd == 0 else Decimal("1." + "0" * nd)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def rhu_ratio_pct(num, den, nd=1):
    val = (Decimal(int(num)) * Decimal(100)) / Decimal(int(den))
    q = Decimal("1") if nd == 0 else Decimal("1." + "0" * nd)
    return str(val.quantize(q, rounding=ROUND_HALF_UP))


def save_fig(fig, name):
    for d in OUT_PDF_DIRS:
        fig.savefig(d / f"{name}.pdf", format="pdf", bbox_inches="tight", pad_inches=0.14)
    for d in OUT_PNG_DIRS:
        fig.savefig(d / f"{name}.png", format="png", dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    sz = (OUT_PDF_DIRS[0] / f"{name}.pdf").stat().st_size
    assert sz < 2_500_000, f"{name}.pdf too large: {sz}"
    print(f"  Saved v5.1 {name}.pdf ({sz:,} B)")


def make_fig1():
    key_order = [
        ("DPYD", "rs3918290", r"$\it{DPYD}$ *2A (c.1905+1G>A) [Nar]"),
        ("DPYD", "rs75017182", r"$\it{DPYD}$ HapB3 (c.1129-5923C>G) [Nar, WGS]"),
        ("DPYD", "rs67376798", r"$\it{DPYD}$ c.2846A>T [Nar]"),
        ("DPYD", "rs115232898", r"$\it{DPYD}$ c.557A>G (p.Tyr186Cys) [AMP T1]"),
        ("DPYD", "rs146356975", r"$\it{DPYD}$ c.868A>G (p.Lys290Glu) [AMP T1]"),
        ("UGT1A1", "rs3064744", r"$\it{UGT1A1}$ *28 (TA7) [Nar, WGS]"),
        ("UGT1A1", "rs4148323", r"$\it{UGT1A1}$ *6 (c.211G>A) [EAS]"),
        ("UGT1A1", "rs35350960", r"$\it{UGT1A1}$ *27 (c.686C>A) [EAS]"),
        ("TPMT", "rs1142345", r"$\it{TPMT}$ *3C tag (c.719A>G) [Nar]"),
        ("TPMT", "rs56161402", r"$\it{TPMT}$ *8 (c.644G>A) [AFR]"),
        ("NUDT15", "rs116855232", r"$\it{NUDT15}$ c.415C>T (*3/*2) [EAS/SAS/AMR]"),
        ("NUDT15", "rs147390019", r"$\it{NUDT15}$ *4 (c.416G>A) [AMR]"),
        ("NUDT15", "rs186364861", r"$\it{NUDT15}$ *5 (c.52G>A) [EAS]"),
        ("CYP2C19", "rs4244285", r"$\it{CYP2C19}$ *2 (c.681G>A) [Nar]"),
        ("CYP2C19", "rs4986893", r"$\it{CYP2C19}$ *3 (c.636G>A) [EAS]"),
        ("CYP2C19", "rs12769205", r"$\it{CYP2C19}$ *35 tag (c.332-23A>G) [AFR]"),
        ("CYP2D6", "rs3892097", r"$\it{CYP2D6}$ c.506-1G>A (*4 probe) [Nar]"),
        ("CYP2D6", "rs28371706", r"$\it{CYP2D6}$ c.320C>T (*17 probe) [AFR]"),
        ("CYP2D6", "rs59421388", r"$\it{CYP2D6}$ c.1012G>A (*29 probe) [AFR]"),
        ("CYP2D6", "rs1065852", r"$\it{CYP2D6}$ c.100C>T (*10/*4 probe) [EAS]"),
    ]
    mat = np.zeros((len(key_order), len(ANCS)))
    txt_mat = [["" for _ in ANCS] for _ in key_order]
    for i, (g, rs, _) in enumerate(key_order):
        r = var_lookup[(g, rs, "*28 (TA7 promoter)")] if (g == "UGT1A1" and rs == "rs3064744") else var_lookup[(g, rs)]
        for j, a in enumerate(ANCS):
            ac, an = int(r[f"ac_{a}"]), int(r[f"an_{a}"])
            v = float(r[f"af_{a}"]) * 100.0
            mat[i, j] = v
            # Strictly harmonized formatting: 0 for zero AC, <0.01 for positive <0.01%, 2 dec for <10%, 1 dec for >=10%
            if ac == 0:
                txt_mat[i][j] = "0"
            elif v < 0.01:
                txt_mat[i][j] = "<0.01"
            elif v < 10.0:
                txt_mat[i][j] = rhu_ratio_pct(ac, an, 2)
            else:
                txt_mat[i][j] = rhu_ratio_pct(ac, an, 1)

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.8, 6.9),
        gridspec_kw={"width_ratios": [1.24, 1.05], "wspace": 0.62}
    )
    disp = np.log10(mat + 0.01)
    im = ax1.imshow(disp, aspect="auto", cmap="YlOrRd", vmin=np.log10(0.01), vmax=np.log10(55.0))
    ax1.set_xticks(range(len(ANCS)))
    ax1.set_xticklabels(ANC_SHORT, fontweight="bold")
    ax1.set_yticks(range(len(key_order)))
    ax1.set_yticklabels([x[2] for x in key_order], fontsize=7.2)
    ax1.set_title("A  gnomAD v4.1 QC-PASS Allele Frequencies (%, N = 807,162)", loc="left", fontweight="bold", pad=10)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            ax1.text(
                j, i, txt_mat[i][j], ha="center", va="center",
                fontsize=5.8 if txt_mat[i][j] == "<0.01" else 6.4,
                color="white" if disp[i, j] > np.log10(8.0) else "#1A202C",
                fontweight="bold" if v >= 2.0 else "normal"
            )
    for sep in [4.5, 7.5, 9.5, 12.5, 15.5]:
        ax1.axhline(sep, color="white", linewidth=1.6)
    cbar = fig.colorbar(im, ax=ax1, fraction=0.032, pad=0.025)
    cbar.set_ticks([np.log10(x + 0.01) for x in [0, 0.1, 1, 5, 20, 50]])
    cbar.set_ticklabels(["0%", "0.1%", "1%", "5%", "20%", "50%"])
    cbar.ax.tick_params(labelsize=7.0)
    cbar.set_label(r"Allele frequency ($\log_{10}[\mathrm{AF}\%+0.01]$)", fontsize=7.2)

    enrich_items = [
        (r"$\it{DPYD}$ c.557A>G (AFR)", "DPYD", "rs115232898", "afr", C_RED),
        (r"$\it{CYP2D6}$ c.1012G>A* (AFR)", "CYP2D6", "rs59421388", "afr", C_RED),
        (r"$\it{CYP2D6}$ c.320C>T* (AFR)", "CYP2D6", "rs28371706", "afr", C_RED),
        (r"$\it{TPMT}$ *8 c.644G>A (AFR)", "TPMT", "rs56161402", "afr", C_RED),
        (r"$\it{DPYD}$ c.868A>G (AFR)", "DPYD", "rs146356975", "afr", C_RED),
        (r"$\it{NUDT15}$ c.415C>T (EAS)", "NUDT15", "rs116855232", "eas", C_TEAL),
        (r"$\it{UGT1A1}$ *6 (EAS)", "UGT1A1", "rs4148323", "eas", C_TEAL),
        (r"$\it{CYP2C19}$ *3 (EAS)", "CYP2C19", "rs4986893", "eas", C_TEAL),
        (r"$\it{NUDT15}$ c.415C>T (SAS)", "NUDT15", "rs116855232", "sas", C_ORANGE),
        (r"$\it{NUDT15}$ *4 c.416G>A (AMR)", "NUDT15", "rs147390019", "amr", C_PURPLE),
        (r"$\it{NUDT15}$ c.415C>T (AMR)", "NUDT15", "rs116855232", "amr", C_PURPLE),
    ]
    rows_b = []
    for lbl, g, rs, a, col in enrich_items:
        r = var_lookup[(g, rs)]
        ac_a, an_a, af_a = int(r[f"ac_{a}"]), int(r[f"an_{a}"]), float(r[f"af_{a}"])
        ac_n, an_n, af_n = int(r["ac_nfe"]), int(r["an_nfe"]), float(r["af_nfe"])
        pct_a = rhu_ratio_pct(ac_a, an_a, 2)
        if af_n > 0:
            fold = af_a / af_n
            pct_n = rhu_ratio_pct(ac_n, an_n, 3)
            fold_s = f"{int(rhu(fold, 0)):,}"
            annot = f"{fold_s}× ({pct_a}% vs {pct_n}%)"
        else:
            fold = ((ac_a + 0.5) / (an_a + 1.0)) / (0.5 / (an_n + 1.0))
            fold_s = f"{int(rhu(fold, 0)):,}"
            annot = f"~{fold_s}× Haldane ({pct_a}%; NFE 0/{an_n:,})"
        rows_b.append((lbl, fold, annot, col))
    rows_b.sort(key=lambda x: x[1])
    for idx, (lbl, fold, annot, col) in enumerate(rows_b):
        lf = math.log10(fold)
        ax2.hlines(idx, 0, lf, color=col, linewidth=2.0, alpha=0.88)
        ax2.scatter(lf, idx, color=col, s=40, zorder=3)
        ax2.text(lf + 0.14, idx, annot, va="center", ha="left", fontsize=6.6, color="#1A202C")
    ax2.axvline(0, color="#4A5568", linestyle="--", linewidth=0.8)
    ax2.set_yticks(range(len(rows_b)))
    ax2.set_yticklabels([x[0] for x in rows_b], fontsize=7.2)
    ax2.set_xlim(0, 7.35)
    ax2.set_xticks([0, 1, 2, 3, 4])
    ax2.set_xticklabels(["1×", "10×", "100×", "1,000×", "10,000×"])
    ax2.set_xlabel(r"Allele-level enrichment vs NFE ($\log_{10}$ scale; 329 Fisher tests, $q_{\mathrm{BH}} < 10^{-10}$)")
    ax2.set_title("B  Observed Allele-Level Ancestry Enrichment", loc="left", fontweight="bold", pad=10)
    ax2.text(
        0.0, -0.14,
        r"*$\it{CYP2D6}$ audited strictly at single-marker level (unphased; no star-allele phenotype calling).",
        transform=ax2.transAxes, fontsize=6.5, color="#4A5568", style="italic"
    )
    save_fig(fig, "Figure_1")


def make_fig2():
    fig = plt.figure(figsize=(12.4, 7.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.16, 1.0], width_ratios=[1.22, 1.0], hspace=0.56, wspace=0.36)

    # Panel A: strictly 0-100% y-ticks (headroom to 114 without labeling 120%!)
    axA = fig.add_subplot(gs[0, :])
    loci = [
        (r"$\it{DPYD}$ Legacy 4-var", "DPYD", "fnr_missed", "fnr_ci", C_RED),
        (r"$\it{DPYD}$ AMP Tier 1 (7-var)", "DPYD", "fnr_amp_tier1_residual", "fnr_amp_ci", "#F56565"),
        (r"$\it{UGT1A1}$ PM (*28-only)", "UGT1A1", "fnr_missed", "fnr_ci", C_TEAL),
        (r"Thiopurine CPIC 2025 (incl. $\it{NUDT15}$*4)", "THIOPURINE_CPIC2025_PHENO", "fnr_missed", "fnr_ci", C_BLUE),
    ]
    x = np.arange(len(ANCS))
    w = 0.195
    for idx, (lbl, gk, fk, ck, col) in enumerate(loci):
        vals, lo_e, hi_e, tops = [], [], [], []
        for a in ANCS:
            d = p1["primary_calibration"][gk][a]
            v = d[fk] * 100.0
            ci = d[ck]
            vals.append(v)
            lo_e.append(max(0.0, v - ci[0] * 100.0))
            hi_e.append(max(0.0, ci[1] * 100.0 - v))
            tops.append(max(v, ci[1] * 100.0))
        off = (idx - 1.5) * w
        axA.bar(x + off, vals, width=w * 0.90, color=col, label=lbl, edgecolor="white", linewidth=0.5)
        axA.errorbar(x + off, vals, yerr=[lo_e, hi_e], fmt="none", ecolor="#1A202C", elinewidth=0.75, capsize=1.8)
        for a_i, (bx, v, ht) in enumerate(zip(x + off, vals, tops)):
            anc_code = ANCS[a_i]
            show = (v >= 18.0) or (idx == 1 and anc_code in ("afr", "sas"))
            if show:
                lbl_s = f"{rhu(v, 1)}%"
                y_pad = 1.8
                if anc_code == "eas" and idx == 0:
                    y_pad = 3.2
                elif anc_code == "eas" and idx == 1:
                    y_pad = 1.4
                elif anc_code == "eas" and idx == 2:
                    y_pad = 1.6
                elif anc_code == "eas" and idx == 3:
                    y_pad = 3.6
                axA.text(bx, ht + y_pad, lbl_s, ha="center", va="bottom", fontsize=6.0, fontweight="bold", color=col)
    axA.set_xticks(x)
    axA.set_xticklabels(ANC_SHORT, fontweight="bold")
    axA.set_ylim(0, 114)
    axA.set_yticks([0, 20, 40, 60, 80, 100])
    axA.set_yticklabels(["0", "20", "40", "60", "80", "100"])
    axA.set_ylabel("Conditional modeled coverage gap (%)")
    axA.set_title("A  Legacy vs Contemporary Consensus Panel Modeled Coverage Gaps (Coupled 95% Bootstrap CI)", loc="left", fontweight="bold", pad=12)
    axA.legend(frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.05), fontsize=6.8)

    # Panel B: UGT1A1*28 WGS vs Exome
    axB = fig.add_subplot(gs[1, 0])
    wgs_v = [p1["ugt28_wgs_vs_exome"][a]["wgs_af"] * 100.0 for a in ANCS]
    ex_v = [p1["ugt28_wgs_vs_exome"][a]["exome_af"] * 100.0 for a in ANCS]
    xb = np.arange(len(ANCS))
    axB.bar(xb - 0.19, wgs_v, width=0.36, color=C_NAVY, label="gnomAD v4.1 WGS (primary)")
    axB.bar(xb + 0.19, ex_v, width=0.36, color="#90CDF4", label="gnomAD v4.1 Exome (non-overlapping)")
    for i, (wv, ev) in enumerate(zip(wgs_v, ex_v)):
        diff = wv - ev
        axB.text(i, wv + 1.1, f"+{rhu(diff, 1)} pp", ha="center", va="bottom", fontsize=6.1,
                 color=C_RED if diff >= 3.0 else "#2D3748", fontweight="bold" if diff >= 3.0 else "normal")
    axB.set_xticks(xb)
    axB.set_xticklabels(ANC_SHORT, fontweight="bold")
    axB.set_ylim(0, 56)
    axB.set_yticks([0, 10, 20, 30, 40, 50])
    axB.set_ylabel(r"$\it{UGT1A1}$*28 allele frequency (%)")
    axB.set_title(r"B  $\it{UGT1A1}$*28 WGS Minus Exome Difference (+0.59 to +7.38 pp)", loc="left", fontweight="bold", pad=10)
    axB.legend(frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, 1.04), fontsize=6.5)

    # Panel C: Strictly descending order (AMR 62.7% ABOVE NFE 61.8%!) & x-axis ticks strictly 0-100%
    axC = fig.add_subplot(gs[1, 1])
    sv_map = {
        "AFR": p1["cyp2d6_cpic_sv_blindspot"]["Sub-Saharan African"],
        "AMR": p1["cyp2d6_cpic_sv_blindspot"]["Latino"],
        "EAS": p1["cyp2d6_cpic_sv_blindspot"]["East Asian"],
        "MID": p1["cyp2d6_cpic_sv_blindspot"]["Near Eastern"],
        "NFE": p1["cyp2d6_cpic_sv_blindspot"]["European"],
        "SAS": p1["cyp2d6_cpic_sv_blindspot"]["Central/South Asian"],
    }
    ancs_c = sorted(["EAS", "AFR", "MID", "SAS", "AMR", "NFE"],
                    key=lambda a: p1["cyp2d6_marker_level_audit"][a.lower()]["unadjusted_af_weighted_marker_gap"],
                    reverse=True)
    assert ancs_c == ["EAS", "AFR", "MID", "SAS", "AMR", "NFE"], f"Unexpected order: {ancs_c}"
    ylbls_c = ["AFR*" if a == "AFR" else ("MID†" if a == "MID" else a) for a in ancs_c]
    uncap = [p1["cyp2d6_marker_level_audit"][a.lower()]["unadjusted_af_weighted_marker_gap"] * 100.0 for a in ancs_c]
    sv_tot = [((sv_map[a]["star5_del_freq"] or 0.0) + (sv_map[a]["active_dup_observed_sum"] or 0.0)) * 100.0 for a in ancs_c]
    yc = np.arange(len(ancs_c))
    axC.barh(yc + 0.18, uncap, height=0.34, color=C_PURPLE, label="AF-weighted marker gap (% outside *3/*4/*6)")
    axC.barh(yc - 0.18, sv_tot, height=0.34, color=C_ORANGE, label="CPIC observed SV AF (*5 del + *xN active dup)")
    for i, (u, s) in enumerate(zip(uncap, sv_tot)):
        axC.text(u + 1.5, i + 0.18, f"{rhu(u, 1)}%", va="center", ha="left", fontsize=6.6, color=C_PURPLE, fontweight="bold")
        axC.text(s + 1.5, i - 0.18, f"{rhu(s, 1)}%", va="center", ha="left", fontsize=6.6, color=C_ORANGE, fontweight="bold")
    axC.set_yticks(yc)
    axC.set_yticklabels(ylbls_c, fontweight="bold")
    axC.invert_yaxis()
    axC.set_xlim(0, 118)
    axC.set_xticks([0, 20, 40, 60, 80, 100])
    axC.set_xticklabels(["0", "20", "40", "60", "80", "100"])
    axC.set_xlabel("Percentage (%) — single-marker audit (no star-allele calling)")
    axC.set_title(r"C  $\it{CYP2D6}$ Marker Coverage & CPIC SV Blind Spot", loc="left", fontweight="bold", pad=10)
    axC.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, -0.21), fontsize=6.5, labelspacing=0.35)
    axC.text(
        0.0, -0.49,
        "*AFR SV shows Sub-Saharan African (9.2%; African American/Afro-Caribbean 8.1%).\n†MID SV (8.3%) is a lower bound (CPIC *1x≥3 and *2x≥3 cells missing).",
        transform=axC.transAxes, fontsize=5.9, color="#4A5568", style="italic", va="top"
    )
    save_fig(fig, "Figure_2")


def make_fig3():
    prim_blk = p2["primary_systemic_pretreatment"]
    unmod_blk = p2["unmodified_archive_sensitivity"]
    mat_unmod = unmod_blk["core_21pair_matrix"]
    agencies = ["FDA", "EMA", "PMDA", "HCSC", "Swissmedic"]
    grid = np.array([[int(r[f"{ag}_rank"]) for ag in agencies] for r in mat_unmod])
    row_lbls = [f"{r['drug'].capitalize()} — $\\it{{{r['gene']}}}$" for r in mat_unmod]

    fig = plt.figure(figsize=(12.8, 7.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.20, 1.06], height_ratios=[1.12, 1.0], wspace=0.35, hspace=0.58)

    # Panel A: Five-authority matrix explicitly annotating conditional records (‡, §) & EMA Art. 31 (*)
    axA = fig.add_subplot(gs[:, 0])
    cmap = ListedColormap(["#EDF2F7", "#CBD5E0", "#90CDF4", "#F6AD55", "#E53E3E", "#742A2A"])
    norm = BoundaryNorm([-1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5], cmap.N)
    axA.imshow(grid, aspect="auto", cmap=cmap, norm=norm)
    short_txt = {-1: "N/I", 0: "None", 1: "Info", 2: "Act", 3: "Rec", 4: "Req"}
    for i, r in enumerate(mat_unmod):
        for j, ag in enumerate(agencies):
            v = grid[i, j]
            drug, gene = r["drug"], r["gene"]
            if drug == "fluorouracil" and gene == "DPYD" and ag == "EMA":
                axA.text(j, i, "N/I*", ha="center", va="center", fontsize=6.6, color=C_RED, fontweight="bold")
            elif drug == "fluorouracil" and gene == "DPYD" and ag == "Swissmedic":
                axA.text(j, i, "Req‡", ha="center", va="center", fontsize=6.6, color="white", fontweight="bold")
            elif drug == "mercaptopurine" and gene in ("TPMT", "NUDT15") and ag == "FDA":
                axA.text(j, i, "Rec§", ha="center", va="center", fontsize=6.6, color="white", fontweight="bold")
            else:
                axA.text(
                    j, i, short_txt[v], ha="center", va="center", fontsize=6.6,
                    color="white" if v >= 3 else ("#718096" if v == -1 else "#1A202C"),
                    fontweight="bold" if v >= 3 else "normal"
                )
    axA.set_xticks(np.arange(-0.5, len(agencies), 1), minor=True)
    axA.set_yticks(np.arange(-0.5, len(mat_unmod), 1), minor=True)
    axA.grid(which="minor", color="white", linewidth=1.2)
    axA.tick_params(which="minor", bottom=False, left=False)
    axA.grid(which="major", visible=False)
    axA.set_xticks(range(len(agencies)))
    axA.set_xticklabels(agencies, fontweight="bold")
    axA.set_yticks(range(len(row_lbls)))
    axA.set_yticklabels(row_lbls, fontsize=7.1)
    axA.axhline(8.5, color="#1A202C", linewidth=1.1, linestyle="--")
    axA.set_title("A  Five-Authority ClinPGx Annotation Matrix (21 CPIC Level A Pairs)", loc="left", fontweight="bold", pad=10)
    leg_patches = [
        mpatches.Patch(color=c, label=l)
        for c, l in [
            ("#742A2A", "Req: Required"), ("#E53E3E", "Rec: Recommended"), ("#F6AD55", "Act: Actionable"),
            ("#90CDF4", "Info: Informative"), ("#CBD5E0", "None: No Clin. PGx"), ("#EDF2F7", "N/I: Not Indexed"),
        ]
    ]
    axA.legend(handles=leg_patches, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.045), fontsize=6.4)
    axA.text(
        0.0, -0.145,
        "*EMA Art. 31 (2020) recommends DPD testing despite ClinPGx N/I.\n"
        "Excluded in primary systemic pre-treatment coding: ‡topical/brivudine (PA166184450); §reactive post-myelosuppression (PA166104810).",
        transform=axA.transAxes, fontsize=5.9, color="#4A5568", style="italic", va="top"
    )

    # Panel B: Dual-coding concordance (Primary systemic pre-treatment vs Unmodified archive) + explicit 0.48 callout!
    axB = fig.add_subplot(gs[0, 1])
    pairs_b = [
        ("FDA–HCSC\n(n=17 / 19)", "FDA_vs_HCSC"),
        ("FDA–EMA\n(n=4 / 6)", "FDA_vs_EMA"),
        ("FDA–PMDA\n(n=9 / 9)", "FDA_vs_PMDA"),
        ("FDA–Swiss.\n(n=14 / 17)", "FDA_vs_Swissmedic"),
        ("EMA–PMDA\n(n=4 / 4)", "EMA_vs_PMDA"),
    ]
    xb = np.arange(len(pairs_b))
    kw_prim = [prim_blk["inter_agency_kappa"][k]["cocurated_weighted_kappa"] for _, k in pairs_b]
    kw_unm = [unmod_blk["inter_agency_kappa"][k]["cocurated_weighted_kappa"] for _, k in pairs_b]
    kw_f21 = [unmod_blk["inter_agency_kappa"][k]["full21_archive_weighted_kappa"] for _, k in pairs_b]
    bw = 0.25
    axB.bar(xb - bw, kw_prim, width=bw * 0.92, color=C_NAVY, label="Primary systemic pre-tx (co-curated)")
    axB.bar(xb, kw_unm, width=bw * 0.92, color=C_BLUE, label="Unmodified archive (co-curated)")
    axB.bar(xb + bw, kw_f21, width=bw * 0.92, color="#CBD5E0", edgecolor="#718096", linewidth=0.5, label="Unmodified full-21 (N/I = 0)")

    # EMA Article 31 markers on FDA-EMA Unmodified bar (x = 1.0) with EXPLICIT 0.63 AND 0.48 numeric callouts!
    r4_u = unmod_blk["inter_agency_kappa"]["FDA_vs_EMA"]["ema_art31_rank4_kappa"]
    r3_u = unmod_blk["inter_agency_kappa"]["FDA_vs_EMA"]["ema_art31_rank3_kappa"]
    r4_p = prim_blk["inter_agency_kappa"]["FDA_vs_EMA"]["ema_art31_rank4_kappa"]
    r3_p = prim_blk["inter_agency_kappa"]["FDA_vs_EMA"]["ema_art31_rank3_kappa"]
    axB.scatter(1.0, r4_u, color=C_RED, marker="D", s=28, zorder=5, label=f"EMA Art. 31 rank 4 (unmod {rhu(r4_u,2)}; prim {rhu(r4_p,2)})")
    axB.scatter(1.0, r3_u, color=C_ORANGE, marker="v", s=34, edgecolor="white", linewidth=0.5, zorder=6, label=f"EMA Art. 31 rank 3 (unmod {rhu(r3_u,2)}; prim {rhu(r3_p,2)})")
    # Also show primary Art 31 rank-4 diamond on primary bar (x = 1 - bw)
    axB.scatter(1.0 - bw, r4_p, color=C_RED, marker="D", s=24, zorder=5)
    axB.scatter(1.0 - bw, r3_p, color=C_ORANGE, marker="v", s=28, edgecolor="white", linewidth=0.5, zorder=6)

    for i, (kp, ku, kf) in enumerate(zip(kw_prim, kw_unm, kw_f21)):
        if i == 1:
            # Carefully spaced non-overlapping callouts for FDA-EMA!
            axB.text(1.0 - bw, r4_p + 0.045, rhu(r4_p, 2), ha="center", va="bottom", fontsize=5.8, color=C_RED, fontweight="bold")
            axB.annotate(
                rhu(r3_p, 2), xy=(1.0 - bw - 0.03, r3_p), xytext=(1.0 - bw - 0.25, r3_p + 0.04),
                fontsize=5.9, color="#B45309", fontweight="bold", va="center", ha="right",
                arrowprops=dict(arrowstyle="-", color="#D97706", lw=0.7)
            )
            axB.text(1.0 - bw, 0.16, rhu(kp, 2), ha="center", va="center", fontsize=6.0, color="white", fontweight="bold")
            axB.text(1.0, r4_u + 0.045, rhu(r4_u, 2), ha="center", va="bottom", fontsize=5.9, color=C_RED, fontweight="bold")
            # Explicit '0.48' callout offset cleanly to the right of the orange triangle (above the short gray 0.19 bar!)
            axB.annotate(
                rhu(r3_u, 2), xy=(1.03, r3_u), xytext=(1.26, r3_u + 0.02),
                fontsize=6.1, color="#B45309", fontweight="bold", va="center", ha="left",
                arrowprops=dict(arrowstyle="-", color="#D97706", lw=0.7)
            )
            axB.text(1.0, 0.24, rhu(ku, 2), ha="center", va="center", fontsize=6.0, color="white", fontweight="bold")
            axB.text(1.0 + bw, kf + 0.025, rhu(kf, 2), ha="center", va="bottom", fontsize=5.8, color="#4A5568")
        else:
            x_shift_p = -0.04 if i in (2, 4) else 0.0
            x_shift_u = +0.04 if i in (2, 4) else 0.0
            axB.text(i - bw + x_shift_p, kp + 0.025 if kp >= 0 else kp - 0.035, rhu(kp, 2), ha="center",
                     va="bottom" if kp >= 0 else "top", fontsize=5.6, color=C_NAVY, fontweight="bold")
            axB.text(i + x_shift_u, ku + 0.025 if ku >= 0 else ku - 0.035, rhu(ku, 2), ha="center",
                     va="bottom" if ku >= 0 else "top", fontsize=5.6, color=C_BLUE, fontweight="bold")
            axB.text(i + bw, kf + 0.025, rhu(kf, 2), ha="center", va="bottom", fontsize=5.6, color="#4A5568")

    axB.axhline(0, color="#1A202C", linewidth=0.8)
    axB.set_xticks(xb)
    axB.set_xticklabels([x[0] for x in pairs_b], fontsize=6.5)
    axB.set_ylim(-0.28, 1.18)
    axB.set_ylabel("Fixed 0–4 weighted Cohen's κ")
    axB.set_title("B  Dual-Coding Concordance (Primary / Unmodified n)", loc="left", fontweight="bold", pad=10)
    axB.legend(frameon=False, loc="upper right", fontsize=5.7, labelspacing=0.25)

    # Panel C: Strictly 0-100% y-ticks (NO 120%!) showing Primary systemic pre-treatment + unmodified dotted outline
    axC = fig.add_subplot(gs[1, 1])
    idx_p = [prim_blk["coverage_21pair"][ag]["indexed_n"] for ag in agencies]
    idx_u = [unmod_blk["coverage_21pair"][ag]["indexed_n"] for ag in agencies]
    cov_p = [100.0 * n / 21.0 for n in idx_p]
    cov_u = [100.0 * n / 21.0 for n in idx_u]
    req_p = [prim_blk["coverage_21pair"][ag]["req_or_rec_n"] for ag in agencies]
    req_pct_p = [100.0 * n / 21.0 for n in req_p]
    xc = np.arange(len(agencies))
    # Draw unmodified outline behind primary bars where they differ (FDA 95.2%, Swissmedic 81.0%)
    axC.bar(xc, cov_u, width=0.56, color="none", edgecolor="#718096", linewidth=0.9, linestyle="--", label="Unmodified archive (%)")
    axC.bar(xc, cov_p, width=0.56, color="#CBD5E0", edgecolor=C_NAVY, linewidth=0.8, label="Primary pre-tx indexed (%)")
    axC.bar(xc, req_pct_p, width=0.56, color=C_RED, alpha=0.88, label="Primary Testing Req/Rec (%)")
    for i, (ip, iu, cp, cu, rp, rn) in enumerate(zip(idx_p, idx_u, cov_p, cov_u, req_pct_p, req_p)):
        top_y = max(cp, cu)
        if ip != iu:
            lbl_top = f"{rhu_ratio_pct(ip, 21, 1)}%\n({rhu_ratio_pct(iu, 21, 1)}%)"
            axC.text(i, top_y + 2.0, lbl_top, ha="center", va="bottom", fontsize=5.7, fontweight="bold", color=C_NAVY)
        else:
            axC.text(i, top_y + 2.2, f"{rhu_ratio_pct(ip, 21, 1)}%", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=C_NAVY)
        axC.text(
            i, rp / 2.0 if rp >= 12.0 else rp + 2.0, f"{rn}/21",
            ha="center", va="center" if rp >= 12.0 else "bottom",
            fontsize=6.4, color="white" if rp >= 12.0 else "#9B2C2C", fontweight="bold"
        )
    axC.set_xticks(xc)
    axC.set_xticklabels(agencies, fontweight="bold", fontsize=7.2)
    axC.set_ylim(0, 128)
    axC.set_yticks([0, 20, 40, 60, 80, 100])
    axC.set_yticklabels(["0", "20", "40", "60", "80", "100"])
    axC.set_ylabel("Share of 21 CPIC Level A pairs (%)")
    axC.set_title("C  ClinPGx Indexing Coverage & openFDA SPL Audit", loc="left", fontweight="bold", pad=16)
    axC.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.07), fontsize=5.4, columnspacing=0.8, handletextpad=0.35)
    spl = p2["openfda_spl_pgx_audit"]
    unlk = spl["unlinked_stratification"]
    miss_pct = rhu_ratio_pct(spl["records_missing_app_id"], spl["raw_records"], 1)
    axC.text(
        0.0, -0.26,
        f"openFDA SPL PGx (6 study genes): {spl['raw_records']} total → {spl['records_with_app_id']} with app IDs "
        f"({spl['distinct_applications']} distinct; {spl['distinct_nda_bla_applications']} NDA/BLA; "
        f"{spl['distinct_nda_bla_generic_strings']} generic strings);\n"
        f"{spl['records_missing_app_id']} ({miss_pct}%) unlinked (100% empty openfda block; {unlk['systemic_oncology_drugs']} systemic oncology drugs).",
        transform=axC.transAxes, fontsize=5.9, color="#2D3748", style="italic", va="top"
    )
    save_fig(fig, "Figure_3")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
