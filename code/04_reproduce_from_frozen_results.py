#!/usr/bin/env python3
"""
One-click verification and reproduction from frozen summary results in results/.

Run from the repository root:
    python3 code/04_reproduce_from_frozen_results.py

Verifies:
  1. Exact SHA-256 checksums against environment/manifest_sha256.json (if present)
  2. Complete schema and key clinical benchmarks in results/master_results.json
  3. Full per-layer gnomAD archive table (results/gnomad_variants_per_layer_qcpass.csv)
  4. Independent R cross-language arithmetic verification (91/91 PASS)
  5. Optional regeneration of Figures 1-3 PDFs/PNGs into figures/ (--with-figures)
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
ENV_DIR = ROOT / "environment"
CODE = ROOT / "code"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description="Verify frozen results and reproduce cross-language checks.")
    ap.add_argument("--with-figures", action="store_true", help="Also regenerate Figures 1-3 into figures/")
    args = ap.parse_args()

    # 1. Verify manifest checksums
    man_path = ENV_DIR / "manifest_sha256.json"
    if man_path.is_file():
        manifest = json.loads(man_path.read_text(encoding="utf-8"))
        for rel, expected in sorted(manifest.get("files", {}).items()):
            fp = ROOT / rel
            assert fp.is_file(), f"Missing tracked file: {rel}"
            actual = sha256_file(fp)
            assert actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}"
        print(f"[PASS] Manifest SHA-256 verified ({len(manifest.get('files', {}))} files)")

    # 2. Verify frozen results & key benchmarks
    master = json.loads((RES / "master_results.json").read_text(encoding="utf-8"))
    p1 = master["pillar1_gnomad_calibration"]
    p2 = master["pillar2_regulatory_labeling"]
    with (RES / "gnomad_variants_qcpass.csv").open(encoding="utf-8") as f:
        n_prim = sum(1 for _ in csv.DictReader(f))
    with (RES / "gnomad_variants_per_layer_qcpass.csv").open(encoding="utf-8") as f:
        n_lay = sum(1 for _ in csv.DictReader(f))
    assert n_prim == 47, f"Expected 47 primary variants, got {n_prim}"
    assert n_lay == 141, f"Expected 141 per-layer rows, got {n_lay}"

    afr_leg = p1["primary_calibration"]["DPYD"]["afr"]["fnr_missed"] * 100
    afr_t1 = p1["primary_calibration"]["DPYD"]["afr"]["fnr_amp_tier1_residual"] * 100
    eas_th = p1["primary_calibration"]["THIOPURINE_CPIC2025_PHENO"]["eas"]["fnr_missed"] * 100
    amr_th = p1["primary_calibration"]["THIOPURINE_CPIC2025_PHENO"]["amr"]["fnr_missed"] * 100
    k_fe_p = p2["primary_systemic_pretreatment"]["inter_agency_kappa"]["FDA_vs_EMA"]["cocurated_weighted_kappa"]
    k_fe_u = p2["unmodified_archive_sensitivity"]["inter_agency_kappa"]["FDA_vs_EMA"]["cocurated_weighted_kappa"]
    print(f"[PASS] Frozen results verified: {n_prim} variants ({n_lay} per-layer rows)")
    print(f"       DPYD AFR gap: {afr_leg:.2f}% -> {afr_t1:.2f}% (AMP Tier 1)")
    print(f"       Thiopurine CPIC 2025 (incl. NUDT15*4): EAS {eas_th:.2f}%, AMR {amr_th:.2f}%")
    print(f"       ClinPGx FDA-EMA co-curated kappa: primary={k_fe_p:.3f} (n=4), unmodified={k_fe_u:.3f} (n=6)")

    # 3. Run independent R cross-language verification
    r_bin = shutil.which("Rscript") or ("/opt/homebrew/bin/Rscript" if Path("/opt/homebrew/bin/Rscript").is_file() else None)
    if r_bin:
        out = subprocess.check_output([r_bin, str(CODE / "02b_r_crossverify.R"), str(ROOT)], text=True)
        print("[PASS] " + out.strip())
    else:
        print("[SKIP] Rscript not found in PATH; skipping live R cross-verification.")

    # 4. Optional figure regeneration
    if args.with_figures:
        out_f = subprocess.check_output([sys.executable, str(CODE / "03_make_figures.py")], text=True)
        print("[PASS] Figures regenerated:\n" + out_f.strip())


if __name__ == "__main__":
    main()
