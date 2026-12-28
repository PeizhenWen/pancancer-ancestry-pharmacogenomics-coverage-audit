#!/usr/bin/env Rscript
# Independent R Cross-Language Arithmetic Verification for Cross-Ancestry Oncology PGx Coverage
# and Multi-Agency Regulatory Annotation Audit (12-digit JSON precision).
# Verifies all sentinel Pillar 1 (gnomAD AFs, Wilson CIs, DPYD Legacy/AMP Tier 1/Activity Score,
# UGT1A1 primary & pure WGS-only, Thiopurine Variant & CPIC 2025 Phenotype incl. NUDT15*4,
# CYP2D6 single-marker) and Pillar 2 (ALL 10 agency pairs in BOTH primary systemic pre-treatment
# and unmodified all-record archive codings + EMA Art. 31 + openFDA/ClinPGx integer counts).

suppressPackageStartupMessages({ library(jsonlite) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  base_dir <- normalizePath(args[1])
} else {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) >= 1) {
    base_dir <- normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."))
  } else {
    base_dir <- normalizePath(".")
  }
}

if (dir.exists(file.path(base_dir, "03_results"))) {
  res_dir <- file.path(base_dir, "03_results")
  ver_dir <- file.path(base_dir, "06_verification")
} else {
  res_dir <- file.path(base_dir, "results")
  ver_dir <- file.path(base_dir, "environment")
}
dir.create(ver_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(capture.output(sessionInfo()), file.path(ver_dir, "r_session_info.txt"))

py <- fromJSON(file.path(res_dir, "master_results.json"), simplifyVector = FALSE)
gvar <- read.csv(file.path(res_dir, "gnomad_variants_qcpass.csv"), stringsAsFactors = FALSE)
glay <- read.csv(file.path(res_dir, "gnomad_variants_per_layer_qcpass.csv"), stringsAsFactors = FALSE)
cmat <- read.csv(file.path(res_dir, "clinpgx_21pair_agency_matrix.csv"), stringsAsFactors = FALSE)
mv   <- read.csv(file.path(res_dir, "multiverse_sensitivity.csv"), stringsAsFactors = FALSE)

checks <- list()
add_check <- function(name, py_val, r_val, tol = 1e-10) {
  diff <- abs(as.numeric(py_val) - as.numeric(r_val))
  checks[[length(checks) + 1]] <<- list(
    estimand = name, python = as.numeric(py_val), r = as.numeric(r_val),
    abs_diff = diff, tol = tol, pass = is.finite(diff) && (diff <= tol)
  )
}

wilson_r <- function(ac, an, z = 1.959963984540054) {
  p <- ac / an; den <- 1 + z^2 / an
  ctr <- (p + z^2 / (2 * an)) / den
  hlf <- z * sqrt((p * (1 - p) + z^2 / (4 * an)) / an) / den
  c(max(0, ctr - hlf), min(1, ctr + hlf))
}

# 1. Sentinel AFs & Wilson 95% CIs (12 checks: 3 AFR + AMR NUDT15*4)
for (spec in list(
  list(rs = "rs115232898", anc = "afr", lbl = "DPYD_rs115232898_AFR", key = "DPYD_rs115232898_c557AG"),
  list(rs = "rs146356975", anc = "afr", lbl = "DPYD_rs146356975_AFR", key = "DPYD_rs146356975_c868AG"),
  list(rs = "rs59421388",  anc = "afr", lbl = "CYP2D6_rs59421388_AFR", key = "CYP2D6_rs59421388_c1012GA"),
  list(rs = "rs147390019", anc = "amr", lbl = "NUDT15_rs147390019_AMR", key = "NUDT15_rs147390019_star4_AMR")
)) {
  row <- gvar[gvar$rsid == spec$rs, ][1, ]
  ac <- row[[paste0("ac_", spec$anc)]]; an <- row[[paste0("an_", spec$anc)]]
  af_r <- ac / an; w_r <- wilson_r(ac, an)
  py_o <- py$pillar1_gnomad_calibration$locked_sentinel_verification[[spec$key]]
  add_check(paste0(spec$lbl, "_AF"), py_o$af, af_r)
  add_check(paste0(spec$lbl, "_WilsonLo"), py_o$ci_lo, w_r[1])
  add_check(paste0(spec$lbl, "_WilsonHi"), py_o$ci_hi, w_r[2])
}

# 2. DPYD Legacy, AMP Tier 1 & Activity Score (AS<=0.5 PM)
dpyd_sub <- gvar[gvar$gene == "DPYD", ]
for (anc in c("afr", "nfe", "sas")) {
  col <- paste0("af_", anc)
  qn <- sum(dpyd_sub[[col]][toupper(as.character(dpyd_sub$narrow_panel)) == "TRUE"])
  qa <- sum(dpyd_sub[[col]][toupper(as.character(dpyd_sub$amp_tier1_dpyd)) == "TRUE"])
  qe <- sum(dpyd_sub[[col]])
  q0 <- sum(dpyd_sub[[col]][dpyd_sub$as_val == 0])
  q5 <- sum(dpyd_sub[[col]][dpyd_sub$as_val == 0.5])
  add_check(paste0("P1_DPYD_", toupper(anc), "_LegacyGap"), py$pillar1_gnomad_calibration$primary_calibration$DPYD[[anc]]$fnr_missed, 1 - (1 - (1 - qn)^2) / (1 - (1 - qe)^2))
  add_check(paste0("P1_DPYD_", toupper(anc), "_AMPTier1ResidualGap"), py$pillar1_gnomad_calibration$primary_calibration$DPYD[[anc]]$fnr_amp_tier1_residual, 1 - (1 - (1 - qa)^2) / (1 - (1 - qe)^2))
  add_check(paste0("P1_DPYD_", toupper(anc), "_PM_ASle05"), py$pillar1_gnomad_calibration$primary_calibration$DPYD[[anc]]$activity_score$expanded$pm_as_le_05, q0^2 + 2 * q0 * q5)
}

# 3. UGT1A1 Primary & Pure WGS-Only (N=76,215)
ugt_sub <- gvar[gvar$gene == "UGT1A1", ]
ugt_wgs <- glay[glay$gene == "UGT1A1" & glay$layer == "genome", ]
for (anc in c("eas", "nfe")) {
  col <- paste0("af_", anc)
  qn <- sum(ugt_sub[[col]][toupper(as.character(ugt_sub$narrow_panel)) == "TRUE"])
  qe <- sum(ugt_sub[[col]])
  add_check(paste0("P1_UGT1A1_", toupper(anc), "_PMGap"), py$pillar1_gnomad_calibration$primary_calibration$UGT1A1[[anc]]$fnr_missed, 1 - (qn^2) / (qe^2))
  qnw <- sum(ugt_wgs[[col]][toupper(as.character(ugt_wgs$narrow_panel)) == "TRUE"])
  qew <- sum(ugt_wgs[[col]])
  add_check(paste0("P1_UGT1A1_", toupper(anc), "_PureWGS_PMGap"), py$pillar1_gnomad_calibration$sens_ugt_wgs_only$UGT1A1[[anc]]$fnr_missed, 1 - (qnw^2) / (qew^2))
}

# 4. Thiopurine Variant & CPIC 2025 Phenotype (including NUDT15*4!)
tpmt_sub <- gvar[gvar$gene == "TPMT", ]
nudt_sub <- gvar[gvar$gene == "NUDT15", ]
for (anc in c("afr", "eas", "sas", "amr", "nfe")) {
  col <- paste0("af_", anc)
  t2 <- tpmt_sub[[col]][tpmt_sub$rsid == "rs1800462"]
  t3b <- tpmt_sub[[col]][tpmt_sub$rsid == "rs1800460"]
  t3c <- tpmt_sub[[col]][tpmt_sub$rsid == "rs1142345"]
  t4 <- tpmt_sub[[col]][tpmt_sub$rsid == "rs1800584"]
  t8 <- tpmt_sub[[col]][tpmt_sub$rsid == "rs56161402"]
  n3 <- nudt_sub[[col]][nudt_sub$rsid == "rs116855232"]
  n4 <- nudt_sub[[col]][nudt_sub$rsid == "rs147390019"]
  n5 <- nudt_sub[[col]][nudt_sub$rsid == "rs186364861"]
  n9 <- nudt_sub[[col]][nudt_sub$rsid == "rs746071566"]
  qtn <- t2 + max(t3b, t3c)
  ptn <- 1 - (1 - qtn)^2
  pjv <- 1 - (1 - (qtn + t4 + t8))^2 * (1 - (n3 + n4 + n5 + n9))^2
  add_check(paste0("P1_Thiopurine_", toupper(anc), "_VariantGap"), py$pillar1_gnomad_calibration$primary_calibration$THIOPURINE_VARIANT[[anc]]$fnr_missed, 1 - ptn / pjv)
  ptp <- (1 - (1 - (qtn + t4))^2) + t8^2
  pnp <- (1 - (1 - (n3 + n4 + n9))^2) + n5^2
  pjp <- 1 - (1 - ptp) * (1 - pnp)
  add_check(paste0("P1_Thiopurine_", toupper(anc), "_CPIC2025PhenoGap"), py$pillar1_gnomad_calibration$primary_calibration$THIOPURINE_CPIC2025_PHENO[[anc]]$fnr_missed, 1 - ptn / pjp)
}

# 5. CYP2D6 Unadjusted & Cis-Adjusted Marker Gaps
d6_sub <- gvar[gvar$gene == "CYP2D6", ]
for (anc in c("afr", "eas", "nfe")) {
  col <- paste0("af_", anc)
  d4 <- d6_sub[[col]][d6_sub$rsid == "rs3892097"]
  nar <- sum(d6_sub[[col]][toupper(as.character(d6_sub$narrow_panel)) == "TRUE"])
  raw_e <- sum(d6_sub[[col]])
  cis_e <- sum(ifelse(d6_sub$rsid == "rs1065852", pmax(0, d6_sub[[col]] - d4), d6_sub[[col]]))
  add_check(paste0("P1_CYP2D6_", toupper(anc), "_UnadjMarkerGap"), py$pillar1_gnomad_calibration$cyp2d6_marker_level_audit[[anc]]$unadjusted_af_weighted_marker_gap, 1 - nar / raw_e)
  add_check(paste0("P1_CYP2D6_", toupper(anc), "_CisAdjMarkerGap"), py$pillar1_gnomad_calibration$cyp2d6_marker_level_audit[[anc]]$cis_adjusted_marker_gap_sens, 1 - nar / cis_e)
}

# 6. Fixed 0..4 Ordinal Linear-Weighted Cohen's Kappa across ALL 10 agency pairs (BOTH Primary & Unmodified!)
wkappa_fixed <- function(v1, v2, max_cat = 4) {
  k <- max_cat + 1
  O <- matrix(0, k, k)
  for (i in seq_along(v1)) O[v1[i] + 1, v2[i] + 1] <- O[v1[i] + 1, v2[i] + 1] + 1
  O <- O / sum(O)
  E <- outer(rowSums(O), colSums(O))
  W <- abs(outer(0:max_cat, 0:max_cat, "-")) / max_cat
  den <- sum(W * E)
  if (den <= 1e-12) return(NA_real_)
  1 - sum(W * O) / den
}

agencies <- c("FDA", "EMA", "PMDA", "HCSC", "Swissmedic")
for (mode_spec in list(
  list(tag = "Prim", suf = "_primary_rank", py_blk = py$pillar2_regulatory_labeling$primary_systemic_pretreatment),
  list(tag = "Unmod", suf = "_unmodified_rank", py_blk = py$pillar2_regulatory_labeling$unmodified_archive_sensitivity)
)) {
  for (i in 1:(length(agencies) - 1)) {
    for (j in (i + 1):length(agencies)) {
      a1 <- agencies[i]; a2 <- agencies[j]
      c1 <- paste0(a1, mode_spec$suf); c2 <- paste0(a2, mode_spec$suf)
      pk <- mode_spec$py_blk$inter_agency_kappa[[paste0(a1, "_vs_", a2)]]
      co <- cmat[cmat[[c1]] >= 0 & cmat[[c2]] >= 0, ]
      r_co <- wkappa_fixed(co[[c1]], co[[c2]])
      r_f21 <- wkappa_fixed(pmax(0, cmat[[c1]]), pmax(0, cmat[[c2]]))
      if (!is.null(pk$cocurated_weighted_kappa) && !is.na(r_co)) {
        add_check(paste0("P2_", mode_spec$tag, "_Kappa_", a1, "_", a2, "_Co"), pk$cocurated_weighted_kappa, r_co)
      }
      add_check(paste0("P2_", mode_spec$tag, "_Kappa_", a1, "_", a2, "_Full21"), pk$full21_archive_weighted_kappa, r_f21)
    }
  }
  co_fe <- cmat[cmat[[paste0("FDA", mode_spec$suf)]] >= 0 & cmat[[paste0("EMA", mode_spec$suf)]] >= 0, ]
  pk_fe <- mode_spec$py_blk$inter_agency_kappa$FDA_vs_EMA
  add_check(paste0("P2_", mode_spec$tag, "_FDA_EMA_Art31_R4"), pk_fe$ema_art31_rank4_kappa, wkappa_fixed(c(co_fe[[paste0("FDA", mode_spec$suf)]], 4), c(co_fe[[paste0("EMA", mode_spec$suf)]], 4)))
  add_check(paste0("P2_", mode_spec$tag, "_FDA_EMA_Art31_R3"), pk_fe$ema_art31_rank3_kappa, wkappa_fixed(c(co_fe[[paste0("FDA", mode_spec$suf)]], 4), c(co_fe[[paste0("EMA", mode_spec$suf)]], 3)))
}

# 7. Structural counts parity (variants, per-layer rows, multiverse specs, ClinPGx 21-pair coverage counts)
add_check("Count_PrimaryVariants", nrow(gvar), 47)
add_check("Count_PerLayerRows", nrow(glay), 47 * 3)
add_check("Count_MultiverseSpecs", nrow(mv), 14)
add_check("Count_ClinPGx_FDA_PrimaryIndexed", py$pillar2_regulatory_labeling$primary_systemic_pretreatment$coverage_21pair$FDA$indexed_n, sum(cmat$FDA_primary_rank >= 0))
add_check("Count_ClinPGx_Swissmedic_PrimaryIndexed", py$pillar2_regulatory_labeling$primary_systemic_pretreatment$coverage_21pair$Swissmedic$indexed_n, sum(cmat$Swissmedic_primary_rank >= 0))
add_check("Count_ClinPGx_EMA_Indexed", py$pillar2_regulatory_labeling$primary_systemic_pretreatment$coverage_21pair$EMA$indexed_n, sum(cmat$EMA_primary_rank >= 0))

n_pass <- sum(vapply(checks, function(x) x$pass, logical(1)))
max_d  <- max(vapply(checks, function(x) x$abs_diff, numeric(1)))
out <- list(
  engine = "R 4.5.3 independent cross-language arithmetic verification (v5.1)",
  total = length(checks), passed = n_pass, failed = length(checks) - n_pass,
  max_abs_diff = max_d, checks = checks
)
write_json(out, file.path(res_dir, "r_crossverify.json"), auto_unbox = TRUE, pretty = TRUE, digits = 12)
cat(sprintf("R Cross-Verification v5.1: %d/%d PASS (max |diff| = %.2e)\n", n_pass, length(checks), max_d))
if (n_pass != length(checks)) quit(status = 1)
