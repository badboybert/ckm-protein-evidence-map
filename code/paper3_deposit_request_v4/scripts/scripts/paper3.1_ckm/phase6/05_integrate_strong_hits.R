## ============================================================================
## Phase 6 — Script 05: Integrate Strong Hits with Intermediate Phenotypes
## ============================================================================
## Purpose: Build the strong gene-disease pairs × 6 intermediates grid,
##          assign dual thresholds, direction consistency, mechanism labels.
## Output:
##   results/phase6_integration/strong_hits_intermediate.csv  (row count derived at runtime)
##   results/phase6_integration/strong_hits_mechanism_summary.csv  (row count derived at runtime)
##   results/phase6_integration/phase6_integration_summary.json
## ============================================================================

# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
if (!exists(".P31R_ARCHIVE")) {
  .p31r_f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  .P31R_ARCHIVE <- if (nzchar(Sys.getenv("P31R_ARCHIVE"))) Sys.getenv("P31R_ARCHIVE") else {
    if (!length(.p31r_f)) stop("run with Rscript <file>, or set the environment variable P31R_ARCHIVE to the archive root")
    normalizePath(file.path(dirname(.p31r_f[1]), "..", "..", "..", "..", "..", ".."), winslash = "/", mustWork = FALSE)
  }
  .P31R_V3 <- file.path(.P31R_ARCHIVE, "code")
  .P31R_EXT <- Sys.getenv("P31R_EXTERNAL", file.path(.P31R_ARCHIVE, "external_inputs"))
  .P31R_CKM <- file.path(.P31R_EXT, "CKM papers")
}
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

source(paste0(.P31R_EXT, "/E/20260331-CKM/Paper 3/R/00_config.R"))  # N_PROTEINS (derived; tracks 1635 (previous generation)/1682 cascade)

cat("=== Phase 6 Integration: Strong Hits × Intermediates ===\n\n")

BASE <- paste0(.P31R_EXT, "/E/20260331-CKM/Paper 3")
if (!exists("P6_OUT_DIR")) P6_OUT_DIR <- file.path(BASE, "results/phase6_integration")  # A6: corrected wrapper overrides
OUT_DIR <- P6_OUT_DIR
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Thresholds ────────────────────────────────────────────────────────────
BONF_PROTEOME <- 0.05 / (N_PROTEINS * 6)   # 6 = #intermediate outcomes (design constant); N_PROTEINS derived (was 0.05/(1635 (previous generation)*6) = 5.10e-6)
BONF_TARGETED <- NULL  # computed dynamically below based on actual gene count
FDR_ALPHA     <- 0.05
SUGGESTIVE_P  <- 0.05

INTERMEDIATES <- c("BMI", "SBP", "LDL-C", "TG", "HbA1c", "CRP")

cat("Proteome-wide Bonferroni:", format(BONF_PROTEOME, digits = 4), "\n")
# Targeted Bonferroni computed after loading strong hits

# ── Load strong hits (gene × disease pairs) ──────────────────────────────
if (!exists("P6_PAIRS")) P6_PAIRS <- file.path(BASE,
  "results/phase4_annotation/table_s_pair_evidence.csv")  # A6: corrected wrapper overrides
strong_hits <- fread(P6_PAIRS)
if (!nrow(strong_hits)) stop("05_integrate_strong_hits: strong pairs file (P6_PAIRS) is empty: ", P6_PAIRS)   # Codex backfill-review fix
n_unique_genes <- uniqueN(strong_hits$gene)
BONF_TARGETED <- 0.05 / (n_unique_genes * 6)
cat("Strong hits loaded:", nrow(strong_hits), "pairs,",
    n_unique_genes, "unique genes\n")
cat("Targeted Bonferroni:", format(BONF_TARGETED, digits = 4), "\n\n")

strong_pairs <- strong_hits[, .(
  pair_id = paste(gene, outcome, sep = "~"),
  gene,
  disease_outcome = outcome,
  disease_beta = mr_beta,
  disease_pval = mr_pval
)]

# ── Load Phase 6 results (primary method only) ──────────────────────────
if (!exists("P6_INTER")) P6_INTER <- file.path(BASE,
  "results/phase2b_intermediate/mr_intermediate_all.rds")  # A6: corrected wrapper overrides
all_res <- readRDS(P6_INTER)
setDT(all_res)
primary <- all_res[method %in% c("Wald ratio", "Inverse variance weighted")]
cat("Phase 6 primary method rows:", nrow(primary), "\n")
# Codex backfill-review fix: fail loud on empty/malformed Phase 6 inputs rather than build an empty integration grid
if (!nrow(primary)) stop("05_integrate_strong_hits: Phase 6 primary-method rows empty (no Wald/IVW)")
if (!"fdr_p" %in% names(all_res)) stop("05_integrate_strong_hits: mr_intermediate missing 'fdr_p' (needed for FDR tiering)")
if (!is.finite(N_PROTEINS) || N_PROTEINS <= 0) stop("05_integrate_strong_hits: N_PROTEINS not finite/positive -- Bonferroni denominator invalid")

# Map outcome_id to outcome_name if not already present
outcome_map <- c(
  "GIANT_Locke2015_BMI" = "BMI", "SBP_Evangelou2018_local" = "SBP", "GLGC2013_LDL" = "LDL-C",
  "GLGC2013_TG" = "TG", "MAGIC2017_HbA1c" = "HbA1c", "ieu-b-35" = "CRP"
)
if (!"outcome_name" %in% names(primary)) {
  primary[, outcome_name := outcome_map[outcome_id]]
}

# Prepare Phase 6 for join: rename to avoid collision
p2b <- primary[, .(
  gene,
  intermediate = outcome_name,
  intermediate_beta = b,
  intermediate_se = se,
  intermediate_pval = pval,
  intermediate_fdr = fdr_p
)]

# ── Step 1: Build the full strong-pairs × 6-intermediates grid ───────────
# n_strong_pairs × 6 intermediates (row count derived at runtime)
grid <- CJ(pair_idx = seq_len(nrow(strong_pairs)),
            intermediate = INTERMEDIATES)
grid <- cbind(
  strong_pairs[grid$pair_idx],
  intermediate = grid$intermediate
)

expected_grid <- nrow(strong_pairs) * length(INTERMEDIATES)
cat(sprintf("Grid rows: %d (expected %d)\n", nrow(grid), expected_grid))
stopifnot(nrow(grid) == expected_grid)

# Left join Phase 6 results (by gene + intermediate)
integrated <- merge(grid, p2b,
                    by = c("gene", "intermediate"),
                    all.x = TRUE)  # LEFT JOIN: keep the full expected grid

cat(sprintf("Integrated rows: %d (expected %d)\n", nrow(integrated), expected_grid))
stopifnot(nrow(integrated) == expected_grid)
# Codex backfill-review fix: a stale/wrong-id Phase 6 file joins ZERO matches -> a full-size but biologically EMPTY grid.
if (sum(!is.na(integrated$intermediate_pval)) == 0) stop("05_integrate_strong_hits: ZERO strong-gene x intermediate matches after join -- P6_INTER stale / wrong ids?")
if (!all(INTERMEDIATES %in% unique(primary$outcome_name))) stop("05_integrate_strong_hits: primary MR missing intermediate outcome(s): ", paste(setdiff(INTERMEDIATES, unique(primary$outcome_name)), collapse = ", "))

# ── Step 2: Assign significance level ────────────────────────────────────
integrated[, sig_level := fcase(
  is.na(intermediate_pval), "missing",
  intermediate_pval < BONF_PROTEOME, "bonf_proteome",
  intermediate_pval < BONF_TARGETED, "bonf_targeted",
  !is.na(intermediate_fdr) & intermediate_fdr < FDR_ALPHA, "fdr",
  intermediate_pval < SUGGESTIVE_P, "suggestive",
  default = "ns"
)]

cat("\nSignificance distribution:\n")
print(integrated[, .N, by = sig_level][order(-N)])

# ── Step 3: Direction consistency ────────────────────────────────────────
# All 6 intermediates: higher = worse health
# Disease beta: positive = risk-increasing
# direction_consistent: same sign means protein pushes both in same direction
integrated[, direction_consistent := fifelse(
  is.na(intermediate_beta) | is.na(disease_beta), NA,
  sign(intermediate_beta) == sign(disease_beta)
)]
integrated[, direction_rule := "sign_match_higher_worse"]

cat("\nDirection consistency (among non-NA):\n")
print(integrated[!is.na(direction_consistent), .N, by = direction_consistent])

# ── Step 4: Mechanism classification ─────────────────────────────────────
# Primary label: only targeted-Bonferroni- or FDR-significant mediation hits (phase6 mediation significance, NOT the evidence tier)
# Suggestive: separate column

classify_mechanism <- function(pair_dt) {
  # pair_dt: rows for one pair_id (6 intermediates; the grid above is complete, so an intermediate
  # that was never tested is present here with sig_level "missing")
  # DIRECTION CONSISTENCY IS REQUIRED, not merely recorded. direction_consistent is computed in
  # step 3 above and was then ignored here, so an association whose protein->intermediate and
  # protein->disease signs OPPOSE was labelled a mediating pathway: the two effects do not compose
  # into a route. On this generation 36 of 77 significant pair-intermediate rows are
  # counter-directional and 22 of 76 pair labels change once they are excluded -- ADAM15-eGFR, for
  # one, was "Glycemic pathway" from an HbA1c beta of -0.006447 against a disease beta of +0.002197.
  # %in% TRUE, not == TRUE: direction_consistent is NA wherever either beta is missing, and NA must
  # not select a row.
  sig <- pair_dt[sig_level %in% c("bonf_proteome", "bonf_targeted", "fdr") & direction_consistent %in% TRUE]
  sug <- pair_dt[sig_level == "suggestive" & direction_consistent %in% TRUE]

  sig_ints <- sig$intermediate
  sug_ints <- sug$intermediate
  # NOT TESTED IS NOT A NEGATIVE RESULT. Both cases used to reach the same empty-signal label, so a
  # pair with no mediator result at all was counted among the tested nulls. This generation has 76
  # of 378 gene x intermediate cells missing, and ADM, PECAM1 and RAD23B have no result for any of
  # the six.
  n_tested <- sum(pair_dt$sig_level != "missing")

  assign_label <- function(ints) {
    if (n_tested == 0) return("No intermediate tested")
    if (length(ints) == 0) return("No measured intermediate signal")
    pathways <- c()
    if (any(ints %in% c("LDL-C", "TG")))  pathways <- c(pathways, "Lipid")
    if ("HbA1c" %in% ints)                 pathways <- c(pathways, "Glycemic")
    if ("SBP" %in% ints)                   pathways <- c(pathways, "Hemodynamic")
    if ("BMI" %in% ints)                   pathways <- c(pathways, "Metabolic/adiposity")
    if ("CRP" %in% ints)                   pathways <- c(pathways, "Inflammatory")
    if (length(pathways) >= 2) return("Broad pleiotropic")
    return(paste0(pathways, " pathway"))
  }

  # Top intermediate by p-value (among significant)
  top_int <- NA_character_
  if (nrow(sig) > 0) {
    top_int <- sig[which.min(intermediate_pval), intermediate]
  } else if (nrow(sug) > 0) {
    top_int <- sug[which.min(intermediate_pval), intermediate]
  }

  data.table(
    n_sig_intermediates = nrow(sig),
    # THE TESTABILITY COUNT TRAVELS WITH THE LABEL, so a reader can tell a pair with six tested
    # nulls from one with two tested nulls and four cells that were never measured. Without it the
    # mechanism distribution's empty-signal category cannot be interpreted at all.
    n_intermediates_tested = n_tested,
    top_intermediate = top_int,
    mechanism_label = assign_label(sig_ints),
    mechanism_suggestive = assign_label(c(sig_ints, sug_ints)),
    intermediate_profile = paste(sig_ints, collapse = ", ")
  )
}

mechanism <- integrated[, classify_mechanism(.SD), by = pair_id]
mechanism <- merge(
  strong_pairs,
  mechanism,
  by = "pair_id"
)

cat("\nMechanism classification:\n")
print(mechanism[, .N, by = mechanism_label][order(-N)])

# ── Write outputs ────────────────────────────────────────────────────────
integrated[, intermediate_ukb_overlap := intermediate == "SBP"]   # P6#3 2026-07-04: carry SBP UKB-overlap disclosure into the integration table
# Order columns
setcolorder(integrated, c(
  "pair_id", "gene", "disease_outcome", "disease_beta", "disease_pval",
  "intermediate", "intermediate_beta", "intermediate_se",
  "intermediate_pval", "intermediate_fdr", "sig_level",
  "direction_consistent", "direction_rule", "intermediate_ukb_overlap"
))
integrated <- integrated[order(pair_id, intermediate)]

fwrite(integrated, file.path(OUT_DIR, "strong_hits_intermediate.csv"))
cat("\nWrote: strong_hits_intermediate.csv (", nrow(integrated), "rows )\n")

# Order columns for the mechanism summary
setcolorder(mechanism, c(
  "pair_id", "gene", "disease_outcome", "disease_beta", "disease_pval",
  "n_sig_intermediates", "top_intermediate",
  "mechanism_label", "mechanism_suggestive", "intermediate_profile"
))
mechanism <- mechanism[order(pair_id)]

fwrite(mechanism, file.path(OUT_DIR, "strong_hits_mechanism_summary.csv"))
cat("Wrote: strong_hits_mechanism_summary.csv (", nrow(mechanism), "rows )\n")

# Summary JSON
summary_json <- list(
  date = as.character(Sys.time()),
  n_strong_pairs = nrow(strong_pairs),
  n_unique_genes = uniqueN(strong_pairs$gene),
  n_intermediates = length(INTERMEDIATES),
  n_grid_rows = nrow(integrated),
  bonferroni_proteome = BONF_PROTEOME,
  bonferroni_targeted = BONF_TARGETED,
  sig_distribution = as.list(table(integrated$sig_level, useNA = "ifany")),
  n_with_result = sum(!is.na(integrated$intermediate_pval)),
  n_missing = sum(is.na(integrated$intermediate_pval)),
  mechanism_distribution = as.list(table(mechanism$mechanism_label)),
  direction_consistency = list(
    consistent = sum(integrated$direction_consistent == TRUE, na.rm = TRUE),
    inconsistent = sum(integrated$direction_consistent == FALSE, na.rm = TRUE),
    na = sum(is.na(integrated$direction_consistent))
  )
)
write(toJSON(summary_json, pretty = TRUE, auto_unbox = TRUE, digits = NA),   # P6-F07: digits=NA keeps full precision (default digits=4 rounded bonferroni_targeted 1.7e-4 -> 0.0002)
      file.path(OUT_DIR, "phase6_integration_summary.json"))
cat("Wrote: phase6_integration_summary.json\n")

cat("\n=== Integration Complete ===\n")
