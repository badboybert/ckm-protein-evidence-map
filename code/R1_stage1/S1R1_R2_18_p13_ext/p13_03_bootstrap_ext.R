# i10_03_bootstrap.R -- item 10 run, step 3 of 4, governed by the FROZEN pre-declaration (md5 asserted below), section 9.
# Rule 3(ii) and the colocalization bootstrap: the same 5,000 draws of the 503 panel as Stage 1 TGFB1
# (R1_stage1/S1R1_R2_02_tgfb1/boot_idx_5000x503.i2, int16 LE, 0-based, md5 1b47b4b5), retained signal set held fixed.
# Per draw and pair: the contrast (ratio_diff, aware, 2nd order) on the A/B sub-block of the all-signal joint fit, and at A and at B
# the outcome's conditional z and the conditional PP.H4 by abf_direct (the window x retained correlations of the draw; a set SNP
# monomorphic in a draw gets r = 0 and is counted, as in Stage 1 DPEP1). eGFR: sdY estimated per draw as coloc.abf does.
# Benjamini-Hochberg per draw is done in step 4 over the whole family. Before the draws, an identity draw must reproduce the
# full-panel 503 values of step 2. Resumable per pair (work/<pair>/boot_<mode>.tsv written atomically).
# Usage: Rscript i10_03_bootstrap.R [--mode=main|altA] [--only=GENE-OUTCOME,...]
# [portability] declared transform (rel_portability.py): archive-relative roots. Environment P31R_ARCHIVE overrides; by default the archive root is
# derived from this file's place (<archive>/code/<path>). P31R_EXTERNAL points at third-party inputs that are not in the release.
if (!exists(".P31R_ARCHIVE")) {
  .p31r_f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  .P31R_ARCHIVE <- if (nzchar(Sys.getenv("P31R_ARCHIVE"))) Sys.getenv("P31R_ARCHIVE") else {
    if (!length(.p31r_f)) stop("run with Rscript <file>, or set the environment variable P31R_ARCHIVE to the archive root")
    normalizePath(file.path(dirname(.p31r_f[1]), "..", "..", ".."), winslash = "/", mustWork = FALSE)
  }
  .P31R_V3 <- file.path(.P31R_ARCHIVE, "code")
  .P31R_EXT <- Sys.getenv("P31R_EXTERNAL", file.path(.P31R_ARCHIVE, "external_inputs"))
  .P31R_CKM <- file.path(.P31R_EXT, "CKM papers")
}
suppressPackageStartupMessages({ library(data.table); library(coloc) })
V3 <- .P31R_V3
OD <- file.path(V3, "R1_stage1/S1R1_R2_18_p13_ext"); WK <- file.path(OD, Sys.getenv("P13TREE")); stopifnot(Sys.getenv("P13TREE") %in% c("work_ext", "work_extpz"))
FROZEN <- file.path(V3, "R2_rewrite/review_R2/P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md")
GLS <- file.path(V3, "R1_stage1/S1R1_R2_00_resources/gls_q.R")
S5 <- file.path(V3, "R1_stage1/S1R1_R2_05_dpep1/S5_common.R")
BIDX <- file.path(V3, "R1_stage1/S1R1_R2_02_tgfb1/boot_idx_5000x503.i2")
say <- function(...) {
  line <- sprintf("%s [03_bootstrap] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...))
  cat(line, "\n", sep = ""); cat(line, "\n", sep = "", file = file.path(OD, "run.log"), append = TRUE)
}
stopifnot(unname(tools::md5sum(FROZEN)) == "d363f7a16738d248b13ba983a3f77623")
AMEND1 <- file.path(V3, "R2_rewrite/review_R2/P31R_R2_ITEM10_PRESPEC_AMEND1.md")
stopifnot(unname(tools::md5sum(AMEND1)) == "8ae0b21edfc541faa61ea8f97e2db6a8",
          strsplit(readLines(paste0(AMEND1, "5"), warn = FALSE)[1], " ")[[1]][1] == "8ae0b21edfc541faa61ea8f97e2db6a8")
stopifnot(unname(tools::md5sum(GLS)) == "b7390fdf5b6f2f9c1d30c298d6afdafc", unname(tools::md5sum(S5)) == "1835b57e33b7b8c928c3418dd6977494")
stopifnot(unname(tools::md5sum(BIDX)) == "1b47b4b5ef592be7ee1a612ef7124ff1")
source(GLS)
NEED <- c("ratio_diff", "condition_z", "coloc_pair", "abf_direct", "P1", "P2", "P12", "COLLIN")
got <- character(0)
for (e in parse(S5, keep.source = FALSE)) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% NEED) {
    eval(e, globalenv()); got <- c(got, as.character(e[[2]]))
  }
}
stopifnot(length(got) == length(NEED), setequal(got, NEED))
args <- commandArgs(trailingOnly = TRUE)
MODE <- sub("^--mode=", "", c(grep("^--mode=", args, value = TRUE), "--mode=main")[1])
ONLY <- grep("^--only=", args, value = TRUE); ONLY <- if (length(ONLY)) strsplit(sub("^--only=", "", ONLY), ",")[[1]] else NULL
IDX <- matrix(readBin(BIDX, "integer", n = 5000 * 503 + 1, size = 2, endian = "little"), 5000, 503, byrow = TRUE) + 1L
stopifnot(nrow(IDX) == 5000, all(IDX >= 1 & IDX <= 503))
say("start mode %s; boot idx 1b47b4b5 (5000 x 503, first draw starts %s); script md5 %s", MODE, paste(IDX[1, 1:6], collapse = ","),
    unname(tools::md5sum(file.path(OD, "p13_03_bootstrap_ext.R"))))

one_draw <- function(B, ix) {
  g <- B$G[ix, , drop = FALSE]
  gr <- g[, B$vpos, drop = FALSE]
  out <- list(valid = all(apply(gr, 2, sd) > 0))
  if (!out$valid) return(out)
  Rr <- cor(gr)
  v <- B$vpos; sub <- c(B$iA, B$iB)
  jp <- joint_effects(B$bP[v], B$sP[v], Rr); jm <- joint_effects(B$bY[v], B$sY[v], Rr)
  rd <- ratio_diff(list(b = jp$b[sub], V = jp$V[sub, sub]), list(b = jm$b[sub], V = jm$V[sub, sub]), "aware", "2nd")
  out[c("kA", "kB", "seA", "seB", "d", "se_d", "p")] <- rd[c("kA", "kB", "seA", "seB", "d", "se_d", "p")]
  rr <- suppressWarnings(cor(g, gr)); out$nmono <- sum(!is.finite(rr[, 1])); rr[!is.finite(rr)] <- 0
  zP <- B$bP / B$sP; zY <- B$bY / B$sY
  for (X in c("A", "B")) {
    iX <- if (X == "A") B$iA else B$iB
    S <- v[-iX]
    RiS <- rr[, -iX, drop = FALSE]; RSS <- Rr[-iX, -iX, drop = FALSE]
    cz <- condition_z(zY[v[iX]], B$sY[v[iX]], Rr[iX, -iX, drop = FALSE], RSS, zY[S])
    isS <- seq_along(zP) %in% S
    cp <- condition_z(zP, B$sP, RiS, RSS, zP[S], isS); co <- condition_z(zY, B$sY, RiS, RSS, zY[S], isS)
    ok <- is.finite(cp$z) & is.finite(co$z)
    sdY <- if (B$isE && sum(ok) >= 20) suppressWarnings(coloc:::sdY.est(co$se[ok]^2, B$maf[ok], B$N)) else 1
    ad <- abf_direct(cp$z * cp$se, cp$se, co$z * co$se / sdY, co$se / sdY)
    out[[paste0("z", X)]] <- cz$z; out[[paste0("H4", X)]] <- ad$H4
  }
  out
}

pairs <- sort(list.dirs(WK, full.names = FALSE, recursive = FALSE))
pairs <- pairs[file.exists(file.path(WK, pairs, sprintf("boot_in_%s.rds", MODE)))]
if (!is.null(ONLY)) pairs <- intersect(pairs, ONLY)
COLS <- c("draw", "valid", "kA", "kB", "seA", "seB", "d", "se_d", "p", "nmono", "zA", "H4A", "zB", "H4B")
for (k in pairs) {
  fo <- file.path(WK, k, sprintf("boot_%s.tsv", MODE))
  if (file.exists(fo)) next
  t0 <- Sys.time()
  B <- readRDS(file.path(WK, k, sprintf("boot_in_%s.rds", MODE)))
  storage.mode(B$G) <- "double"
  rf <- fread(file.path(WK, k, sprintf("res_%s.tsv", MODE)), sep = "\t", colClasses = "character")
  rv <- function(f) as.numeric(rf$value[rf$field == f])
  # identity draw = the full 503 panel: must reproduce step 2
  o <- one_draw(B, 1:503)
  chk <- c(abs(o$p - rv("p_503_aware_2nd")) / max(rv("p_503_aware_2nd"), 1e-300), abs(o$d - rv("d_503_aware_2nd")),
           abs(o$zA - rv("coloc_A_503_z")), abs(o$zB - rv("coloc_B_503_z")),
           if (is.finite(rv("coloc_A_503_H4"))) abs(o$H4A - rv("coloc_A_503_H4")) else 0,
           if (is.finite(rv("coloc_B_503_H4"))) abs(o$H4B - rv("coloc_B_503_H4")) else 0)
  if (!all(chk < 1e-6)) stop(sprintf("%s: identity draw does not reproduce step 2 (%s)", k, paste(signif(chk, 3), collapse = ",")))
  rows <- vector("list", 5000)
  for (b in 1:5000) {
    o <- one_draw(B, IDX[b, ])
    rows[[b]] <- c(b, o$valid, if (o$valid) unlist(o[COLS[-(1:2)]]) else rep(NA_real_, length(COLS) - 2))
  }
  dt <- as.data.table(do.call(rbind, rows)); setnames(dt, COLS)
  fwrite(dt, paste0(fo, ".part"), sep = "\t"); file.rename(paste0(fo, ".part"), fo)
  say("%s [%s]: 5,000 draws, %d valid; identity draw reproduces step 2 (max diff %.1e); m = %d SNPs (%.0f s)", k, MODE, sum(dt$valid == 1),
      max(chk), ncol(B$G), as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
say("DONE mode %s", MODE)
