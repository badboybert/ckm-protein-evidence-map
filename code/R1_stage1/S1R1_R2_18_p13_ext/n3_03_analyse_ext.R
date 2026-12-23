# i10_02_analyse.R -- item 10 run, step 2 of 4, governed by the FROZEN pre-declaration (md5 asserted below).
# Per pair, full reference panels (503 primary, 489 beside): section 4 steps 3-5 (collinearity, weak instrument, protein-side LD check;
# protein data only), then the protein and outcome s (section 4 step 5, section 5 step 3), then for pairs that reach it: the contrast
# (section 6, ratio_diff), the comparator (profile_Q with the profile interval) and the colocalization clause (section 9, Rule 3(iv)).
# The outcome effect estimates (work/<pair>/outcome.tsv) are read only after section 4 is finished for the pair.
# Engines: gls_q.R sourced; from S5_common.R ONLY ratio_diff, condition_z, coloc_pair, abf_direct, P1, P2, P12, COLLIN are evaluated.
# Writes work/<pair>/res_<mode>.tsv (field, value), trace_<mode>.tsv and boot_in_<mode>.rds. Resumable: a pair with res_<mode>.tsv is skipped.
# Usage: Rscript i10_02_analyse.R [--mode=main|altA] [--only=GENE-OUTCOME,...]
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
suppressPackageStartupMessages({ library(data.table); library(jsonlite); library(susieR); library(coloc) })
V3 <- .P31R_V3
OD <- file.path(V3, "R1_stage1/S1R1_R2_18_p13_ext"); WK <- file.path(OD, Sys.getenv("P13TREE")); stopifnot(Sys.getenv("P13TREE") %in% c("work_n3", "work_n3pz"))   # work_n3pz: the amendment-section-3 sensitivity tree (z from p)
FROZEN <- file.path(V3, "R2_rewrite/review_R2/P31R_R2_ITEM10_SECOND_SIGNAL_PRESPEC.md")
GLS <- file.path(V3, "R1_stage1/S1R1_R2_00_resources/gls_q.R")
S5 <- file.path(V3, "R1_stage1/S1R1_R2_05_dpep1/S5_common.R")
say <- function(...) {
  line <- sprintf("%s [02_analyse] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...))
  cat(line, "\n", sep = ""); cat(line, "\n", sep = "", file = file.path(OD, "n3_run.log"), append = TRUE)
}
stopifnot(unname(tools::md5sum(FROZEN)) == "d363f7a16738d248b13ba983a3f77623")
AMEND1 <- file.path(V3, "R2_rewrite/review_R2/P31R_R2_ITEM10_PRESPEC_AMEND1.md")
stopifnot(unname(tools::md5sum(AMEND1)) == "8ae0b21edfc541faa61ea8f97e2db6a8",
          strsplit(readLines(paste0(AMEND1, "5"), warn = FALSE)[1], " ")[[1]][1] == "8ae0b21edfc541faa61ea8f97e2db6a8")
stopifnot(unname(tools::md5sum(GLS)) == "b7390fdf5b6f2f9c1d30c298d6afdafc", unname(tools::md5sum(S5)) == "1835b57e33b7b8c928c3418dd6977494")
source(GLS)
NEED <- c("ratio_diff", "condition_z", "coloc_pair", "abf_direct", "P1", "P2", "P12", "COLLIN")
got <- character(0)
for (e in parse(S5, keep.source = FALSE)) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% NEED) {
    eval(e, globalenv()); got <- c(got, as.character(e[[2]]))
  }
}
stopifnot(length(got) == length(NEED), setequal(got, NEED), P1 == 1e-4, P2 == 1e-4, P12 == 1e-5, COLLIN == 0.9)
args <- commandArgs(trailingOnly = TRUE)
MODE <- sub("^--mode=", "", c(grep("^--mode=", args, value = TRUE), "--mode=main")[1])
stopifnot(MODE %in% c("main", "altA"))
ONLY <- grep("^--only=", args, value = TRUE); ONLY <- if (length(ONLY)) strsplit(sub("^--only=", "", ONLY), ",")[[1]] else NULL
# section 4 step 5 rule: "z" = AMEND1 A1 (USER decision, the run's rule); "literal" (frozen beta ratio) and "sign" are kept only to
# reproduce the protein-only dry run that AMEND1 quotes (--sec4-only)
LDCHECK <- sub("^--ldcheck=", "", c(grep("^--ldcheck=", args, value = TRUE), "--ldcheck=z")[1])
stopifnot(LDCHECK %in% c("literal", "z", "sign"))
SEC4ONLY <- "--sec4-only" %in% args       # protein-only dry run: stops after section 4, reads no outcome value, computes no s
stopifnot(LDCHECK == "z" || SEC4ONLY)     # the frozen and sign-only rules run only in the dry run
say("start mode %s (ldcheck %s%s); frozen md5 d363f7a1 ok; AMEND1 8ae0b21e ok; gls_q.R b7390fdf sourced; S5_common.R 1835b57e: evaluated only %s; script md5 %s",
    MODE, LDCHECK, if (SEC4ONLY) ", section 4 only" else "", paste(got, collapse = ", "), unname(tools::md5sum(file.path(OD, "n3_03_analyse_ext.R"))))

SEEN <- c("TGFB1-CAD", "ARG1-T2D", "CELSR2-CAD", "IL6R-CAD", "ABO-T2D", "GALNT3-T2D", "SPON1-AF", "FGF5-eGFR")   # section 5; re-derived in step 4
MDD_K <- 2.80
num <- function(x) if (is.null(x) || length(x) == 0 || is.na(x)) "NA" else formatC(x, digits = 10, format = "g")

# multiple r^2 of each variant on the others (pseudo-inverse, so exact collinearity gives 1, never an error)
mr2 <- function(R) {
  k <- nrow(R); if (k < 2) return(rep(0, k))
  vapply(seq_len(k), function(j) {
    r <- R[j, -j, drop = FALSE]; S <- R[-j, -j, drop = FALSE]
    e <- eigen(S, symmetric = TRUE); kp <- e$values > 1e-10 * max(e$values)
    Si <- e$vectors[, kp, drop = FALSE] %*% (t(e$vectors[, kp, drop = FALSE]) / e$values[kp])
    as.numeric(r %*% Si %*% t(r))
  }, numeric(1))
}
# Q(theta) rebuilt with the gls_q.R formula, for the profile interval (section 6)
Qwrap <- function(th, bY, VY, bP, VP, cov, se_order) {
  k <- length(bY)
  if (cov == "ign") { VY <- diag(diag(VY), nrow = k); VP <- diag(diag(VP), nrow = k) }
  if (se_order == "1st") VP <- VP * 0
  e <- bY - th * bP; V <- VY + th^2 * VP; as.numeric(t(e) %*% solve(V, e))
}
profile_ci <- function(pq, bY, VY, bP, VP, cov, se_order, bounds = c(-10, 10)) {
  qmin <- Qwrap(pq$theta, bY, VY, bP, VP, cov, se_order)
  stopifnot(abs(qmin - pq$Q) < 1e-8)
  f <- function(th) Qwrap(th, bY, VY, bP, VP, cov, se_order) - pq$Q - 3.84
  # the minimum is added to the grid, so an interval narrower than one grid step still has a point inside it (fix of 2026-11-26:
  # the independent verifier found the interval empty at ADAM15-eGFR and DNER-eGFR; RUN_NOTES reading 14)
  grid <- sort(unique(c(seq(bounds[1], bounds[2], length.out = 4001), pq$theta)))
  fv <- vapply(grid, f, numeric(1))
  inside <- fv <= 0
  ch <- which(diff(inside) != 0)
  roots <- vapply(ch, function(i) uniroot(f, c(grid[i], grid[i + 1]), tol = 1e-10)$root, numeric(1))
  lo <- if (inside[1]) NA_real_ else min(roots); hi <- if (inside[length(inside)]) NA_real_ else max(roots)
  list(lo = lo, hi = hi, lo_open = inside[1], hi_open = inside[length(inside)], contiguous = length(ch) <= 2, qcheck = abs(qmin - pq$Q))
}

pairs <- sort(list.dirs(WK, full.names = FALSE, recursive = FALSE))
pairs <- pairs[!grepl("\\.part$", pairs) & file.exists(file.path(WK, pairs, "meta.json"))]
if (!is.null(ONLY)) pairs <- intersect(pairs, ONLY)
say("pairs with prepared data: %d", length(pairs))

for (k in pairs) {
  D <- file.path(WK, k)
  fres <- file.path(D, if (SEC4ONLY) sprintf("sec4_%s_%s.tsv", MODE, LDCHECK) else sprintf("res_%s.tsv", MODE))
  if (file.exists(fres)) next
  t0 <- Sys.time()
  meta <- fromJSON(file.path(D, "meta.json"))
  sn <- fread(file.path(D, "snps.tsv"), sep = "\t", colClasses = list(character = c("rsid", "a1", "a2")))
  sg <- fread(file.path(D, "signals.tsv"), sep = "\t", colClasses = list(character = c("variant_id", "rsid_st16", "resolved_rsid", "status")))
  M <- nrow(sn)
  rdG <- function(f, n) { x <- readBin(f, "integer", n = n * M + 1L, size = 1L, signed = TRUE); stopifnot(length(x) == n * M); matrix(as.numeric(x), nrow = n) }
  G <- list(`503` = rdG(file.path(D, "g503.i8"), 503L), `489` = rdG(file.path(D, "g489.i8"), 489L))
  stopifnot(max(abs(colMeans(G[["503"]]) / 2 - sn$f503_a1)) < 1e-5, max(abs(colMeans(G[["489"]]) / 2 - sn$f489_a1)) < 1e-5)
  res <- list(pair = k, mode = MODE, gene = meta$gene, outcome = meta$outcome, oid = meta$oid, set_size = meta$set_size,
              join_frac = meta$join_frac, join_ok = meta$join_ok, n_candidates = nrow(sg))
  tr <- list()
  trace <- function(step, action, rk, detail) tr[[length(tr) + 1L]] <<- data.table(step = step, action = action, rank = rk, detail = detail)
  for (i in seq_len(nrow(sg))) trace("4.2", if (is.na(sg$resolved_rsid[i]) || sg$resolved_rsid[i] == "NA") "dropped" else "resolved", sg$rank[i], sg$status[i])
  if (!meta$join_ok) {
    res$status <- "join failed"
  } else {
    rs <- sg[!is.na(resolved_rsid) & resolved_rsid != "NA"]
    setorder(rs, rank)
    rs[, row := match(resolved_rsid, sn$rsid)]
    stopifnot(!anyNA(rs$row), !anyDuplicated(rs$row))
    A <- if (MODE == "altA") rs$rank[1] else { h <- rs[holds_instrument == 1]$rank; if (length(h)) min(h) else NA_integer_ }
    res$A_rank0 <- A
    ret <- rs$rank
    Rk <- function(pn, rk) { j <- rs$row[match(rk, rs$rank)]; cor(G[[pn]][, j, drop = FALSE]) }
    # ---- section 4 step 3: collinearity
    repeat {
      if (length(ret) < 2) break
      m5 <- mr2(Rk("503", ret)); m4 <- mr2(Rk("489", ret))
      inv <- ret[m5 > COLLIN | m4 > COLLIN]
      if (!length(inv)) break
      cand <- setdiff(inv, A)
      edge <- !length(cand)
      if (edge) cand <- setdiff(ret, A)
      drop <- max(cand)
      trace("4.3", "dropped", drop, sprintf("multiple r2 > 0.9 (503 %s; 489 %s)%s", paste(sprintf("%.3f", m5), collapse = ","),
                                            paste(sprintf("%.3f", m4), collapse = ","), if (edge) "; only A involved: lowest-ranked other dropped" else ""))
      ret <- setdiff(ret, drop)
    }
    # ---- section 4 steps 4-5: weak instrument, protein-side LD check (protein data only)
    status <- "ok"
    Fj <- list(`503` = numeric(0), `489` = numeric(0)); ratio <- Fj
    repeat {
      if (!length(ret)) break
      j <- rs$row[match(ret, rs$rank)]
      Fj <- list(); ratio <- list(); jpb <- list()
      for (pn in c("503", "489")) {
        jp <- joint_effects(sn$bP[j], sn$sP[j], Rk(pn, ret))
        Fj[[pn]] <- jp$b^2 / diag(jp$V); jpb[[pn]] <- jp$b
        ii <- match(ret, rs$rank)
        ratio[[pn]] <- if (LDCHECK == "literal") jp$b / rs$beta_cond_a1[ii] else
          (jp$b / sqrt(diag(jp$V))) / (rs$beta_cond_a1[ii] / rs$se_cond[ii])   # z scale ("z"; "sign" uses only its sign)
      }
      weak <- ret[(Fj[["503"]] < 10 | Fj[["489"]] < 10) & !(ret %in% A)]
      if (length(weak)) {
        d <- max(weak); i <- match(d, ret)
        trace("4.4", "dropped", d, sprintf("joint protein F 503 %.2f, 489 %.2f", Fj[["503"]][i], Fj[["489"]][i])); ret <- setdiff(ret, d); next
      }
      if (!is.na(A) && A %in% ret) {
        i <- match(A, ret)
        if (Fj[["503"]][i] < 10 || Fj[["489"]][i] < 10) { status <- "not testable (signal A weak)"
          trace("4.4", "A weak", A, sprintf("joint protein F 503 %.2f, 489 %.2f", Fj[["503"]][i], Fj[["489"]][i])); break }
      }
      bad <- function(r) if (LDCHECK == "sign") !(is.finite(r) & r > 0) else !(is.finite(r) & r >= 0.67 & r <= 1.5)
      fail <- ret[(bad(ratio[["503"]]) | bad(ratio[["489"]])) & !(ret %in% A)]
      if (length(fail)) {
        d <- max(fail); i <- match(d, ret)
        trace("4.5", "dropped", d, sprintf("joint/ST16 ratio 503 %.3f, 489 %.3f", ratio[["503"]][i], ratio[["489"]][i])); ret <- setdiff(ret, d); next
      }
      if (!is.na(A) && A %in% ret) {
        i <- match(A, ret)
        if (bad(ratio[["503"]][i]) || bad(ratio[["489"]][i])) { status <- "not testable (protein LD mismatch)"
          trace("4.5", "A mismatch", A, sprintf("joint/ST16 ratio 503 %.3f, 489 %.3f", ratio[["503"]][i], ratio[["489"]][i])); break }
      }
      break
    }
    res$retained_ranks <- paste(ret, collapse = ",")
    res$retained_rsids <- paste(rs$resolved_rsid[match(ret, rs$rank)], collapse = ",")
    res$n_retained <- length(ret)
    res$A_exists <- !is.na(A) && A %in% ret
    res$status4 <- status
    res$ldcheck <- LDCHECK
    for (pn in c("503", "489")) {
      res[[paste0("protein_F_", pn)]] <- paste(sprintf("%.3f", Fj[[pn]]), collapse = ",")
      res[[paste0("protein_ratio_", pn)]] <- paste(sprintf("%.4f", ratio[[pn]]), collapse = ",")
    }
    if (!SEC4ONLY) {
    # ---- the set for s and colocalization: section 3 set plus the retained index variants
    setj <- sort(unique(c(which(sn$in_set == 1), rs$row[match(ret, rs$rank)])))
    vpos <- match(rs$row[match(ret, rs$rank)], setj)
    res$set_final <- length(setj)
    # ---- protein s (printed), both panels
    LD <- list(); keepj <- list()
    for (pn in c("503", "489")) {
      Gp <- G[[pn]][, setj, drop = FALSE]
      ok <- apply(Gp, 2, sd) > 0
      if (!all(ok[vpos])) stop(sprintf("%s: a retained variant is monomorphic in the %s panel", k, pn))
      R <- cor(Gp[, ok, drop = FALSE])
      stopifnot(all(is.finite(R)), isSymmetric(R, tol = 1e-10))
      attr(R, "eigen") <- eigen(R, symmetric = TRUE)
      LD[[pn]] <- R; keepj[[pn]] <- which(ok)
      res[[paste0("set_monomorphic_", pn)]] <- sum(!ok)
      zp <- (sn$bP / sn$sP)[setj][ok]
      res[[paste0("s_protein_", pn)]] <- estimate_s_rss(zp, R, meta$protein_n)
    }
    # ---- outcome estimates are read from here on (section 4 is finished for this pair)
    oy <- fread(file.path(D, "outcome.tsv"), sep = "\t", colClasses = list(character = "rsid"))
    stopifnot(identical(oy$rsid, sn$rsid))
    bY <- oy$bY; sY <- oy$sY
    for (pn in c("503", "489")) {
      zy <- (bY / sY)[setj][keepj[[pn]]]
      res[[paste0("s_outcome_", pn)]] <- estimate_s_rss(zy, LD[[pn]], meta$outcome_n)
    }
    res$s_proxy <- max(res$s_outcome_503, res$s_outcome_489)
    res$extended_mhc <- meta$chr == "6" && meta$inst37 >= 25e6 && meta$inst37 <= 34e6
    res$seen <- k %in% SEEN
    reach <- status == "ok" && length(ret) >= 2 && res$A_exists && (res$s_proxy < 0.10 || res$extended_mhc || res$seen || MODE == "altA")
    res$estimated <- reach
    if (reach) {
      B <- ret[ret != A][1]
      iA <- match(A, ret); iB <- match(B, ret)
      res$A_rank <- A; res$B_rank <- B
      res$A_rsid <- rs$resolved_rsid[match(A, rs$rank)]; res$B_rsid <- rs$resolved_rsid[match(B, rs$rank)]
      jr <- rs$row[match(ret, rs$rank)]
      boot_full <- list()
      for (pn in c("503", "489")) {
        Rr <- Rk(pn, ret)
        jp <- joint_effects(sn$bP[jr], sn$sP[jr], Rr); jm <- joint_effects(bY[jr], sY[jr], Rr)
        sub <- c(iA, iB)
        jpS <- list(b = jp$b[sub], V = jp$V[sub, sub]); jmS <- list(b = jm$b[sub], V = jm$V[sub, sub])
        for (cv in list(c("aware", "2nd"), c("ign", "2nd"), c("aware", "1st"))) {
          rd <- ratio_diff(jpS, jmS, cv[1], cv[2]); tag <- sprintf("%s_%s_%s", pn, cv[1], cv[2])
          for (f in c("kA", "kB", "seA", "seB", "d", "se_d", "z", "p", "PA", "PB", "MA", "MB")) res[[paste0(f, "_", tag)]] <- rd[[f]]
          res[[paste0("MDD_", tag)]] <- MDD_K * rd$se_d
        }
        for (cv in list(c("aware", "2nd"), c("ign", "1st"))) {
          pq <- profile_Q(jm$b, jm$V, jp$b, jp$V, cov = cv[1], se_order = cv[2])
          ci <- profile_ci(pq, jm$b, jm$V, jp$b, jp$V, cv[1], cv[2])
          tag <- sprintf("Q_%s_%s_%s", pn, cv[1], cv[2])
          res[[paste0(tag, "_theta")]] <- if (pq$at_bound) NA else pq$theta
          res[[paste0(tag, "_at_bound")]] <- pq$at_bound
          res[[paste0(tag, "_Q")]] <- pq$Q; res[[paste0(tag, "_df")]] <- pq$df; res[[paste0(tag, "_p")]] <- pq$p_upper
          res[[paste0(tag, "_ci_lo")]] <- ci$lo; res[[paste0(tag, "_ci_hi")]] <- ci$hi
          res[[paste0(tag, "_ci_open")]] <- paste0(if (ci$lo_open) "lo" else "", if (ci$hi_open) "hi" else "")
          res[[paste0(tag, "_ci_contiguous")]] <- ci$contiguous
        }
        # ---- colocalization clause at A and at B (Rule 3(iv)), conditioned on the other retained signals
        kk <- keepj[[pn]]; Rset <- LD[[pn]]; ids <- sn$rsid[setj][kk]
        vp <- match(vpos, kk)
        zPs <- (sn$bP / sn$sP)[setj][kk]; sPs <- sn$sP[setj][kk]; zYs <- (bY / sY)[setj][kk]; sYs <- sY[setj][kk]
        mafs <- sn$maf503[setj][kk]
        isE <- meta$outcome == "eGFR"
        for (X in c("A", "B")) {
          iX <- if (X == "A") iA else iB
          S <- vp[-iX]; x <- vp[iX]
          RiS <- Rset[, S, drop = FALSE]; RSS <- Rset[S, S, drop = FALSE]
          cz <- condition_z(zYs[x], sYs[x], Rset[x, S, drop = FALSE], RSS, zYs[S])
          zj <- jm$b[iX] / sqrt(jm$V[iX, iX])
          stopifnot(abs(cz$z - zj) < 1e-6 * max(1, abs(zj)))
          isS <- seq_along(ids) %in% S
          cp <- condition_z(zPs, sPs, RiS, RSS, zPs[S], isS); co <- condition_z(zYs, sYs, RiS, RSS, zYs[S], isS)
          cl <- coloc_pair(cp$z * cp$se, cp$se, co$z * co$se, co$se, ids, ds2_extra = if (isE) list(N = meta$outcome_n, MAF = mafs) else NULL)
          okc <- is.finite(cp$z) & is.finite(co$z)
          sdY <- if (isE && sum(okc) >= 20) suppressWarnings(coloc:::sdY.est(co$se[okc]^2, mafs[okc], meta$outcome_n)) else 1
          ad <- abf_direct(cp$z * cp$se, cp$se, co$z * co$se / sdY, co$se / sdY)
          if (!is.na(cl$H4)) stopifnot(abs(ad$H4 - cl$H4) < 1e-6)
          tag <- sprintf("coloc_%s_%s", X, pn)
          res[[paste0(tag, "_z")]] <- cz$z; res[[paste0(tag, "_H4")]] <- cl$H4; res[[paste0(tag, "_H3")]] <- cl$H3
          res[[paste0(tag, "_nsnp")]] <- cl$nsnp; res[[paste0(tag, "_ncollinear")]] <- cp$n_collinear; res[[paste0(tag, "_lead")]] <- cl$lead
          res[[paste0(tag, "_sdY")]] <- sdY
          res[[paste0(tag, "_fires")]] <- abs(cz$z) >= 1.96 && !is.na(cl$H4) && cl$H4 < 0.80
        }
      }
      # bootstrap input: 503 dosages of the set (people x SNP), the retained positions, and the summary statistics
      saveRDS(list(pair = k, mode = MODE, G = G[["503"]][, setj, drop = FALSE], vpos = vpos, iA = iA, iB = iB, bP = sn$bP[setj], sP = sn$sP[setj],
                   bY = bY[setj], sY = sY[setj], maf = sn$maf503[setj], isE = meta$outcome == "eGFR", N = meta$outcome_n, ids = sn$rsid[setj]),
              file.path(D, sprintf("boot_in_%s.rds", MODE)))
    }
    }   # end if (!SEC4ONLY)
  }
  fwrite(rbindlist(tr), file.path(D, if (SEC4ONLY) sprintf("trace_sec4_%s_%s.tsv", MODE, LDCHECK) else sprintf("trace_%s.tsv", MODE)), sep = "\t")
  out <- data.table(field = names(res), value = vapply(res, function(v) if (is.logical(v)) as.character(v) else if (is.numeric(v)) num(v) else as.character(v), ""))
  fwrite(out, paste0(fres, ".part"), sep = "\t"); file.rename(paste0(fres, ".part"), fres)
  say("%s [%s]: %s; retained %s of %d; A %s; s_proxy %s; %s (%.0f s)", k, MODE, if (is.null(res$status4)) res$status else res$status4,
      if (is.null(res$n_retained)) "NA" else res$n_retained, nrow(sg), if (is.null(res$A_exists)) "NA" else res$A_exists,
      if (is.null(res$s_proxy)) "NA" else sprintf("%.4f", res$s_proxy), if (isTRUE(res$estimated)) "estimated" else "not estimated",
      as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
say("DONE mode %s", MODE)
