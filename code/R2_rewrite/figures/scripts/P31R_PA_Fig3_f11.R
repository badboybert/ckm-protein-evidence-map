# F11b 2026-11-30 (USER): built from P31R_PA_Fig3_r30.R (md5 0b1a7a77) by rp0/f11b_fig_labels_2026-11-30.py; 3 edit(s), each applied once:
#   1. SIGLAB <- c(A = "Lead signal (the map's instrument)", B = "Second signal") -> SIGLAB <- c(A = "Lead signal (joint fit)", B = "Second signal")
#   2. RS <- c(finngen_chd = "FinnGen CHD", ieu_a_7 = "CARDIoGRAMplusC4D") -> RS <- c(finngen_chd = "FinnGen CAD", ieu_a_7 = "CARDIoGRAMplusC4D")
#   3. paste0("FinnGen CHD: *p* ", pf$md) -> paste0("FinnGen CAD: *p* ", pf$md)
# R30 (2026-11-30): Path A Figure 3 after the co-writer's figure review (cowriter/in/S2_DRAFTS_2026-11-29_FIGURE_REVIEW.md, md5 0df10907,
# accepted by the USER), written by rp0/assemble_pathA_r30_2026-11-30.py from P31R_PA_Fig3.R (md5 f94effae); 8 edits, each applied exactly once:
#   - item 1: key 'Lead signal (the map's instrument)' / 'Second signal'; item 2: 'Discovery (rs73045269)', 'East Asian (rs12983775)' (rsIDs from the data)
#   - item 3: the two explanatory sentences of panel b removed (legend); the two p values and 'Instruments 32 kb apart.' kept
#   - A.13 (alignment only): group labels left-aligned at one position; the counts go to the legend (each sub-panel holds both groups, so
#   -   L550 / L552, which are totals, would mislabel every strip)
#   - A.14: panel b row pitch 3.9 -> 5.5 mm; A.15 / A.2: panel letters flush top-left with no reserved margin; panel b columns from measured labels
#   - A.2 (render 2): the outer patchwork margin (1.9 mm) removed, so both letters sit at the page edge
# Paper 3.1 Path A -- Figure 3 'Second signals for the same protein' (F3, 2026-11-29), assembled by rp0/assemble_pathA_fig3_2026-11-29.py.
# a  item 10 second-signal comparison (33-pair analysis set): signal A and signal B estimates per row, 95% CI, by class; binary outcomes
#    on log-odds, eGFR on eGFR* (-ln eGFR; item 10 stores ln eGFR, so eGFR rows are negated and checked against the map's sign).
# b  submitted panel 2c VERBATIM (TGFB1-CAD conditional estimates at the two instruments), tag c -> b.
# Copied blocks (from scripts/P31R_Fig2.R, md5 879c0dd17fc787225b3f15e1f2cb27bb): header, helpers, w2, c_inv, mm, c_draw, registry.
# Run: Rscript "<archive>/code/R2_rewrite/figures/scripts/P31R_PA_Fig3_r30.R"

.this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), winslash = "/")
source(file.path(dirname(.this), "P31R_fig_common.R"))
suppressPackageStartupMessages({ library(ggtext) })

FIG <- "Figure_3"
`%||%` <- function(a, b) if (is.null(a)) b else a
EN <- "–"

# ================================================================== registry (written at the point of printing)
REG <- list(ledger = list(), literals = list())

.reg_key <- function(e) paste(e$text, e$id %||% "", paste(unlist(e$idx %||% ""), collapse = "/"), e$anchor %||% "",
                              e$axis %||% "", e$why %||% "", sep = "|")
.reg_add <- function(kind, e) {
  for (i in seq_along(REG[[kind]])) if (.reg_key(REG[[kind]][[i]]) == .reg_key(e)) {
    REG[[kind]][[i]]$count <<- REG[[kind]][[i]]$count + 1L
    return(invisible(NULL))
  }
  e$count <- 1L
  REG[[kind]][[length(REG[[kind]]) + 1]] <<- e
  invisible(NULL)
}
reg_led <- function(text, id, idx = NULL, anchor = NULL, pct = FALSE) {
  e <- list(text = text, id = id)
  if (!is.null(idx)) e$idx <- if (is.numeric(idx)) as.integer(idx) else idx
  if (!is.null(anchor)) e$anchor <- anchor
  if (pct) e$pct <- TRUE
  .reg_add("ledger", e)
  text
}
L <- function(id, idx = NULL, digits = 0, anchor = NULL) reg_led(p31r_num(p31r_ledger(id, idx), digits = digits), id, idx, anchor)
# a percentage whose ledger value is already in percent (L314: ancestry shares 77, 13, 6)
LPCT <- function(id, idx, anchor) reg_led(paste0(p31r_num(p31r_ledger(id, idx), digits = 0), "%"), id, idx, anchor, pct = TRUE)
reg_ticks <- function(labels, axis, transform, what) {
  for (t in labels) .reg_add("literals", list(text = t, why = paste0("axis_tick: ", what), axis = axis, transform = transform, anchor = "^(?:[−+-]?[0-9.,]+\\s)*{}(?:\\s[−+-]?[0-9.,]+)*$"))
  labels
}
# p values (S2-D26; M2 of the final reviews, USER 2026-11-12): the whole p string is set at the panel's 7 pt, '10' included, and its exponent at
# exactly 7 pt, raised. ggtext's plain <sup> would give 5.6 pt, below the 7-pt floor, so the exponent's span sets 7 pt. The figure gate reads a
# same-size raised span after '10' as an exponent (P31R_figgate._script) and rejects e-notation (G7f).
plain_md <- function(x) gsub("<[^>]+>", "", gsub("\\*", "", x))
fmt_p <- function(p) {
  if (p >= 0.001) { s <- formatC(signif(p, 2), format = "fg", digits = 2); return(list(md = s, txt = s)) }
  e <- floor(log10(p)); m <- p / 10^e
  if (round(m, 1) >= 10) { m <- m / 10; e <- e + 1 }
  ms <- formatC(m, format = "f", digits = 1); es <- sub("^-", "−", as.character(e))
  list(md = sprintf("%s × 10<sup><span style='font-size:7pt'>%s</span></sup>", ms, es), txt = sprintf("%s × 10%s", ms, es))
}
P <- function(id, idx = NULL) { f <- fmt_p(p31r_ledger(id, idx)); reg_led(f$txt, id, idx); f }
num <- function(id, idx = NULL) as.numeric(p31r_ledger(id, idx))
TXT <- function(...) geom_text(..., size = ANNOT, family = BASE_FONT)

# text width at the annotation size, measured on the same cairo device and font the figure is saved with (mm)
.WDEV <- NULL
wmm <- function(txt, pt = ANNOT_PT, bold = FALSE) {
  if (is.null(.WDEV)) { cairo_pdf(tempfile(fileext = ".pdf"), width = 6, height = 6); .WDEV <<- dev.cur(); plot.new() }
  cur <- dev.cur(); dev.set(.WDEV); graphics::par(ps = pt)
  w <- max(vapply(strsplit(txt, "\n", fixed = TRUE)[[1]], function(s) graphics::strwidth(s, units = "inches", family = BASE_FONT, font = if (bold) 2 else 1), 0)) * 25.4
  if (cur != .WDEV && cur > 1) dev.set(cur)
  w
}
wrap_mm <- function(txt, w_mm) {            # greedy wrap on words; returns the string with "\n"
  ws <- strsplit(txt, " ", fixed = TRUE)[[1]]; out <- character(); cur <- ""
  for (w in ws) {
    cand <- if (nzchar(cur)) paste(cur, w) else w
    if (wmm(cand) <= w_mm || !nzchar(cur)) cur <- cand else { out <- c(out, cur); cur <- w }
  }
  paste(c(out, cur), collapse = "\n")
}
nlines <- function(s) length(strsplit(s, "\n", fixed = TRUE)[[1]])
LINE_MM <- 2.95                              # one 7-pt text line at lineheight 0.95, incl. leading

W2_F    <- file.path(V3_ROOT, "R1_stage1/S1R1_R2_02_tgfb1/results.tsv")
w2   <- p31r_read(W2_F, sep = "\t", colClasses = "character")
qrow <- function(d, id) { r <- d[quantity_id == id]; if (nrow(r) != 1) stop("quantity id not found exactly once: ", id); r }
qv   <- function(d, id, col = "value") as.numeric(qrow(d, id)[[col]])

# ---------------------------------------------------------------- panel c invariants (W2: conditional ratios, aware, second-order SE, panel 503)
RS <- c(finngen_chd = "FinnGen CAD", ieu_a_7 = "CARDIoGRAMplusC4D")
cdt <- rbindlist(lapply(names(RS), function(r) rbindlist(lapply(c("rs73045269", "rs12983775"), function(v) {
  x <- qrow(w2, sprintf("S2.ratio.%s.%s.value", r, v))
  data.table(res = r, snp = v, val = as.numeric(x$value), lo = as.numeric(x$ci_lo), hi = as.numeric(x$ci_hi), se = as.numeric(x$se),
             panel = x$panel, cov = x$cov, so = x$se_order)
}))))
stopifnot(all(cdt$panel == "503", all(cdt$cov == "aware"), all(cdt$so == "2nd")),
          abs(cdt[res == "finngen_chd" & snp == "rs73045269"]$val - num("L732")) < 1e-9, abs(cdt[res == "finngen_chd" & snp == "rs12983775"]$val - num("L731")) < 1e-9,
          abs(cdt[res == "ieu_a_7" & snp == "rs73045269"]$val - num("L734")) < 1e-9, abs(cdt[res == "ieu_a_7" & snp == "rs12983775"]$val - num("L733")) < 1e-9,
          all(abs(cdt$lo - (cdt$val - 1.959964 * cdt$se)) < 1e-4), all(abs(cdt$hi - (cdt$val + 1.959964 * cdt$se)) < 1e-4),
          cdt[snp == "rs73045269", all(val > 0)], cdt[snp == "rs12983775", all(val < 0)])
stopifnot(abs(qv(w2, "S2.het.finngen_chd.p_aware_2nd") - num("L728")) < 1e-18, abs(qv(w2, "S2.het.ieu_a_7.p_aware_2nd") - num("L729")) < 1e-20,
          abs(qv(w2, "S2.ld.rs1800470_rs12983775.r2") - num("L730")) < 1e-9)
# "sensitive to the reference LD": conditional colocalization at rs12983775 falls below the 0.90 bootstrap rule in both resources (L715, L716, L924)
stopifnot(abs(qv(w2, "S2.coloc_clause.boot.rs12983775.finngen_chd.share") - num("L715")) < 1e-9, abs(qv(w2, "S2.coloc_clause.boot.rs12983775.ieu_a_7.share") - num("L716")) < 1e-9,
          num("L715") < num("L924"), num("L716") < num("L924"), num("L085", 4) > 32, num("L085", 4) < 33)
cdt[, ylab := paste0(fifelse(snp == "rs73045269", "Discovery", "East Asian"), " (", snp, ")")]

# ================================================================== panel a (Path A F3): second signals, item 10 analysis set
I10_F  <- file.path(V3_ROOT, "R1_stage1/S1R1_R2_17_item10/ITEM10_RESULTS.tsv")
TIER_F <- file.path(V3_ROOT, "v3.2/_engine_root/results/repro_phase1_hg38/_fig_results/phase4_annotation/table_s_pair_evidence_tiered.csv")
stopifnot(startsWith(unname(tools::md5sum(I10_F)), "778d74dd"))
i10 <- p31r_read(I10_F, sep = "\t", colClasses = "character")
pe  <- p31r_read(TIER_F)
s <- i10[status == "analysis set"]
for (cc in c("kA", "kB", "seA", "seB", "d")) set(s, j = cc, value = as.numeric(s[[cc]]))
s[, c("gene", "outcome") := tstrsplit(pair, "-", fixed = TRUE)]
stopifnot(!anyNA(s[, .(kA, kB, seA, seB, d)]), nrow(s) == num("L549", 1), uniqueN(s$gene) == num("L549", 2),
          sum(s$cls == "differ") == num("L550"), sum(s$cls == "inconclusive") == num("L552"), num("L551") == 0,
          all(s$cls %in% c("differ", "inconclusive")), all(abs(s$d - (s$kA - s$kB)) < 1e-6))
s[, ldsens := robust == "False"]   # L553 rule 3(ii): class not held on the 489 panel or in < 90% of draws (the sentence column tags only 3 of the 4)
s[, opp := sign(kA) != sign(kB)]
L556 <- as.numeric(unlist(p31r_ledger("L556")))
stopifnot(sum(s$ldsens) == num("L553"), sum(s[cls == "differ"]$opp) == L556[1], num("L555") == 0, !any(s$reversal == "True"),
          identical(s$opp, s$opposite == "True"))
# scale: item 10 stores eGFR on the native ln(eGFR) scale; the figures draw European eGFR as eGFR* = -ln(eGFR) (spec section 2). The map's
# mr_beta is on eGFR*: so every eGFR row is negated here, and the sign of signal A must then match the map's estimate (binary rows as stored)
s[, kid := outcome == "eGFR"]
s <- merge(s, pe[, .(gene, outcome, mr_beta)], by = c("gene", "outcome"), all.x = TRUE)
stopifnot(!anyNA(s$mr_beta))
s[, `:=`(xa = fifelse(kid, -kA, kA), xb = fifelse(kid, -kB, kB))]
stopifnot(all(s[kid == TRUE, sign(xa) == sign(mr_beta)]),   # the scale check: every eGFR row
          identical(s[kid == FALSE & sign(xa) != sign(mr_beta)]$pair, "DPEP1-AF"), s[pair == "DPEP1-AF", abs(kA / seA) < 1.959964])   # conditional at a 5-signal locus, CI includes 0
Z <- 1.959964
s[, `:=`(xa_lo = xa - Z * seA, xa_hi = xa + Z * seA, xb_lo = xb - Z * seB, xb_hi = xb + Z * seB)]
s[, lab := paste0(gene, EN, fifelse(outcome == "Stroke", "stroke", outcome), fifelse(ldsens, " †", ""))]
s[, cls_lab := factor(fifelse(cls == "differ", "Differ", "Inconclusive"), levels = c("Differ", "Inconclusive"))]
setorder(s, kid, cls_lab, -xa)
s[, row := rev(seq_len(.N)), by = .(kid, cls_lab)]
SIGLAB <- c(A = "Lead signal (joint fit)", B = "Second signal")
mk_forest <- function(d, lims, brks, axis_id, what, xt, key) {
  stopifnot(min(d$xa_lo, d$xb_lo) > lims[1], max(d$xa_hi, d$xb_hi) < lims[2])
  labs_x <- reg_ticks(p31r_lab(brks), axis_id, "linear", what)
  # discrete y: one level per pair (pair labels are unique), ordered by row inside each class; free_y drops the other class's levels
  stopifnot(!anyDuplicated(d$lab))
  lv <- d[order(cls_lab, row)]$lab
  long <- rbind(d[, .(cls_lab, lab = factor(lab, levels = lv), sig = "A", x = xa, lo = xa_lo, hi = xa_hi)],
                d[, .(cls_lab, lab = factor(lab, levels = lv), sig = "B", x = xb, lo = xb_lo, hi = xb_hi)])
  nA <- position_nudge(y = 0.17); nB <- position_nudge(y = -0.17)
  ggplot(long, aes(y = lab)) +
    geom_vline(xintercept = 0, linetype = "22", linewidth = 0.35, colour = "grey45") +
    geom_linerange(data = long[sig == "A"], aes(xmin = lo, xmax = hi, colour = sig), linewidth = 0.45, position = nA) +
    geom_linerange(data = long[sig == "B"], aes(xmin = lo, xmax = hi, colour = sig), linewidth = 0.45, position = nB) +
    geom_point(data = long[sig == "A"], aes(x = x, fill = sig), shape = 21, colour = "grey15", size = 1.5, stroke = 0.3, position = nA) +
    geom_point(data = long[sig == "B"], aes(x = x, fill = sig), shape = 21, colour = "grey15", size = 1.5, stroke = 0.3, position = nB) +
    scale_colour_manual(values = PAL_SIGNAL, labels = SIGLAB, name = NULL, guide = if (key) "legend" else "none") +
    scale_fill_manual(values = PAL_SIGNAL, labels = SIGLAB, name = NULL, guide = if (key) "legend" else "none") +
    scale_x_continuous(limits = lims, breaks = brks, labels = labs_x, expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = 0.6)) +
    facet_grid(cls_lab ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(x = xt, y = NULL) +
    theme_p31r() +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 0, vjust = 0.5, size = BODY_PT, family = BASE_FONT),
          strip.background = element_blank(), panel.spacing.y = unit(1.5, "mm"), legend.position = "top",
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -2, 0),
          plot.margin = margin(1, 4, 1, 1))
}
pa1 <- mk_forest(s[kid == FALSE], c(-1.25, 0.85), c(-1, -0.5, 0, 0.5), "3a_x_logodds", "panel a x (binary outcomes), log-odds per SD of protein",
                 "Log-odds per SD of protein", key = TRUE)
pa2 <- mk_forest(s[kid == TRUE], c(-0.024, 0.016), c(-0.02, -0.01, 0, 0.01), "3a_x_egfr", "panel a x (eGFR*), -ln eGFR per SD of protein",
                 "eGFR* (−natural-log eGFR) per SD of protein", key = FALSE)
NA1 <- nrow(s[kid == FALSE]); NA2 <- nrow(s[kid == TRUE])
stopifnot(NA1 + NA2 == num("L549", 1))


LH <- 0.85                                                         # line height of the in-panel text (multiple of the font size)
LINE_MM <- 2.52                                                    # measured pitch of one 7-pt line at LH (R: LH x 1.2 x 7 pt)
mm_base <- function(h) ggplot() +
  coord_cartesian(xlim = c(0, 170), ylim = c(0, h), expand = FALSE, clip = "off") +
  theme_void(base_family = BASE_FONT) +
  theme(plot.margin = margin(0, 0, 0, 0), plot.tag.position = c(0, 1), plot.tag.location = "panel",
        plot.tag = element_text(size = TAG_PT, face = "bold", family = BASE_FONT, hjust = 0, vjust = 1))
TXT0 <- function(d, hj = 0, vj = 0.5, col = "black", fontface = "plain", size = ANNOT) geom_text(data = d, aes(x = x, y = y, label = txt), inherit.aes = FALSE,
  hjust = hj, vjust = vj, size = size, family = BASE_FONT, colour = col, fontface = fontface, lineheight = LH)
RTX <- function(d, hj = 0, vj = 0.5, col = "black") geom_richtext(data = d, aes(x = x, y = y, label = txt), inherit.aes = FALSE, hjust = hj, vjust = vj,
  size = ANNOT, family = BASE_FONT, colour = col, fill = NA, label.colour = NA, label.padding = unit(0, "pt"), label.margin = unit(0, "pt"), lineheight = LH)
AXT <- BODY_PT / ggplot2::.pt              # axis tick labels: 9 pt (locked house rule)
SEG <- function(d, lw = 0.35, col = "black", lt = "solid") geom_segment(data = d, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE, linewidth = lw, colour = col, linetype = lt)

# ================================================================== panel c: TGFB1-CAD, estimates at the two instruments
CX <- list(lab = 0.5); CX$sig <- CX$lab + max(vapply(unname(RS[c("finngen_chd", "ieu_a_7")]), wmm, 0)) + 3   # R30: columns from the measured labels
CX$f0 <- CX$sig + max(vapply(cdt$ylab, wmm, 0)) + 2; CX$fw <- 32; CX$v <- CX$f0 + 35; CX$t <- CX$v + 12
XLC <- c(-0.6, 0.6); XC2MM <- function(v) CX$f0 + (v - XLC[1]) / diff(XLC) * CX$fw
stopifnot(min(cdt$lo) > XLC[1], max(cdt$hi) < XLC[2])
ROWH_C <- 5.5; AXC_H <- 6.0
cdt[, ord := match(paste(res, snp), paste(rep(names(RS), each = 2), rep(c("rs73045269", "rs12983775"), 2)))]
setorder(cdt, ord)
HC_HDR <- 3.4
pf <- P("L728"); pc2 <- P("L729")
# each p value ends its line: the exponent is a separate raised 7-pt span only while no 7-pt text follows it on the line (the PDF writer merges
# same-size neighbours into one span, which the gate then cannot read as an exponent)
TB <- c("Difference between instruments:",
        paste0("FinnGen CAD: *p* ", pf$md),
        paste0("CARDIoGRAMplusC4D: *p* ", pc2$md),
        paste0("Instruments ", L("L085", 4, anchor = "{} kb"), " kb apart."))
TB_PLAIN <- plain_md(TB)
# a line's width: 7 pt for the text, plus the 9-pt '10' of each power of ten it carries
PV_TXT <- c(pf$txt, pc2$txt)
w_tb <- function(i) wmm(TB_PLAIN[i]) + sum(vapply(PV_TXT[vapply(PV_TXT, grepl, TRUE, x = TB_PLAIN[i], fixed = TRUE)], function(n) wmm("10", 9) - wmm("10"), 0))
stopifnot(all(vapply(seq_along(TB), w_tb, 0) <= 169 - CX$t))
NTB <- length(TB)
TB_D <- c(3.0, 3.5, 3.0, rep(LINE_MM, NTB - 4))             # centre-to-centre pitch of the lines (mm): the two 9-pt p lines need more than a 7-pt line
TB_Y0 <- 1.7                                                # first line centre below the panel top
Hc <- max(AXC_H + 4 * ROWH_C + HC_HDR, TB_Y0 + sum(TB_D) + LINE_MM / 2 + 0.3)
cy <- function(i) Hc - HC_HDR - ROWH_C * (i - 0.5)
cdt[, y := cy(ord)]
cax <- AXC_H - 0.6
XCB <- c(-0.5, 0, 0.5)
XCB_LAB <- reg_ticks(p31r_lab(XCB), "2c_x_logodds", "linear", "panel c x, log-odds per SD of protein")
cd_pts <- cdt[, .(x = XC2MM(val), y = y, snp = snp)]
cd_seg <- cdt[, .(x = XC2MM(lo), xend = XC2MM(hi), y = y, yend = y, snp = snp)]
c_ax <- data.table(x = XC2MM(XCB[1]), xend = XC2MM(XCB[3]), y = cax, yend = cax)
c_tk <- data.table(x = XC2MM(XCB), xend = XC2MM(XCB), y = cax, yend = cax - 0.9)
c_zero <- data.table(x = XC2MM(0), xend = XC2MM(0), y = cax, yend = Hc - HC_HDR)
sigcol <- c(rs73045269 = PAL_SIGNAL[["A"]], rs12983775 = PAL_SIGNAL[["B"]])
cval <- data.table(x = CX$v + 8, y = cdt$y, txt = vapply(seq_len(nrow(cdt)), function(i)
  L(c(finngen_chd_rs73045269 = "L732", finngen_chd_rs12983775 = "L731", ieu_a_7_rs73045269 = "L734", ieu_a_7_rs12983775 = "L733")[[paste0(cdt$res[i], "_", cdt$snp[i])]], digits = 3), ""))
c_res <- data.table(x = CX$lab, y = c(mean(cdt[res == "finngen_chd"]$y), mean(cdt[res == "ieu_a_7"]$y)), txt = unname(RS[c("finngen_chd", "ieu_a_7")]))
stopifnot(max(vapply(cdt$ylab, wmm, 0)) <= CX$f0 - CX$sig - 1)   # the instrument labels end before the forest
c_sig <- data.table(x = CX$sig, y = cdt$y, txt = cdt$ylab)
tb_df <- data.table(x = CX$t, y = Hc - TB_Y0 - c(0, cumsum(TB_D)), txt = TB)
stopifnot(min(tb_df$y) - LINE_MM / 2 > 0.2)
c_hdr <- data.table(x = CX$f0 - 0.5, y = Hc - 0.5, txt = "Log-odds per SD of protein (95% CI)")
pcpl <- mm_base(Hc) +
  SEG(c_zero, 0.35, "grey45", "22") + SEG(c_ax, 0.35) + SEG(c_tk, 0.35) +
  geom_segment(data = cd_seg, aes(x = x, xend = xend, y = y, yend = yend, colour = snp), inherit.aes = FALSE, linewidth = 0.55) +
  geom_point(data = cd_pts, aes(x = x, y = y, fill = snp), inherit.aes = FALSE, shape = 21, colour = "grey15", size = 2.3, stroke = 0.4) +
  scale_colour_manual(values = sigcol, guide = "none") + scale_fill_manual(values = sigcol, guide = "none") +
  TXT0(data.table(x = XC2MM(XCB), y = cax - 2.6, txt = XCB_LAB), hj = 0.5, size = AXT) +
  TXT0(c_res, vj = 0.5) + TXT0(c_sig) + TXT0(cval, hj = 1) +
  TXT0(data.table(x = CX$sig, y = Hc - 0.5, txt = "Instruments"), vj = 1, fontface = "italic") +
  TXT0(c_hdr, hj = 0, vj = 1, fontface = "italic") +
  RTX(tb_df, vj = 0.5) +
  labs(tag = "b")


# ================================================================== compose + save (Path A F3)
HA_ROW <- 3.6                                   # mm per pair row in panel a (two estimates per row)
HA <- (NA1 + NA2) * HA_ROW + 2 * 13 + 8          # rows + two x-axes with titles + the signal key
H <- HA + Hc
message(sprintf("panel heights: a %.1f  b %.1f  total %.1f mm", HA, Hc, H))
stopifnot(H <= FIG_HMAX_MM)
fig <- (pa1 + labs(tag = "a")) / pa2 / (wrap_elements(full = pcpl) + theme(plot.margin = margin(0, 0, 0, 0))) +
  plot_layout(heights = unit(c(NA1 + 2.5, NA2 + 1.5, Hc), c("null", "null", "mm"))) +
  plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0))) &   # R30 (A.2): no outer margin, so the letters sit at the page edge
  theme(plot.tag.position = c(0, 1), plot.tag.location = "plot",
        plot.tag = element_text(size = TAG_PT, face = "bold", family = BASE_FONT, hjust = 0, vjust = 1,
                                margin = margin(0.3, 0, 0, -0.4, "mm")))   # R30 render 3: render 2 put a at (0.4, 0.0) mm
p31r_save(fig, FIG, w_mm = FIG_W_MM, h_mm = H)
dfd <- file.path(P31R_FIGS, "data", "Figure_3_pathA"); dir.create(dfd, showWarnings = FALSE, recursive = TRUE)
fwrite(s[, .(pair, gene, outcome, cls, ldsens, kid, kA, seA, kB, seB, d, xa, xa_lo, xa_hi, xb, xb_lo, xb_hi, opp, mr_beta)], file.path(dfd, "fig3a_plotted.tsv"), sep = "\t")
fwrite(cdt[, .(res, snp, val, lo, hi, se)], file.path(dfd, "fig3b_plotted.tsv"), sep = "\t")


# ================================================================== registry (written from the same calls that printed the numbers)
.norm <- function(t) gsub(" ", "", gsub("−", "-", t))
alltx <- c(vapply(REG$ledger, function(e) .norm(e$text), ""), vapply(REG$literals, function(e) .norm(e$text), ""))
for (kind in c("ledger", "literals")) for (e in REG[[kind]]) {
  if (sum(alltx == .norm(e$text)) > 1 && is.null(e$anchor)) stop("registry: shared text '", e$text, "' (", e$id %||% e$axis, ") has no anchor")
  stopifnot(is.integer(e$count), e$count >= 1L)
}
out <- list(panels = c("a", "b"), ledger = REG$ledger, derived = list(), literals = REG$literals)
regd <- file.path(P31R_FIGS, "registry"); dir.create(regd, showWarnings = FALSE)
writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(regd, paste0(FIG, ".json")), useBytes = TRUE)
message("registry written: ", length(out$ledger), " ledger, ", length(out$literals), " literal entries")
if (!is.null(.WDEV)) try(dev.off(.WDEV), silent = TRUE)
