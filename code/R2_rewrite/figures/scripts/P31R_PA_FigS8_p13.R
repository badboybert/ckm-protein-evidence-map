# Paper 3.1 Path A -- supplemental unit FigureS8: coverage of the 81 map pairs by the seven checks (Path A F2 R29 panel b, moved out of
# Figure 2 by addendum section B, USER 30 Nov), assembled by rp0/assemble_pathA_f7_supp_2026-11-30.py from VERBATIM blocks of
# scripts/P31R_PA_Fig2.R (md5 caf79f91ac4e49ea14e2c3b06d4e70f6): header, a_reads, grid. Panel a's reads are kept for the grid's cross-checks only (nothing of panel a is drawn).
# Edits (each once): review items 1 (group 'Second signal', column 'Same protein'), 2 (key 'Examined before the comparison was defined'),
# 4 ('Second outcome data set'); no panel letter; the grid's key lines placed under the grid without the 'Panel b' heading.
# Run: Rscript "<archive>/code/R2_rewrite/review_R2/reposition_2026-11-22/pathA_fig_2026-11-29/figures/scripts/P31R_PA_FigS8.R"

.this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), winslash = "/")
source(file.path(dirname(.this), "P31R_fig_common.R"))
source(file.path(dirname(.this), "..", "af3", "P31R_af3_common.R"))
suppressPackageStartupMessages({ library(ggtext); library(grid) })
af3_begin("FigureS8")
EN <- "\u2013"
num <- function(id, idx = NULL) as.numeric(p31r_ledger(id, idx))
TIERS <- "v3.2/_engine_root/results/repro_phase1_hg38/_fig_results/phase4_annotation/table_s_pair_evidence_tiered.csv"
COV   <- "R1_stage1/S1R1_R2_18_p13_ext/P13_COVERAGE_81.tsv"
BRIDGE <- "V4_local/source_data/l3_metabolite/bridge_screen_results.csv"

ph <- af3_read("R2_rewrite/posthoc/P31R_posthoc_results.tsv", "a", sep = "\t")
pe <- af3_read(TIERS, "a")
stopifnot(nrow(pe) == num("L010"), !anyDuplicated(pe[, .(gene, outcome)]))
stopifnot(nrow(ph) == num("L254", 2), nrow(ph) == num("L250", 1), !anyDuplicated(ph$gene), is.logical(ph$predeclared),
          setequal(paste(ph$gene, ph$outcome), paste(pe[outcome %in% c("T2D", "CAD")]$gene, pe[outcome %in% c("T2D", "CAD")]$outcome)))
phm <- merge(ph, pe[, .(gene, outcome, mr_beta, evidence_tier)], by = c("gene", "outcome"))
stopifnot(nrow(phm) == nrow(ph), max(abs(phm$disc_b - phm$mr_beta)) < 1e-5, all(phm$tier == phm$evidence_tier))
P05 <- num("L961", 1); PHET <- num("L961", 4)
stopifnot(P05 == 0.05, PHET == 0.05)
ph[, same := sign(wald) == sign(disc_b)]
nps <- ph[predeclared == FALSE]
stopifnot(nrow(nps) == num("L251", 1), sum(nps$same) == num("L251", 2), sum(nps$same & nps$p < P05) == num("L251", 3),
          sum(ph$same) == num("L250", 2), sum(ph$same & ph$p < P05) == num("L250", 3))
opp <- ph[same == FALSE]
L253 <- p31r_ledger("L253", 1)
stopifnot(nrow(opp) == 1, opp$gene == L253[[1]], opp$outcome == L253[[2]], opp$tier == L253[[3]], abs(signif(opp$p, 2) - L253[[4]]) < 1e-12)
het <- ph[het_p < PHET]
stopifnot(nrow(het) == num("L254", 1), identical(sort(het[abs(wald) < abs(disc_b)]$gene), unlist(p31r_ledger("L258", 3))),
          identical(sort(het[abs(wald) >= abs(disc_b)]$gene), unlist(p31r_ledger("L258", 4))))
stopifnot(all(ph[same & p < P05]$cls == "concordant"), all(ph[same & p >= P05]$cls == "directionally concordant"),
          all(ph[!same & p >= P05]$cls == "inconclusive"), identical(ph$p < P05, ph$cls == "concordant"))
stopifnot(all(ph[predeclared == TRUE]$p < P05), sum(ph$predeclared) == 5L)

# =====================================================================================================================================
# panel b: coverage grid
# =====================================================================================================================================
invisible(af3_source(TIERS, "b"))
cov <- af3_read(COV, "b", sep = "\t")
br  <- af3_read(BRIDGE, "b")
CHECKS <- data.table(col = c("external_outcome", "kidney_marker", "eas_outcome", "eas_matched", "platform", "eas_protein", "second_signal"),
                     head = c("Second outcome\ndata sets", "Second kidney\nmarker", "East Asian\noutcome data", "East Asian instrument\nand outcome",
                              "Second\nplatform", "East Asian\nprotein data", "Same\nprotein"),
                     grp = c(1, 1, 1, 1, 2, 2, 3), led = c("L162", "L601", "L604", "L605", "L602", "L603", "L606"))
STATES <- c("agree", "differ", "inconclusive", "not testable", "not applicable")
stopifnot(nrow(cov) == num("L010"), !anyDuplicated(cov[, .(protein, outcome)]),
          setequal(paste(cov$protein, cov$outcome), paste(pe$gene, pe$outcome)), all(CHECKS$col %in% names(cov)))
for (i in seq_len(nrow(CHECKS))) {
  v <- cov[[CHECKS$col[i]]]; L <- p31r_ledger(CHECKS$led[i])
  ok <- if (CHECKS$col[i] == "second_signal") c(STATES, "seen") else STATES
  stopifnot(all(v %in% ok))
  for (s in STATES) {   # a state the ledger row counts must match it; a state it does not count must be absent
    k <- gsub(" ", "_", s); want <- if (is.null(L[[k]])) 0 else L[[k]]
    if (sum(v == s) != want) stop(CHECKS$col[i], ": ", s, " = ", sum(v == s), " but ", CHECKS$led[i], " gives ", want)
  }
  if (!is.null(L$differ_pairs)) stopifnot(setequal(paste0(cov[v == "differ"]$protein, "-", cov[v == "differ"]$outcome), unlist(L$differ_pairs)))
}
stopifnot(sum(cov$second_signal == "seen") == num("L562", 6),
          all(cov[outcome == "NAFLD"]$external_outcome == "not applicable"), !any(cov[outcome != "NAFLD"]$external_outcome == "not applicable"),
          all(cov[!outcome %in% c("eGFR", "CKD")]$kidney_marker == "not applicable"))
# cross-panel: the second outcome dataset column is panel a's classification
xo <- merge(cov[outcome %in% c("T2D", "CAD"), .(gene = protein, outcome, external_outcome)], ph[, .(gene, outcome, p, same)], by = c("gene", "outcome"))
stopifnot(nrow(xo) == nrow(ph), identical(xo$external_outcome == "agree", xo$same & xo$p < P05),
          !any(xo$external_outcome == "differ"), all(xo[!(same & p < P05)]$external_outcome == "inconclusive"))
# no resolved result in any of the seven columns (L608)
res <- cov[, Reduce(`|`, lapply(CHECKS$col, function(cc) get(cc) %in% c("agree", "differ")))]
L608 <- p31r_ledger("L163")   # p13w3: after N3 (was L608)
stopifnot(sum(!res) == L608[[1]], L608[[2]] == nrow(cov),
          setequal(paste0(cov[!res]$protein, "-", cov[!res]$outcome), unlist(L608[[3]])))
# metabolite screen (L209: tests, proteins, metabolites, colocalizations, at proteins)
br[, sup := as.character(support) %in% c("TRUE", "True")]
stopifnot(all(as.character(br$support) %in% c("TRUE", "True", "FALSE", "False")),
          nrow(br) == num("L209", 1), uniqueN(br$protein) == num("L209", 2), uniqueN(br$metabolite) == num("L209", 3),
          sum(br$sup) == num("L209", 4), uniqueN(br[sup == TRUE]$protein) == num("L209", 5), all(br$protein %in% pe$gene))
mk <- br[, .(coloc = any(sup)), by = protein]

# ---- layout (mm canvas; y runs down from 0) -------------------------------------------------------------------------------------
OUT_ORDER <- names(PAL_OUTCOME)                       # CAD, HF, AF, Stroke, T2D, NAFLD, eGFR, CKD
stopifnot(setequal(OUT_ORDER, unique(cov$outcome)))
BLOCKS <- list(c("CAD", "HF", "AF", "Stroke"), c("T2D", "NAFLD", "eGFR", "CKD"))
out_lab <- function(o) fifelse(o == "Stroke", "stroke", o)
cov[, lab := paste0(protein, EN, out_lab(outcome))]
cairo_pdf(tf <- tempfile(fileext = ".pdf")); mmw <- function(s) vapply(s, function(x) convertWidth(grobWidth(textGrob(x, gp = gpar(fontsize = ANNOT_PT, fontfamily = BASE_FONT))), "mm", valueOnly = TRUE), 0)
LBW <- ceiling(max(mmw(cov$lab)) * 2) / 2 + 0.5
HDW <- max(mmw(unlist(strsplit(CHECKS$head, "\n"))), mmw("Metabolite screen"))
GLW <- max(mmw("Second signal"))
invisible(dev.off()); unlink(tf)
RP <- 2.65; OG <- 1.2; CW <- 6.5; GG <- 1.5; MKW <- 4.0; BG <- 5.0
GH <- 7.0; RH <- ceiling(HDW) + 1.5; Y0 <- -(GH + RH)                 # top of the first row
xcell <- function(i) LBW + MKW + CW / 2 + (i - 1) * CW + c(0, 0, 0, 0, GG, GG, 2 * GG)[i]
BW <- xcell(7) + CW / 2
bx <- c(0, BW + BG)
cov[, outcome := factor(outcome, levels = OUT_ORDER)]
setorder(cov, outcome, protein)
cov[, block := fifelse(outcome %in% BLOCKS[[1]], 1L, 2L)]
cov[, row := seq_len(.N), by = block]
cov[, ngap := match(as.character(outcome), unique(as.character(outcome))) - 1L, by = block]
cov[, y := Y0 - (row - 0.5) * RP - ngap * OG]
HB <- -min(cov$y) + RP / 2 + 1.0
WB <- bx[2] + BW + max(0, GLW - CW + 0.4) + 0.5
stopifnot(WB <= FIG_W_MM - 2, max(cov[, .N, by = block]$N) == 41)
cells <- rbindlist(lapply(seq_len(nrow(CHECKS)), function(i) cov[, .(protein, outcome, block, y, check = CHECKS$col[i], state = get(CHECKS$col[i]), x = bx[block] + xcell(i))]))
stopifnot(nrow(cells) == 7 * nrow(cov))
ROWS <- cov[, .(x = bx[block] + LBW, y, lab, block, protein)]
MKS <- merge(cov[, .(protein, outcome, block, y)], mk, by = "protein")[, x := bx[block] + LBW + MKW / 2]
ZEB <- cov[row %% 2 == 1, .(xmin = bx[block] + 0.3, xmax = bx[block] + BW, ymin = y - RP / 2, ymax = y + RP / 2)]
HEAD <- rbindlist(lapply(1:2, function(b) data.table(x = c(bx[b] + xcell(seq_len(7)), bx[b] + LBW + MKW / 2), head = c(CHECKS$head, "Metabolite screen"))))
GRP <- rbindlist(lapply(1:2, function(b) data.table(x0 = bx[b] + c(xcell(1), xcell(5), xcell(7)) - CW / 2 + 0.4, x1 = bx[b] + c(xcell(4), xcell(6), xcell(7)) + CW / 2 - 0.4,
                                                     lab = c("Association", "Instrument", "Second signal"), hj = c(0.5, 0.5, 0))))
GRP[, xt := fifelse(hj == 0, x0, (x0 + x1) / 2)]
DASH <- 0.7
pb <- ggplot() +
  geom_rect(data = ZEB, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "#F3F3F3", colour = NA) +
  geom_text(data = ROWS, aes(x = x, y = y, label = lab), hjust = 1, vjust = 0.5, size = ANNOT, family = BASE_FONT) +
  geom_text(data = HEAD, aes(x = x, y = Y0 + 1.0, label = head), angle = 90, hjust = 0, vjust = 0.5, lineheight = 0.9, size = ANNOT, family = BASE_FONT) +
  geom_segment(data = GRP, aes(x = x0, xend = x1, y = Y0 + RH + 0.6, yend = Y0 + RH + 0.6), linewidth = 0.3, colour = "grey25") +
  geom_text(data = GRP, aes(x = xt, y = Y0 + RH + 1.3, label = lab, hjust = hj), vjust = 0, lineheight = 0.9, size = ANNOT, family = BASE_FONT) +
  geom_segment(data = cells[state == "not testable"], aes(x = x - DASH, xend = x + DASH, y = y, yend = y), linewidth = 0.45, colour = PAL_NEUTRAL[["mid"]]) +
  geom_point(data = cells[state == "inconclusive"], aes(x, y), shape = 21, fill = "white", colour = PAL_NEUTRAL[["dark"]], size = 1.5, stroke = 0.45) +
  geom_point(data = cells[state == "agree"], aes(x, y), shape = 21, fill = PAL_NEUTRAL[["dark"]], colour = PAL_NEUTRAL[["dark"]], size = 1.6, stroke = 0.3) +
  geom_point(data = cells[state == "differ"], aes(x, y), shape = 22, fill = OI[["vermillion"]], colour = OI[["vermillion"]], size = 1.6, stroke = 0.3) +
  geom_point(data = cells[state == "seen"], aes(x, y), shape = 8, colour = PAL_NEUTRAL[["dark"]], size = 1.2, stroke = 0.45) +
  geom_point(data = MKS, aes(x, y, fill = coloc, colour = coloc), shape = 24, size = 1.35, stroke = 0.3) +
  scale_fill_manual(values = c(`TRUE` = PAL_NEUTRAL[["dark"]], `FALSE` = PAL_NEUTRAL[["mid"]]), guide = "none") +
  scale_colour_manual(values = c(`TRUE` = PAL_NEUTRAL[["dark"]], `FALSE` = PAL_NEUTRAL[["mid"]]), guide = "none") +
  coord_fixed(xlim = c(0, WB), ylim = c(-HB, 0), expand = FALSE, clip = "off") + theme_void(base_family = BASE_FONT) +
  theme(plot.margin = margin(0, 0, 0, 0))

# ================================================================== key (under the grid): the R29 key lines for the grid, without the
# 'Panel b' heading (one panel), review item 2 applied; 9 pt as before
KS <- BODY_PT / ggplot2::.pt; KP <- 4.4; GX <- 2.0; TX <- 4.6
K <- rbindlist(list(
  data.table(line = 0,   x0 = c(0, 34, 68, 110), glyph = c("agree", "differ", "inconclusive", "nt"), lab = c("Agree", "Differ", "Inconclusive", "Not testable")),
  data.table(line = 1,   x0 = c(0, 110), glyph = c("seen", "none"), lab = c("Examined before the comparison was defined", "Blank: not applicable")),
  data.table(line = 2.2, x0 = 0, glyph = "none", lab = "Metabolite screen (a property of the protein)"),
  data.table(line = 3.2, x0 = c(0, 68), glyph = c("mk1", "mk0"), lab = c("Colocalized with a metabolite", "Tested, not colocalized"))))
K[, y := -(2.2 + line * KP)]
K[, tx := fifelse(glyph == "none", x0, x0 + TX)]
HK <- 2.2 + 3.2 * KP + 2.2
cairo_pdf(tf <- tempfile(fileext = ".pdf"))
w9 <- function(s) convertWidth(grobWidth(textGrob(s, gp = gpar(fontsize = BODY_PT, fontfamily = BASE_FONT))), "mm", valueOnly = TRUE)
K[, endx := tx + vapply(lab, w9, 0)]
invisible(dev.off()); unlink(tf)
stopifnot(max(K$endx) <= FIG_W_MM - 1)
for (ln in unique(K$line)) { k <- K[line == ln][order(x0)]; if (nrow(k) > 1) stopifnot(all(head(k$endx, -1) + 2 < k$x0[-1])) }
gl <- function(g) K[glyph == g, .(x = x0 + GX, y)]
pk <- ggplot() +
  geom_text(data = K, aes(x = tx, y = y, label = lab), hjust = 0, vjust = 0.5, size = KS, family = BASE_FONT) +
  geom_point(data = gl("agree"), aes(x, y), shape = 21, fill = PAL_NEUTRAL[["dark"]], colour = PAL_NEUTRAL[["dark"]], size = 1.6, stroke = 0.3) +
  geom_point(data = gl("differ"), aes(x, y), shape = 22, fill = OI[["vermillion"]], colour = OI[["vermillion"]], size = 1.6, stroke = 0.3) +
  geom_point(data = gl("inconclusive"), aes(x, y), shape = 21, fill = "white", colour = PAL_NEUTRAL[["dark"]], size = 1.5, stroke = 0.45) +
  geom_segment(data = gl("nt"), aes(x = x - DASH, xend = x + DASH, y = y, yend = y), linewidth = 0.45, colour = PAL_NEUTRAL[["mid"]]) +
  geom_point(data = gl("seen"), aes(x, y), shape = 8, colour = PAL_NEUTRAL[["dark"]], size = 1.2, stroke = 0.45) +
  geom_point(data = gl("mk1"), aes(x, y), shape = 24, fill = PAL_NEUTRAL[["dark"]], colour = PAL_NEUTRAL[["dark"]], size = 1.35, stroke = 0.3) +
  geom_point(data = gl("mk0"), aes(x, y), shape = 24, fill = PAL_NEUTRAL[["mid"]], colour = PAL_NEUTRAL[["mid"]], size = 1.35, stroke = 0.3) +
  coord_fixed(xlim = c(0, FIG_W_MM), ylim = c(-HK, 0), expand = FALSE, clip = "off") + theme_void(base_family = BASE_FONT) +
  theme(plot.margin = margin(0, 0, 0, 0))

# ================================================================== assembly on exact millimetre viewports (as R29), grid above the key
H_MM <- HB + 3 + HK
stopifnot(H_MM <= FIG_HMAX_MM, WB <= FIG_W_MM)
mmvp <- function(x, y, w, h) viewport(x = unit(x, "mm"), y = unit(y, "mm"), width = unit(w, "mm"), height = unit(h, "mm"), just = c(0, 0))
cairo_pdf(tf <- tempfile(fileext = ".pdf"))
fig <- gTree(children = gList(
  gTree(children = gList(ggplotGrob(pb)), vp = mmvp(0, HK + 3, WB, HB)),
  gTree(children = gList(ggplotGrob(pk)), vp = mmvp(0, 0, FIG_W_MM, HK))))
invisible(dev.off()); unlink(tf)
af3_save(fig, h_mm = H_MM, panels = character(0), panel_map = character(0),
         frames = list(coverage_81 = cov[, c("protein", "outcome", "block", "row", CHECKS$col), with = FALSE], metabolite_mark = mk))
message(sprintf("FigureS8 layout: LBW %.1f mm, header %.1f mm, grid %.1f x %.1f mm, key %.1f mm, figure 170 x %.1f mm", LBW, RH, WB, HB, HK, H_MM))
