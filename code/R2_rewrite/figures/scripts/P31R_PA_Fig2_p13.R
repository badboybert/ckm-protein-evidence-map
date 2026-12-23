# F12h 2026-11-30 (USER): built from P31R_PA_Fig2_r30.R (md5 bb45d780) by rp0/f12h_render_2026-11-30.py; 1 edit(s), count asserted:
#   1. lab = paste("One of", SIX, "pairs chosen first")) -> lab = paste("One of", SIX, "pairs selected first")) (x1)
# R30 (2026-11-30): Path A Figure 2 after the co-writer's figure review (cowriter/in/S2_DRAFTS_2026-11-29_FIGURE_REVIEW.md, md5 0df10907,
# accepted by the USER), written by rp0/assemble_pathA_r30_2026-11-30.py from P31R_PA_Fig2.R (md5 caf79f91); 25 edits, each applied exactly once:
#   - section B: panel b is one bar per check (agree / inconclusive / differ), counts from L600-L606 by led(); the grid moves to the supplement
#   - A.11: y title 'Second data set'; 'asinh scale' removed (legend); the TGFB1-CAD label nudged off the zero line (tx 1.05 -> 1.30)
#   - A.3: key 'Second data set p < / >= 0.05'; item 3: 'One of six pairs chosen first' ('six' read from L268 by num(), asserted = L532[2];
#   -   no registry entry, as the figure gate reads digits only)
#   - the panel b key lines and the metabolite-screen read leave this figure with the grid; with them the key heading 'Panel a' (the key starts at its first line)
#   - A.2 (render 2): letters 0.8 mm down (their boxes sat 0.7 mm above their panels); panel b x axis drawn to 55 pairs (the longest bar is 52)
# Paper 3.1 Path A -- Figure 2 "Checks of the map's estimates" (F2, 2026-11-29). Project type standard (USER 2026-11-29): body 9 pt, panel letters
# 11 pt bold, in-panel text 7 pt, 170 mm wide, at most 225 mm high.
#   a  submitted Figure S1 promoted: discovery (FinnGen) against external-check estimates for the 28 T2D and CAD pairs, asinh scale on both axes,
#      fill = evidence tier, filled = external p < 0.05, diamonds = the original external check, opposite-sign quadrants shaded. The plotting and
#      every invariant are P31R_FigS1.R's; what changed: the keys moved to the key block beside the panel, the tier key no longer points to a
#      figure number (the legend does), the axis ids are 2a_*, and the label positions were re-placed for the smaller panel.
#   b  (R30, section B) one bar per check, agree / inconclusive / differ, counts from L600-L606; the coverage grid this panel was (described
#      below, retained for the record) is now a supplemental figure.
#   (former b)  coverage: the 81 map pairs (rows) against the seven checks (columns) in three groups (association; instrument; dependence on the
#      instrument), five states per cell (U39 rules; legend section 'b'), plus the protein-level metabolite-screen mark. No number is printed.
#      Rows: outcome blocks in the house outcome order, proteins alphabetical; CAD, HF, AF and stroke on the left, T2D, NAFLD, eGFR and CKD on
#      the right. Hues: tier hues are not used in b; 'differ' is vermillion (Okabe-Ito, used by no other main figure), every other state neutral;
#      filled = a resolved result (agree / differ), open = inconclusive (tested, not resolved), as the spec's filled = significant rule.
# Sources only through the staged approved manifest (Figure_2 rows, Path A F2). Run:
#   Rscript "<archive>/code/R2_rewrite/review_R2/reposition_2026-11-22/pathA_fig_2026-11-29/figures/scripts/P31R_PA_Fig2.R"

.this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), winslash = "/")
source(file.path(dirname(.this), "P31R_fig_common.R"))
source(file.path(dirname(.this), "..", "af3", "P31R_af3_common.R"))
suppressPackageStartupMessages({ library(ggtext); library(grid) })
af3_begin("Figure_2")
EN <- "\u2013"
num <- function(id, idx = NULL) as.numeric(p31r_ledger(id, idx))
TIERS <- "v3.2/_engine_root/results/repro_phase1_hg38/_fig_results/phase4_annotation/table_s_pair_evidence_tiered.csv"
COV   <- "R1_stage1/S1R1_R2_18_p13_ext/P13_COVERAGE_81.tsv"

# =====================================================================================================================================
# panel a (P31R_FigS1.R, unchanged in what it plots and asserts)
# =====================================================================================================================================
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

ph[, kind := factor(fifelse(predeclared == TRUE, "sel", fifelse(p < P05, "sig", "ns")), levels = c("sig", "ns", "sel"))]
ph[, `:=`(fillc = fifelse(p < P05, unname(PAL_TIER[tier]), "white"),
          colc = fifelse(kind == "sel", "white", fifelse(p < P05, "grey15", unname(PAL_TIER[tier]))))]
stopifnot(!anyNA(ph$fillc), !anyNA(ph$colc), all(ph$tier %in% names(PAL_TIER)))
SIG <- 0.1
Tf <- function(x) asinh(x / SIG); Ti <- function(t) SIG * sinh(t)
tr <- scales::new_transform("asinh01", Tf, Ti)
CBX <- c(-3, -1, -0.3, 0, 0.3, 1); CBY <- CBX
LIMX_T <- c(-5.05, 3.96); LIMY_T <- c(-4.55, 3.75)
stopifnot(all(Tf(CBX) > LIMX_T[1] & Tf(CBX) < LIMX_T[2]), all(Tf(CBY) > LIMY_T[1] & Tf(CBY) < LIMY_T[2]),
          min(Tf(ph$disc_b)) > LIMX_T[1] + 0.2, max(Tf(ph$disc_b)) < LIMX_T[2] - 0.2,
          min(Tf(ph$wald)) > LIMY_T[1] + 0.2, max(Tf(ph$wald)) < LIMY_T[2] - 0.2)
CBX_LAB <- ticks("2a_x_discovery", CBX, Ti(LIMX_T), "asinh", "2a x, log-odds per SD of protein, asinh scale")
CBY_LAB <- ticks("2a_y_external", CBY, Ti(LIMY_T), "asinh", "2a y, log-odds per SD of protein, asinh scale")
shared <- ph[, .N, by = instrument][N > 1]
stopifnot(nrow(shared) == 1, setequal(ph[instrument %in% shared$instrument]$gene, c("KCTD5", "PRSS27")))
dd <- as.matrix(dist(ph[, .(Tf(disc_b), Tf(wald))])); diag(dd) <- Inf
stopifnot(setequal(ph$gene[unique(as.vector(which(dd < 0.1, arr.ind = TRUE)))], c("FN1", "GRP")),
          ph[gene == "FN1"]$kind == ph[gene == "GRP"]$kind, ph[gene == "FN1"]$tier == ph[gene == "GRP"]$tier)
# labels: the five pairs of the original check and every pair whose external estimate differed in size, placed by hand in asinh units
# (tx, ty) = label centre; (lx, ly) = the point its leader reaches (NA: no leader). Positions re-placed for the ~65 mm plot (F2).
LAB_C <- data.table(gene = c("SLC16A1", "ARG1", "RAD23B", "PAM", "CELSR2", "TGFB1", "PCSK9", "NCAN", "LY96"),
                    tx = c(-3.60, -2.05, -3.68, -0.95, -1.28, 1.30, 2.75, 2.70, 2.80),
                    ty = c(-0.40, 0.35, -1.70, -2.12, -3.06, 2.60, 1.30, 0.44, -0.40),
                    lx = c(-2.819, -1.60, NA, -0.81, -2.26, 0.29, 1.70, 2.12, NA),
                    ly = c(-0.72, 0.15, NA, -1.94, -2.86, 2.423, 1.32, 0.30, NA))
stopifnot(setequal(LAB_C$gene, ph[predeclared == TRUE | het_p < PHET]$gene),
          all(LAB_C$tx > LIMX_T[1] + 1 & LAB_C$tx < LIMX_T[2] - 0.5), all(LAB_C$ty > LIMY_T[1] + 0.5 & LAB_C$ty < LIMY_T[2] - 0.5))
cl <- merge(LAB_C, ph[, .(gene, outcome, disc_b, wald, kind)], by = "gene")
cl[, txt := paste0(gene, EN, outcome)]
cl[, `:=`(px = Tf(disc_b), py = Tf(wald))]
R_EXT <- c(sig = 0.103, ns = 0.135, sel = 0.155) * 1.6   # marker radii in asinh units at the smaller panel
ld <- cl[!is.na(lx)]
ld[, d := sqrt((lx - px)^2 + (ly - py)^2)][, `:=`(ux = (lx - px) / d, uy = (ly - py) / d)]
ld[, r0 := fifelse(kind == "sel", R_EXT[["sel"]] / (abs(ux) + abs(uy)), R_EXT[as.character(kind)]) + 0.025]
ld[, `:=`(sx = px + ux * r0, sy = py + uy * r0, ex = lx - ux * 0.05, ey = ly - uy * 0.05)]
stopifnot(!anyNA(ld$r0), all(ld$d - ld$r0 - 0.05 >= 0.15))
oth <- ph[, .(gene, ox = Tf(disc_b), oy = Tf(wald), orad = R_EXT[as.character(kind)])]
for (i in seq_len(nrow(ld))) { o <- oth[gene != ld$gene[i]]; stopifnot(min(sqrt((o$ox - ld$sx[i])^2 + (o$oy - ld$sy[i])^2) - o$orad) >= 0.10) }
quad <- data.table(xmin = c(-Inf, 0), xmax = c(0, Inf), ymin = c(0, -Inf), ymax = c(Inf, 0))
PTS <- function(d, stroke, size = 1.8) geom_point(data = d, aes(fill = fillc, colour = colc, shape = kind), size = size, stroke = stroke)
SEL_ORDER <- c("ARG1", "RAD23B", "PAM", "TGFB1", "PCSK9")
stopifnot(setequal(SEL_ORDER, ph[kind == "sel"]$gene))

pa <- ggplot(ph, aes(disc_b, wald)) +
  geom_rect(data = quad, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = SHADE_OPPOSITE, colour = NA) +
  geom_hline(yintercept = 0, linetype = "22", linewidth = 0.35, colour = "grey45") +
  geom_vline(xintercept = 0, linetype = "22", linewidth = 0.35, colour = "grey45") +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.35, colour = "grey45") +
  geom_segment(data = ld, aes(x = Ti(sx), y = Ti(sy), xend = Ti(ex), yend = Ti(ey)), inherit.aes = FALSE, linewidth = 0.25, colour = "grey30") +
  PTS(ph[kind == "ns"], 0.8) + PTS(ph[kind == "sig"], 0.3) +
  PTS(ph[kind == "sel"][match(SEL_ORDER, gene)], 0.5, size = 2.3) +
  geom_text(data = cl, aes(x = Ti(tx), y = Ti(ty), label = txt), inherit.aes = FALSE, hjust = 0.5, vjust = 0.5, size = ANNOT, family = BASE_FONT) +
  scale_shape_manual(values = c(sig = 21, ns = 21, sel = 23), guide = "none") +
  scale_fill_identity() + scale_colour_identity() +
  scale_x_continuous(trans = tr, breaks = CBX, labels = CBX_LAB) +
  scale_y_continuous(trans = tr, breaks = CBY, labels = CBY_LAB) +
  coord_cartesian(xlim = Ti(LIMX_T), ylim = Ti(LIMY_T), expand = FALSE) +
  labs(x = "Discovery (FinnGen)\nlog-odds per SD of protein", y = "Second data set\nlog-odds per SD of protein") +
  theme_p31r() + theme(aspect.ratio = diff(LIMY_T) / diff(LIMX_T), plot.margin = margin(2, 2, 1, 1))

# =====================================================================================================================================
# panel b (R30): the coverage file is read to check ledger rows L600-L606 against its cells; the bars are drawn from those rows
# =====================================================================================================================================
invisible(af3_source(TIERS, "b"))
cov <- af3_read(COV, "b", sep = "\t")
CHECKS <- data.table(col = c("external_outcome", "kidney_marker", "eas_outcome", "eas_matched", "platform", "eas_protein", "second_signal"),
                     head = c("Second outcome\ndata sets", "Second kidney\nmarker", "East Asian\noutcome data", "East Asian instrument\nand outcome",
                              "Second\nplatform", "East Asian\nprotein data", "Second\nsignal"),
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

# ---- panel b (R30, section B of the co-writer's review): one horizontal bar per check, divided into agree / inconclusive / differ, in the
# grid's three groups and order; every count printed from its ledger row (L600-L606) through led(), and each asserted against the coverage
# file's cells above. Pairs are the one scale (East Asian protein data are counted by pair here; the text counts them by protein). The 81 x 7
# grid itself is a supplemental figure.
BARS <- data.table(col = c("external_outcome", "kidney_marker", "eas_outcome", "eas_matched", "platform", "eas_protein", "second_signal"),
                   lab = c("Second outcome data sets", "Second kidney marker", "East Asian outcome data", "East Asian instrument and outcome",
                           "Second platform", "East Asian protein data", "Same protein"),
                   grp = c("Association", "Association", "Association", "Association", "Instrument", "Instrument", "Second signal"))
stopifnot(identical(BARS$col, CHECKS$col), identical(match(unique(BARS$grp), BARS$grp), c(1L, 5L, 7L)))
BARS[, led := CHECKS$led[match(col, CHECKS$col)]]
BST <- c("agree", "inconclusive", "differ")
SEGS_ALL <- rbindlist(lapply(seq_len(nrow(BARS)), function(i) {
  L <- p31r_ledger(BARS$led[i]); v <- cov[[BARS$col[i]]]
  n <- vapply(BST, function(s) if (is.null(L[[s]])) 0L else as.integer(L[[s]]), 0L)
  stopifnot(all(n == vapply(BST, function(s) sum(v == s), 0L)), is.null(L$tested) || sum(n) == L$tested)
  data.table(bar = i, state = BST, n = n, x1 = cumsum(n), x0 = cumsum(n) - n)
}))
stopifnot(SEGS_ALL[bar == 7 & state == "agree"]$n == 0, SEGS_ALL[bar == 7 & state == "differ"]$n == num("L550"))
cairo_pdf(tf <- tempfile(fileext = ".pdf"))
wpt <- function(s, pt, face = "plain") vapply(s, function(x) convertWidth(grobWidth(textGrob(x, gp = gpar(fontsize = pt, fontfamily = BASE_FONT, fontface = face))), "mm", valueOnly = TRUE), 0)
LBW <- max(wpt(BARS$lab, BODY_PT)) + 1.0
W_KEY <- wpt(c("Agree", "Inconclusive", "Differ"), BODY_PT)
SEGS <- SEGS_ALL[n > 0]
SEGS[, txt := mapply(function(b, s) led(BARS$led[b], s, where = sprintf("2b: %s, %s", BARS$lab[b], s), anchor = "^{}$"), bar, state)]
SEGS[, wt := wpt(txt, ANNOT_PT)]
invisible(dev.off()); unlink(tf)
KSB <- BODY_PT / ggplot2::.pt
XL <- LBW + 2.5; NMAX <- 85; MMP <- (FIG_W_MM - 4 - XL) / NMAX       # bar origin (mm), axis end in pairs, mm per pair   # p13w3: NMAX 55 -> 85, the outcome-data bar counts 80 pairs
stopifnot(max(SEGS_ALL$x1) < NMAX - 2)
RHB <- 5.0; BH <- 3.4; GHB <- 5.2                                     # row pitch, bar height, group header height (mm)
ycur <- -6.5; rowy <- numeric(nrow(BARS)); hdr <- data.table()
for (g in unique(BARS$grp)) {
  hdr <- rbind(hdr, data.table(lab = g, y = ycur - 2.4)); ycur <- ycur - GHB
  for (i in which(BARS$grp == g)) { rowy[i] <- ycur - RHB / 2; ycur <- ycur - RHB }
}
YAX <- ycur - 0.8; HBB <- -(YAX - 10.5)
SEGS[, `:=`(y = rowy[bar], xa = XL + x0 * MMP, xb = XL + x1 * MMP)]
SEGS[, inside := n * MMP >= wt + 1.4]
SEGS[, last := x1 == max(x1), by = bar]
stopifnot(SEGS[inside == FALSE, all(last)])                            # a count too wide for its segment can only sit after the bar's end
SEGS[, `:=`(tx = fifelse(inside, (xa + xb) / 2, xb + 1.0), thj = fifelse(inside, 0.5, 0),
            tcol = fifelse(!inside | state == "inconclusive", "black", "white"))]
FILL_B <- c(agree = PAL_NEUTRAL[["dark"]], inconclusive = "white", differ = OI[["vermillion"]])
XBT <- c(0, 25, 50, 75)
XBT_LAB <- ticks("2b_x_pairs", XBT, c(-1, NMAX), "linear", "2b x, pairs tested")
KEYX <- XL + c(0, cumsum(W_KEY[1:2] + 4.2 + 6.0))
KEYD <- data.table(x = KEYX, state = BST, lab = c("Agree", "Inconclusive", "Differ"))
pb <- ggplot() +
  geom_rect(data = SEGS, aes(xmin = xa, xmax = xb, ymin = y - BH / 2, ymax = y + BH / 2, fill = state), colour = PAL_NEUTRAL[["dark"]], linewidth = 0.3) +
  geom_rect(data = KEYD, aes(xmin = x, xmax = x + 3.2, ymin = -2.9 - 1.2, ymax = -2.9 + 1.2, fill = state), colour = PAL_NEUTRAL[["dark"]], linewidth = 0.3) +
  scale_fill_manual(values = FILL_B, guide = "none") +
  geom_text(data = KEYD, aes(x = x + 4.2, y = -2.9, label = lab), hjust = 0, vjust = 0.5, size = KSB, family = BASE_FONT) +
  geom_text(data = SEGS, aes(x = tx, y = y, label = txt, hjust = thj, colour = tcol), vjust = 0.5, size = ANNOT, family = BASE_FONT) +
  scale_colour_identity() +
  annotate("text", x = XL - 1.5, y = rowy, label = BARS$lab, hjust = 1, vjust = 0.5, size = KSB, family = BASE_FONT) +
  annotate("text", x = 0, y = hdr$y, label = hdr$lab, hjust = 0, vjust = 0.5, size = KSB, family = BASE_FONT, fontface = "bold") +
  annotate("segment", x = XL, xend = XL + NMAX * MMP, y = YAX, yend = YAX, linewidth = 0.45, colour = "black") +   # to NMAX: the longest bar is 52
  annotate("segment", x = XL + XBT * MMP, xend = XL + XBT * MMP, y = YAX, yend = YAX - 0.9, linewidth = 0.45, colour = "black") +
  annotate("text", x = XL + XBT * MMP, y = YAX - 3.0, label = XBT_LAB, hjust = 0.5, vjust = 0.5, size = KSB, family = BASE_FONT) +
  annotate("text", x = XL + max(XBT) * MMP / 2, y = YAX - 7.4, label = "Pairs tested", hjust = 0.5, vjust = 0.5, size = KSB, family = BASE_FONT) +
  coord_fixed(xlim = c(0, FIG_W_MM), ylim = c(-HBB, 0), expand = FALSE, clip = "off") + theme_void(base_family = BASE_FONT) +
  theme(plot.margin = margin(0, 0, 0, 0))

# =====================================================================================================================================
# keys (beside panel a): panel a markers and tiers, panel b states and the metabolite mark. Key text = body (9 pt).
# =====================================================================================================================================
P_TXT <- led("L961", 1, function(v) formatC(v, format = "f", digits = 2), where = "2a key: second data set p < / >= threshold (drawn twice)",
             anchor = "^Second data set p [<\u2265]\\s?{}$", count = 2L)
# R30: "six" is printed as a word, read from L268 (pairs selected in advance for an external check) by code; the figure gate reads digits
# only, so the word has no registry entry (a word entry fails G7 as unparsable)
SIX <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine")[num("L268")]
stopifnot(num("L268") == num("L532", 2), sum(ph$predeclared) <= num("L268"))
KS <- BODY_PT / ggplot2::.pt; KP <- 4.4; GX <- 2.0; TX <- 4.6        # key text size (mm), line pitch, glyph x, text x (mm)
HA <- 74; WA <- 84; WK <- FIG_W_MM - WA
# one row per key line: y (line number), x0 (column start, mm), glyph, label (richtext for the italic p)
K <- rbindlist(list(
  data.table(line = 1,   x0 = 0,  glyph = "sig",   lab = paste0("Second data set p < ", P_TXT)),
  data.table(line = 2,   x0 = 0,  glyph = "ns",    lab = paste0("Second data set p ≥ ", P_TXT)),
  data.table(line = 3,   x0 = 0,  glyph = "sel",   lab = paste("One of", SIX, "pairs selected first")),
  data.table(line = 4.2, x0 = 0,  glyph = "none",  lab = "Evidence tier"),
  data.table(line = 5.2, x0 = c(0, 24, 48), glyph = paste0("tier:", names(PAL_TIER)), lab = names(PAL_TIER))))
K[, y := -(2.2 + (line - 1) * KP)]   # R30: the 'Panel a' heading left with the panel b key; the key starts at its first line
K[, tx := fifelse(glyph == "none", x0, x0 + TX)]
K[, pm := glyph %in% c("sig", "ns")]
# the two p lines in three Arial pieces (plain, italic p, plain): plotmath drew the relation from the Symbol font, so the PDF text read
# "³" for "≥" (memory: glyph coverage). Offsets measured under cairo with the same font and size.
cairo_pdf(tf <- tempfile(fileext = ".pdf"))
w9 <- function(s, face = "plain") convertWidth(grobWidth(textGrob(s, gp = gpar(fontsize = BODY_PT, fontfamily = BASE_FONT, fontface = face))), "mm", valueOnly = TRUE)
W_EXT <- w9("Second data set "); W_P <- w9("p", "italic"); stopifnot(W_EXT > w9("Second data set") + 0.5)
invisible(dev.off()); unlink(tf)
KPm <- rbindlist(lapply(which(K$pm), function(i) {
  rel <- sub(paste0("^Second data set p (.*)$"), "\\1", K$lab[i]); stopifnot(nchar(rel) < nchar(K$lab[i]))
  data.table(x = K$tx[i] + c(0, W_EXT, W_EXT + W_P), y = K$y[i], lab = c("Second data set ", "p", paste0(" ", rel)), face = c("plain", "italic", "plain"))
}))
stopifnot(min(K$y) > -HA + 2)
gl <- function(g) K[glyph == g, .(x = x0 + GX, y)]
tk <- K[startsWith(glyph, "tier:"), .(x = x0 + GX, y, fc = unname(PAL_TIER[sub("tier:", "", glyph)]))]
pk <- ggplot() +
  geom_text(data = K[pm == FALSE], aes(x = tx, y = y, label = lab), hjust = 0, vjust = 0.5, size = KS, family = BASE_FONT) +
  geom_text(data = KPm, aes(x = x, y = y, label = lab, fontface = face), hjust = 0, vjust = 0.5, size = KS, family = BASE_FONT) +
  geom_point(data = gl("sig"), aes(x, y), shape = 21, fill = PAL_NEUTRAL[["dark"]], colour = "grey15", size = 1.8, stroke = 0.3) +
  geom_point(data = gl("ns"), aes(x, y), shape = 21, fill = "white", colour = PAL_NEUTRAL[["dark"]], size = 1.8, stroke = 0.8) +
  geom_point(data = gl("sel"), aes(x, y), shape = 23, fill = PAL_NEUTRAL[["dark"]], colour = "white", size = 2.3, stroke = 0.5) +
  geom_point(data = tk, aes(x, y, fill = fc), shape = 21, colour = "grey15", size = 1.8, stroke = 0.3) +
  scale_fill_identity() +
  coord_fixed(xlim = c(0, WK), ylim = c(-HA, 0), expand = FALSE, clip = "off") + theme_void(base_family = BASE_FONT) +
  theme(plot.margin = margin(0, 0, 0, 0))

# ---- assembly on exact millimetre viewports (patchwork rescaled the fixed-ratio canvases: rows came out at 2.46 mm, not 2.65) ----------
GAPB <- 4.0
H_MM <- HA + GAPB + HBB
stopifnot(H_MM <= FIG_HMAX_MM)
mmvp <- function(x, y, w, h) viewport(x = unit(x, "mm"), y = unit(y, "mm"), width = unit(w, "mm"), height = unit(h, "mm"), just = c(0, 0))
tag <- function(l, x, y) textGrob(l, x = unit(x, "mm"), y = unit(y, "mm"), just = c(0, 1), gp = gpar(fontsize = TAG_PT, fontface = "bold", fontfamily = BASE_FONT))
cairo_pdf(tf <- tempfile(fileext = ".pdf"))   # build the gtables under cairo, so layout text metrics are Arial's (the default pdf() device has no Arial)
fig <- gTree(children = gList(
  gTree(children = gList(ggplotGrob(pa)), vp = mmvp(2.5, H_MM - HA, WA - 2.5, HA)),
  gTree(children = gList(ggplotGrob(pk)), vp = mmvp(WA, H_MM - HA, WK, HA)),
  gTree(children = gList(ggplotGrob(pb)), vp = mmvp(0, 0, FIG_W_MM, HBB)),
  tag("a", 0, H_MM - 0.8), tag("b", 0, HBB - 0.8)))   # R30 (A.2): letter tops 0.1 mm inside the panel tops
invisible(dev.off()); unlink(tf)
af3_save(fig, h_mm = H_MM, panels = c("a", "b"),
         panel_map = c(a = "discovery vs external-check estimates, 28 T2D and CAD pairs (submitted Figure S1)", b = "pairs agreeing, inconclusive or differing in each of the seven checks (ledger L600-L606)"),
         frames = list(posthoc_28 = ph[, .(gene, outcome, tier, instrument, predeclared, disc_b, disc_se, wald, se, p, het_p, same, kind, cls)],
                       summary_bars = SEGS_ALL[, .(check = BARS$lab[bar], group = BARS$grp[bar], ledger = BARS$led[bar], state, n_pairs = n, drawn = n > 0)]))
message(sprintf("R30 F2 layout: label column %.1f mm, %.2f mm per pair, panel b 170 x %.1f mm, figure 170 x %.1f mm", LBW, MMP, HBB, H_MM))
