# P8 pass 7 item 1.3 (2026-12-06, USER): copy of figures_p10t/scripts/P31R_PA_FigS9.R (md5 d806b0cf3b1818a7ee5cefc625e6d20d) made by rp0/p8_fig_stage_2026-12-06.py; row (a) label renamed to the analysis name used in SM1, SM5.6 and Table S12; 1 replacement.
# P7 decision 7 (2026-12-06, USER): copy of figures/scripts/P31R_PA_FigS9.R (md5 87987027e8b5d9624043456575884d09) made by rp0/p7_fig_stage_2026-12-06.py; drawn strings and their ledger anchors in the plan's vocabulary; 5 replacement(s), 0 source() line(s) re-pointed at figures_p10t.
# Paper 3.1 Path A -- supplemental unit FigureS9: kidney share among the 16 multi-signal candidates against the other 144 pool pairs,
# as an odds-ratio forest (submitted panel 3b), assembled by rp0/assemble_pathA_f7_supp_2026-11-30.py from VERBATIM blocks of
# scripts/P31R_Fig3.R (md5 e7aa485fc474b25e72a5af8d6a0c7f77): header, b_data, canvas, b_draw, frame. Edits (each once): unit id; the panel a source path dropped (panel a is not copied);
# no panel letter (the header moves to the left edge it left free); the tick-registry id.
# Run: Rscript "<archive>/code/R2_rewrite/figures/scripts/P31R_PA_FigS9.R"

.this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), winslash = "/")
source(file.path(dirname(.this), "P31R_fig_common.R"))
source(file.path(P31R_FIGS, "af3", "P31R_af3_common.R"))

FIG <- "FigureS9"
af3_begin(FIG)

INK   <- "grey15"
GREY  <- "grey45"
DARK  <- PAL_NEUTRAL[["dark"]]
MID   <- PAL_NEUTRAL[["mid"]]
BODY  <- BODY_PT / ggplot2::.pt
LW    <- 0.32          # mm (about 0.9 pt): intervals, axis, box
LW_REF <- 0.25         # mm (about 0.7 pt): dashed reference line

# ---- sources (approved manifest only; fail closed) -----------------------------------------------------------------
SRC_A <- "R1_stage1/S1R1_R2_06a_renal/results.tsv"            # W6a: primary and sensitivities (a), (b), (c)
SRC_D <- "R1_stage1/S1R1_R2_06b_renal_d_umod/results.tsv"     # W6b: sensitivity (d), UMOD test and conditional PP.H4
ra <- af3_read(SRC_A, "b", quote = "")
rb <- af3_read(SRC_D, "b", quote = "")
rv <- function(tab, id) {
  v <- tab$value[tab$quantity_id == id]
  if (length(v) != 1) stop("results.tsv: ", id, " found ", length(v), " times")
  as.numeric(v)
}
same <- function(x, id, idx = NULL, what = id) {      # plotted/stored value == ledger value (full precision; Inf == Inf)
  y <- p31r_ledger(id, idx)
  ok <- if (is.infinite(x)) identical(x, y) else abs(x - y) <= 1e-8 * max(1, abs(y))
  if (!isTRUE(ok)) stop("source value for ", what, " (", format(x, digits = 12), ") differs from ledger ", id, " (", format(y, digits = 12), ")")
  invisible(x)
}

# ================================================================== panel b: data
# row, label, status, marker, estimate / low / high (results.tsv id) and the ledger element each value is printed from
SPEC <- list(
  list(k = "primary", st = "primary",     mk = "circle",  est = c(SRC_A, "S6.primary.or_mle", "L862"),          lo = c(SRC_A, "S6.primary.or_lo", "L861"),         hi = c(SRC_A, "S6.primary.or_hi", "L860")),
  list(k = "a",       st = "sensitivity", mk = "circle",  est = c(SRC_A, "S6.b.a_pair.or_mle", "L849"),         lo = c(SRC_A, "S6.b.a_pair.or_lo", "L848"),        hi = c(SRC_A, "S6.b.a_pair.or_hi", "L847")),
  list(k = "b",       st = "sensitivity", mk = "circle",  est = c(SRC_A, "S6.b.locus_outcome.or_mle", "L853"),  lo = c(SRC_A, "S6.b.locus_outcome.or_lo", "L852"), hi = c(SRC_A, "S6.b.locus_outcome.or_hi", "L851")),
  list(k = "c",       st = "sensitivity", mk = "diamond", est = c(SRC_A, "S6.c.haldane_or", "L854"),            lo = c(SRC_A, "S6.c.pooled_lo", "L856"),           hi = c(SRC_A, "S6.c.pooled_hi", "L855")),
  list(k = "d",       st = "sensitivity", mk = "none",    est = c(SRC_D, "S6.d.or", NA),                        lo = c(SRC_D, "S6.d.lo", "L885"),                  hi = c(SRC_D, "S6.d.hi", NA)),
  list(k = "dkept",   st = "sensitivity", mk = "circle",  est = c(SRC_D, "S6.d.kept.or", "L872"),               lo = c(SRC_D, "S6.d.kept.lo", "L871"),             hi = c(SRC_D, "S6.d.kept.hi", "L870")))
tab <- function(src) if (src == SRC_A) ra else rb
FR <- data.table::rbindlist(lapply(SPEC, function(s) {
  g <- function(z) rv(tab(z[1]), z[2])
  e <- g(s$est); l <- g(s$lo); h <- g(s$hi)
  for (z in list(s$est, s$lo, s$hi)) if (!is.na(z[3])) same(g(z), z[3], what = z[2])
  data.table::data.table(vkey = s$k, status = s$st, marker = s$mk, or = e, ci_lo = l, ci_hi = h,
                         source_file = s$est[1], ids = paste(s$est[2], s$lo[2], s$hi[2], sep = ";"),
                         ledger = paste(s$est[3], s$lo[3], s$hi[3], sep = ";"))
}))
# the (d) row: the source itself says the OR and the upper bound are not finite (S6.d.or = S6.d.hi = Inf); the drawn form follows
stopifnot(!is.finite(FR[vkey == "d", or]), !is.finite(FR[vkey == "d", ci_hi]), is.finite(FR[vkey == "d", ci_lo]),
          all(is.finite(unlist(FR[vkey != "d", .(or, ci_lo, ci_hi)]))), all(FR[vkey != "d", ci_lo < or & or < ci_hi]))
# the two pool counts of the header are asserted against W6a's own count rows as well as the ledger
stopifnot(rv(ra, "S6.primary.a") == p31r_ledger("L264", 1), rv(ra, "S6.primary.a") + rv(ra, "S6.primary.b") == p31r_ledger("L264", 2),
          rv(ra, "S6.primary.c") == p31r_ledger("L264", 6), rv(ra, "S6.primary.c") + rv(ra, "S6.primary.d") == p31r_ledger("L264", 7))
n_recl <- as.numeric(rb$n[rb$quantity_id == "S6.d.reclassified"]); stopifnot(n_recl == p31r_ledger("L886"))

# ================================================================== canvas helpers (1 data unit = 1 mm)
W <- 170
canvas <- function(H) ggplot() +
  scale_x_continuous(limits = c(0, W), expand = c(0, 0)) + scale_y_continuous(limits = c(0, H), expand = c(0, 0)) +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0), plot.background = element_rect(fill = "white", colour = NA))
tx <- function(x, y, label, hjust = 0, size = ANNOT, fontface = "plain", vjust = 0.5, colour = INK, lineheight = 0.95)
  annotate("text", x = x, y = y, label = label, hjust = hjust, vjust = vjust, size = size, family = BASE_FONT,
           fontface = fontface, colour = colour, lineheight = lineheight)
tag <- function(letter, H) annotate("text", x = 0.6, y = H - 2.6, label = letter, hjust = 0, vjust = 0.5, size = TAG_PT / ggplot2::.pt,
                                     family = BASE_FONT, fontface = "bold", colour = "black")
num <- function(d) function(v) p31r_num(v, digits = d)

# ================================================================== panel b (odds-ratio forest), 80 mm
HB <- 80
X0 <- 66; X1 <- 126                       # forest x range, mm: OR 0.1 ... 200
LO10 <- log10(0.1); HI10 <- log10(200); PERDEC <- (X1 - X0) / (HI10 - LO10)
xm <- function(or) X0 + (log10(or) - LO10) * PERDEC
XC <- 130                                 # right text column
Y_HEAD <- HB - 2.6; Y_S1 <- HB - 8.4; Y_S2 <- HB - 12.0; Y_COL <- HB - 17.4
Y1 <- HB - 23.5; DY <- 7.4
yr <- Y1 - (seq_len(nrow(FR)) - 1) * DY
Y_AX <- tail(yr, 1) - 5.4
ticks_lab <- ticks("S9_x_or", c(0.1, 1, 10, 100), c(0.05, 300), "log10", "panel b, odds-ratio axis")
tick_x <- xm(c(0.1, 1, 10, 100))
n16 <- led("L264", 2, num(0), "panel b, header", "of {} candidates vs")
n11 <- led("L264", 1, num(0), "panel b, header", "^{} of ")
n57 <- led("L264", 6, num(0), "panel b, header", "vs {} of")
n144 <- led("L264", 7, num(0), "panel b, header", "of {} other")
sub1 <- paste0(n11, " of ", n16, " candidates vs ", n57, " of ", n144, " other pool pairs; exploratory and descriptive")
sub2 <- paste0(led("L886", NULL, num(0), "panel b, poor-fit count", "^{} of 16"), " of ", led("L264", 2, num(0), "panel b, poor-fit denominator", "of {} candidates rest"),
               " candidates rest on poor fits")
fmt3 <- function(id, d, anchor, where) led(id, NULL, num(d), where, anchor)
row_txt <- function(k) {
  switch(k,
    primary = paste0(fmt3("L862", 2, "^{} \\(", "panel b, primary OR"), " (", fmt3("L861", 3, "\\({} to", "panel b, primary low"), " to ", fmt3("L860", 1, "to {}\\)$", "panel b, primary high"), ")"),
    a       = paste0(fmt3("L849", 2, "^{} \\(", "panel b, (a) OR"), " (", fmt3("L848", 3, "\\({} to", "panel b, (a) low"), " to ", fmt3("L847", 1, "to {}\\)$", "panel b, (a) high"), ")"),
    b       = paste0(fmt3("L853", 2, "^{} \\(", "panel b, (b) OR"), " (", fmt3("L852", 3, "\\({} to", "panel b, (b) low"), " to ", fmt3("L851", 1, "to {}\\)$", "panel b, (b) high"), ")"),
    c       = paste0(fmt3("L854", 2, "^{} \\(", "panel b, (c) Haldane OR"), " (", fmt3("L856", 2, "\\({} to", "panel b, (c) low"), " to ", fmt3("L855", 1, "to {}\\)$", "panel b, (c) high"), ")"),
    d       = paste0("OR not finite\ninterval from ", fmt3("L885", 3, "from {},", "panel b, (d) low"), ",\nno finite upper bound"),
    dkept   = paste0(fmt3("L872", 2, "^{} \\(", "panel b, (d) kept OR"), " (", fmt3("L871", 3, "\\({} to", "panel b, (d) kept low"), " to ", fmt3("L870", 1, "to {}\\)$", "panel b, (d) kept high"), ")"))
}
row_lab <- c(primary = "Primary: pair level,\nconditional-MLE OR",
             a = "(a) PP.H4/PP.H3 requirement\napplied to both routes",
             b = "(b) Each locus counted once",
             c = "(c) Cluster bootstrap of the Haldane OR\n(a different estimator)",
             d = "(d) Candidates with poor\nfits reclassified",
             dkept = "(d) with ING1–CAD kept")
FR[, text := vapply(vkey, row_txt, "")]
FR[, label := row_lab[vkey]]
FR[, y := yr]
Fin <- FR[is.finite(ci_hi)]
pb <- canvas(HB) +
  tx(2, Y_HEAD, "Kidney share among multi-signal candidates, as an odds ratio against the other pool pairs", size = BODY, hjust = 0) +
  tx(2, Y_S1, sub1) + tx(2, Y_S2, sub2) +
  tx(2, Y_COL, "Version", fontface = "bold") + tx(XC, Y_COL, "OR (95% interval)", fontface = "bold") +
  # null line, then the data
  annotate("segment", x = xm(1), xend = xm(1), y = Y_AX, yend = Y1 + DY * 0.55, colour = GREY, linewidth = LW_REF, linetype = "dashed") +
  annotate("segment", x = xm(Fin$ci_lo), xend = xm(Fin$ci_hi), y = Fin$y, yend = Fin$y, colour = DARK, linewidth = LW) +
  annotate("segment", x = xm(FR[vkey == "d", ci_lo]), xend = X1, y = FR[vkey == "d", y], yend = FR[vkey == "d", y], colour = DARK, linewidth = LW,
           arrow = arrow(length = unit(1.7, "mm"), angle = 25, type = "closed")) +
  annotate("point", x = xm(FR[marker == "circle" & status == "primary", or]), y = FR[marker == "circle" & status == "primary", y], shape = 16, size = 2.6, colour = DARK) +
  annotate("point", x = xm(FR[marker == "circle" & status == "sensitivity", or]), y = FR[marker == "circle" & status == "sensitivity", y], shape = 1, size = 2.6, stroke = 0.55, colour = DARK) +
  annotate("point", x = xm(FR[marker == "diamond", or]), y = FR[marker == "diamond", y], shape = 5, size = 2.8, stroke = 0.55, colour = DARK) +
  tx(2, FR$y, FR$label) + tx(XC, FR$y, FR$text) +
  # x axis, drawn on the same canvas (tick labels 9 pt = body)
  annotate("segment", x = X0, xend = X1, y = Y_AX, yend = Y_AX, colour = INK, linewidth = LW) +
  annotate("segment", x = tick_x, xend = tick_x, y = Y_AX, yend = Y_AX - 1.3, colour = INK, linewidth = LW) +
  tx(tick_x, Y_AX - 4.0, ticks_lab, hjust = 0.5, size = BODY) +
  tx((X0 + X1) / 2, Y_AX - 8.6, "Odds ratio (log scale)", hjust = 0.5, size = BODY)
# key, inside the graphic (bottom left)
ky <- c(12.6, 9.2, 5.8, 2.4)
pb <- pb +
  annotate("point", x = 3.6, y = ky[1], shape = 16, size = 2.4, colour = DARK) + tx(8, ky[1], "Primary (filled)") +
  annotate("point", x = 3.6, y = ky[2], shape = 1, size = 2.4, stroke = 0.55, colour = DARK) + tx(8, ky[2], "Sensitivity (open)") +
  annotate("point", x = 3.6, y = ky[3], shape = 5, size = 2.6, stroke = 0.55, colour = DARK) + tx(8, ky[3], "Haldane-corrected OR, a different estimator") +
  annotate("segment", x = 1.6, xend = 5.6, y = ky[4], yend = ky[4], colour = DARK, linewidth = LW, arrow = arrow(length = unit(1.5, "mm"), angle = 25, type = "closed")) +
  tx(8, ky[4], "No finite upper bound (OR not finite)")

fr_b <- data.table::copy(FR)[, .(row = seq_len(.N), vkey, status, marker, or, ci_lo, ci_hi, printed_text = gsub("\n", " | ", text), source_file, quantity_ids = ids, ledger_ids = ledger)]
fr_b[, ci_hi_note := ifelse(is.finite(ci_hi), "", "no finite upper bound: drawn as an arrow to the axis end; no point marker")]

# ================================================================== save (Path A F7: one panel, no letter)
af3_save(pb, HB, panels = character(0), panel_map = character(0), frames = list(forest = fr_b))
cat(sprintf("FigureS9: %d rows, canvas %d x %d mm\n", nrow(FR), W, HB))
