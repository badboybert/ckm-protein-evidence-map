# F12h 2026-11-30 (USER): built from P31R_PA_Fig1_f11.R (md5 905c5863) by rp0/f12h_render_2026-11-30.py; 1 edit(s), count asserted:
#   1. Convergent = c("Every internal criterion met;", -> Convergent = c("Every Convergent criterion met;", (x1)
# F11b 2026-11-30 (USER): built from P31R_PA_Fig1_f8r.R (md5 1a1e6b97) by rp0/f11b_fig_labels_2026-11-30.py; 1 edit(s), each applied once:
#   1. list("Checks in independent data", "Figure 2; Table 2") -> list("Checks in other data", "Figure 2; Table 2")
# F8r 2026-11-30 (USER, before F8b): built from P31R_PA_Fig1_r30.R (md5 9b6d66a9) by rp0/f8r_assemble_generators_2026-11-30.py; 7 edit(s), each applied once:
#   1. FU_PTR <- c("Figure 2; Table 2", "Figure 5", "Figure 3a", "Figures 3 and 4") -> FU_PTR <- c("Figure 2; Table 2", "Figure 3", "Figure 4a", "Figures 4 and 5")
#   2. list("East Asian data", "Figure 5"), -> list("East Asian data", "Figure 3"),
#   3. list("Second signal for the same protein", "Figure 3a"), list("TGFB1, PAM, ARG1, DPEP1, UMOD", "Figures 3 and  -> list("Second signal for the same protein", "Figure 4a"), list("TGFB1, PAM, ARG1, DPEP1, UMOD", "Figures 4 and 
#   4. stopifnot(sum(LAB == "Figures 3 and 4") == 1) -> stopifnot(sum(LAB == "Figures 4 and 5") == 1)
#   5. .reg_add("literals", list(text = "4", why = "other: the second figure number of the pointer 'Figures 3 and 4'" -> .reg_add("literals", list(text = "5", why = "other: the second figure number of the pointer 'Figures 4 and 5'"
#   6. anchor = "^Figures 3 and {}$")) -> anchor = "^Figures 4 and {}$"))
#   7. the FGFR4-T2D box (Table 2 and Figure 5 show it) -> the FGFR4-T2D box (Table 2 and Figure 3 show it)
# R30 (2026-11-30): Path A Figure 1 after the co-writer's figure review (cowriter/in/S2_DRAFTS_2026-11-29_FIGURE_REVIEW.md, md5 0df10907,
# accepted by the USER), written by rp0/assemble_pathA_r30_2026-11-30.py from P31R_PA_Fig1.R (md5 cd061bae); 24 edits, each applied exactly once:
#   - A.4: the 'Panel b' pointer and the solid/dashed/italic key removed (legend)
#   - item 2: grading text 'colocalization support and a second-platform check'; Convergent box 'same direction on a second platform'
#   - item 1: signpost 'TGFB1, PAM, ARG1, DPEP1, UMOD', pointer 'Figures 3 and 4' (PAM-T2D is drawn in Figure 3a, TGFB1 in 3b); the word 'Loci:'
#   -   dropped because with PAM the line overran its column by 3 mm (render 1, 30 Nov: 'follow-up column 2 too wide')
#   - A.7: IL6R-CAD label without its number; x title 'PP.H4 under the conservative prior' ('robust at 0.80' to the legend)
#   - nudge: 'BRAP: 5 pairs' raised off its points (1.0 -> 1.6 lanes)
#   - item 3 / A.3: 'Testable' / 'Not testable'; y title 'Instrument on a second platform (deCODE, ARIC)'
#   - A.5 / A.6: all six text blocks and the band counts removed from panel b (legend); double-dagger marks kept
#   - A.8: right-hand labels read the same way as the left axis title (angle 90; already 9 pt, the body size)
#   - A.2 (render 2): letter a 0.5 mm down (its box sat 0.4 mm above the page); the pointer digit 4 claimed as a literal (the gate leaves it unmasked)
# Paper 3.1 Path A -- Figure 1 'Design and the map' (F4, 2026-11-29), assembled by rp0/assemble_pathA_fig1_2026-11-29.py.
# a  the submitted Figure 1 flowchart (scripts/P31R_Fig1.R, md5 536fa97b44508673694f549506be418d) VERBATIM through the grading step; the four follow-up rows, the
#    FGFR4-T2D box and the candidates' dashed connector are replaced by one two-column signpost box with no numbers; the pointer beside
#    the grading step reads 'Panel b'. 5 edits, each applied once.
# b  the submitted panel 2a, the tier map (scripts/P31R_Fig2.R, md5 879c0dd17fc787225b3f15e1f2cb27bb), VERBATIM blocks helpers, reads, a_inv, a_draw, at its rendered height (105.4 mm), tag a -> b;
#    4 registry anchors added (drawn text unchanged).

# Paper 3.1 rewrite (R2) -- Figure 1: design and map overview (S2-D24 redesign, plan FIGURE_MESSAGES_R2 v3 section 1).
# Path A: panel a of two (the tier map is panel b). Run:  Rscript "<archive>/code/R2_rewrite/figures/scripts/P31R_PA_Fig1_r30.R"   (any working directory)
#
# What changed against the R1/3a render (plan section 0 and 1, decisions F4, F6, F8; S2-D24):
#   REMOVED: the 84/10 protein-metabolite row, the ARG1 divergence line ("arginine follows .., T2D follows .."), the renal
#   Fisher p values and "as at UMOD", the "6 of 6 concordant" line and the post hoc 22/23 line, the 248/177/160 pool chain.
#   ADDED:   the corroboration row (L985, three pairs), the FGFR4-T2D provenance box, tier definitions inside the tier boxes
#   with the Convergent names beside them (F6; names are in the body, never in a title), one compact key inside the graphic.
#
# SOURCES. The approved source manifest (registry/APPROVED_SOURCE_MANIFEST.tsv) lists exactly two sources for this figure:
#   (1) the claims ledger (printed numbers, read with p31r_ledger at the point of printing, pinned by id); and
#   (2) the tiered pair table, copy B (md5 31576d12...), for the tier counts, the significance classes and the Convergent names.
# Nothing else is opened. The R1 script re-derived ~40 counts from raw V4 files that the manifest does not list (G12 would
# fail them), so those counts are now LEDGER-ONLY (led(..., lo = TRUE), PIPE status); the counts the tiered table can
# re-derive (81, 62, 3/45/33, 41, 80, DPEP1-AF, Convergent names, the eight outcomes) are still checked against the ledger.
# Every printed NAME that states a result (Convergent pairs, the pair that is not FDR-significant, the corroborated pairs and
# the one among them outside the 81) is built from data or the ledger and re-read from the DRAWN labels by the label audit.
# Layout is in millimetres on a 170 x H mm canvas (1 data unit = 1 mm); every text line is checked to fit its box.

.args <- commandArgs(trailingOnly = FALSE)
.me <- normalizePath(sub("^--file=", "", .args[grepl("^--file=", .args)]), winslash = "/")
source(file.path(dirname(.me), "P31R_fig_common.R"))
suppressPackageStartupMessages(library(systemfonts))
FIG <- "Figure_1"

# ---------------------------------------------------------------------------------------------------------------
# 0. Ledger access that registers what it prints
# ---------------------------------------------------------------------------------------------------------------
REG <- new.env(); REG$e <- list()
# led(): fetch ONE ledger element, format it, record {text, id, idx, anchor, pct} for the registry, return the text.
# Call it only where the returned string is drawn (each call = one drawn occurrence; counts are tallied from the calls).
# EVERY call carries an anchor (a regex with {} for the number, matched against the drawn line), so the registry is
# positional: the gate's G7 then fails a number printed in another number's place, not only a wrong value.
# A printed COUNT passes `check` (its value re-derived from the tiered table) or says lo = TRUE (LEDGER-ONLY: no approved
# file re-derives it for this figure). Only the analysis thresholds read from the ledger (THRESH) print without either.
THRESH <- c("L236", "L237", "L238", "L239")
led <- function(id, idx = NULL, anchor, fmt = p31r_num, pct = FALSE, check = NULL, lo = FALSE) {
  if (missing(anchor) || !grepl("{}", anchor, fixed = TRUE)) stop("led(", id, "): an anchor with {} is required")
  v <- p31r_ledger(id, idx)
  if (is.null(check) && !lo && !(id %in% THRESH)) stop("led(", id, "): a printed count needs check = <its re-derived value> or lo = TRUE")
  if (!is.null(check) && !isTRUE(all.equal(as.numeric(v), as.numeric(check)))) stop(sprintf("led(%s, %s): ledger %s != re-derived %s", id, format(idx), format(v), format(check)))
  s <- fmt(v)
  e <- list(text = s, id = id)
  if (!is.null(idx)) e$idx <- idx
  e$anchor <- anchor
  if (pct) e$pct <- TRUE
  REG$e[[length(REG$e) + 1]] <- e
  s
}
f2 <- function(v) sprintf("%.2f", v)                                   # thresholds printed to two decimals
fpct <- function(v) sprintf("%d%%", as.integer(round(100 * v)))         # a ledger fraction printed as a percentage
EN <- "–"; GE <- "≥"; TIMES <- "×"
`%||%` <- function(a, b) if (is.null(a)) b else a
en <- function(x) gsub("-", EN, x, fixed = TRUE)                        # PROTEIN-OUTCOME -> PROTEIN–OUTCOME

# ---------------------------------------------------------------------------------------------------------------
# 1. Re-derive what the tiered table can derive and assert it equals the ledger
# ---------------------------------------------------------------------------------------------------------------
F_TIER <- file.path(V3_ROOT, "v3.2/_engine_root/results/repro_phase1_hg38/_fig_results/phase4_annotation/table_s_pair_evidence_tiered.csv")
ti <- p31r_read(F_TIER)                                                  # canonical copy B (SOURCE_RECONCILIATION_tiered_table.md)
stopifnot(!anyDuplicated(ti[, .(gene, outcome)]))
ti_pairs <- paste(ti$gene, ti$outcome, sep = "-")
tiers <- table(ti$evidence_tier); sig <- table(ti$mr_sig_class)
CONV <- ti[evidence_tier == "Convergent"][order(gene)]
CONV_PAIRS <- paste(CONV$gene, CONV$outcome, sep = "-")
NOTFDR <- ti[mr_sig_class == "Suggestive"]
chk <- list(
  L010 = c(nrow(ti), p31r_ledger("L010")), L011 = c(uniqueN(ti$gene), p31r_ledger("L011")), L012 = c(sig[["Bonferroni"]], p31r_ledger("L012")),
  L014c = c(tiers[["Convergent"]], p31r_ledger("L014", "Convergent")), L014s = c(tiers[["Supported"]], p31r_ledger("L014", "Supported")),
  L014f = c(tiers[["Flagged"]], p31r_ledger("L014", "Flagged")),
  L959b = c(sig[["Bonferroni"]], p31r_ledger("L959", 1L)), L959f = c(sig[["Bonferroni"]] + sig[["FDR"]], p31r_ledger("L959", 5L)),
  L959n = c(nrow(ti), p31r_ledger("L959", 6L)),
  L002 = c(uniqueN(ti$outcome), p31r_ledger("L002")))                    # the 81 span all eight outcomes (Results map)
bad <- names(chk)[vapply(chk, function(v) !isTRUE(all.equal(as.numeric(v[[1]]), as.numeric(v[[2]]))), logical(1))]
if (length(bad)) stop("re-derived count != ledger: ", paste(sprintf("%s (%s vs %s)", bad, sapply(chk[bad], `[[`, 1), sapply(chk[bad], `[[`, 2)), collapse = "; "))
stopifnot(identical(p31r_ledger("L959", 4L), paste(NOTFDR$gene, NOTFDR$outcome, sep = "-")), nrow(NOTFDR) == 1,
          setequal(unlist(p31r_ledger("L015")), CONV_PAIRS))               # the Convergent names printed beside the tier definition
# the corroborated pairs (L985): all three are pairs selected in advance; two are among the 81, the third (FGFR4-T2D) is not
CORR <- unlist(p31r_ledger("L985", "pairs")); stopifnot(length(CORR) == p31r_ledger("L985", "n"), !anyDuplicated(CORR))
OFF_PAIR <- CORR[!CORR %in% ti_pairs]; stopifnot(length(OFF_PAIR) == 1, OFF_PAIR == "FGFR4-T2D")
message("Figure 1: ", length(chk) + 4, " tier-table checks equal the ledger")

# ---------------------------------------------------------------------------------------------------------------
# 2. Layout (mm from the TOP; converted to plot y = H - y at draw time)
# ---------------------------------------------------------------------------------------------------------------
PITCH <- 3.0; PADV <- 1.2; PADH <- 1.5
X0 <- 26; X1 <- 110; XC <- (X0 + X1) / 2           # main column
XR <- 163.5; XLANE <- 167.5                        # right edge of the right-hand boxes and rows; lane for the candidate connector
COL_SET <- c(fill = "white", border = "grey30")     # a set of combinations / associations / pairs (colour is kept for the tiers)
TIP <- 0.3                                          # a closed mitred head overshoots its end point by ~0.35 mm: stop short of a border
boxes <- list(); texts <- list(); segs <- list()
tw <- function(s, face) {                            # string width in mm (systemfonts, Arial, 7 pt)
  string_width(s, family = BASE_FONT, size = ANNOT_PT, res = 72, bold = face %in% c("bold", "bold.italic"),
               italic = face %in% c("italic", "bold.italic")) / 72 * 25.4
}
hbox <- function(n) n * PITCH + 2 * PADV
add_text <- function(x, ytop, lab, face = "plain", hjust = 0.5, col = "grey10", box = NULL) {
  texts[[length(texts) + 1]] <<- data.frame(x = x, y = ytop, label = lab, face = face, hjust = hjust, col = col, box = if (is.null(box)) NA else box)
}
add_box <- function(id, x0, x1, y0, lines, faces = c("bold", rep("plain", length(lines) - 1)), fill = COL_SET[["fill"]],
                    border = COL_SET[["border"]], lty = "solid", h = hbox(length(lines)), hjust = 0.5, lwd = 0.4, top = FALSE) {
  boxes[[id]] <<- data.frame(id = id, x0 = x0, x1 = x1, y0 = y0, y1 = y0 + h, fill = fill, border = border, lty = lty, lwd = lwd)
  w <- tw(lines, faces)
  if (any(w + 2 * PADH > x1 - x0 + 1e-9)) stop(sprintf("box %s: line '%s' needs %.1f mm, box is %.1f mm", id, lines[which.max(w)], max(w) + 2 * PADH, x1 - x0))
  y_first <- if (top) y0 + PADV + PITCH / 2 else y0 + (h - length(lines) * PITCH) / 2 + PITCH / 2
  x <- if (hjust == 0.5) (x0 + x1) / 2 else x0 + PADH
  for (i in seq_along(lines)) add_text(x, y_first + (i - 1) * PITCH, lines[i], faces[i], hjust, box = id)
  invisible(boxes[[id]])
}
arrow_v <- function(x, ya, yb, lty = "solid") segs[[length(segs) + 1]] <<- data.frame(x = x, y = ya, xend = x, yend = yb, lty = lty, arrow = TRUE)
seg <- function(x, y, xend, yend, lty = "solid", arrow = TRUE) segs[[length(segs) + 1]] <<- data.frame(x = x, y = y, xend = xend, yend = yend, lty = lty, arrow = arrow)

# --- inputs (two sources joined into the test family)
OUT_FG <- c("CAD", "HF", "AF", "T2D", "NAFLD"); OUT_MS <- "stroke"; OUT_CK <- c("eGFR", "CKD")   # Methods, outcomes sentence
stopifnot(setequal(c(OUT_FG, "Stroke", OUT_CK), unique(ti$outcome)))                           # the typed names are the 81's eight outcomes
s_prot1 <- led("L001", anchor = "^{} proteins with a cis-pQTL instrument$", lo = TRUE)
y <- 2
add_box("prot", X0, 96, y, c(sprintf("%s proteins with a cis-pQTL instrument", s_prot1), "UK Biobank Pharma Proteomics Project", "Olink Explore, European ancestry"))
add_box("out", 102, XR, y, c(sprintf("%s UK Biobank-free outcome GWAS", led("L002", anchor = "^{} UK Biobank-free outcome GWAS$", check = uniqueN(ti$outcome))),
                             sprintf("FinnGen: %s", paste(OUT_FG, collapse = ", ")),
                             sprintf("MEGASTROKE: %s; CKDGen: %s", OUT_MS, paste(OUT_CK, collapse = ", "))))
y_in_end <- y + hbox(3)
y_join <- y_in_end + 2.5; y <- y_in_end + 6
seg((X0 + 96) / 2, y_in_end, (X0 + 96) / 2, y_join, arrow = FALSE); seg((102 + XR) / 2, y_in_end, (102 + XR) / 2, y_join, arrow = FALSE)
seg((X0 + 96) / 2, y_join, (102 + XR) / 2, y_join, arrow = FALSE); arrow_v(XC, y_join, y)
# --- screen
add_box("fam", X0, X1, y, c(sprintf("%s protein%soutcome combinations", led("L003", anchor = "^{} protein–outcome combinations$", lo = TRUE), EN),
                            sprintf("%s proteins %s %s outcomes: the multiple-testing family", led("L001", anchor = "^{} proteins × [0-9]+ outcomes", lo = TRUE), TIMES, led("L002", anchor = "proteins × {} outcomes: the multiple-testing family$", check = uniqueN(ti$outcome)))))
y_scr0 <- y; y <- y + hbox(2); arrow_v(XC, y, y + 4); y <- y + 4
add_box("test", X0, X1, y, c(sprintf("%s testable", led("L004", anchor = "^{} testable$", lo = TRUE)), "instrument available in the outcome GWAS"))
y <- y + hbox(2); arrow_v(XC, y, y + 5)
add_text(XC + 2, y + 2.5, "two-sample Mendelian randomization", "italic", 0, "grey25")
y <- y + 5
add_box("nom", X0, X1, y, c(sprintf("%s nominal associations (p < %s)", led("L006", anchor = "^{} nominal associations", lo = TRUE), led("L238", anchor = "nominal associations \\(p < {}\\)$", fmt = f2)),
                            sprintf("%s study-wide (Bonferroni); %s at %s FDR", led("L007", anchor = "^{} study-wide \\(Bonferroni\\); ", lo = TRUE), led("L008", anchor = "\\(Bonferroni\\); {} at ", lo = TRUE),
                                    led("L239", anchor = "\\(Bonferroni\\); [0-9]+ at {} FDR$", fmt = fpct, pct = TRUE))))
y_nom <- y; y <- y + hbox(2); y_scr1 <- y
# --- colocalization step, with the multi-signal candidates beside it
Y_ARR <- 10
arrow_v(XC, y, y + Y_ARR)
add_text(XC + 2, y + Y_ARR / 2 - PITCH / 2, "Colocalization (coloc.abf):", "italic", 0, "grey25")
add_text(XC + 2, y + Y_ARR / 2 + PITCH / 2, sprintf("PP.H4 %s %s and PP.H4/PP.H3 %s %s", GE, led("L236", anchor = "^PP.H4 ≥ {} and PP.H4/PP.H3", fmt = f2), GE, led("L237", anchor = "and PP.H4/PP.H3 ≥ {}$")), "italic", 0, "grey25")
# the 16 multi-signal candidates: outside the 81, entered by the kidney row (dashed connector, right-hand lane)
cand <- c(sprintf("%s multi-signal candidates", led("L222", 1L, anchor = "^{} multi-signal candidates$", lo = TRUE)),
          "FDR-significant pairs that failed",
          sprintf("coloc.abf but reached PP.H4 %s %s", GE, led("L236", anchor = "coloc.abf but reached PP.H4 ≥ {}$", fmt = f2)),
          "in multi-signal fine-mapping;",
          sprintf("outside the %s graded pairs", led("L010", anchor = "^outside the {} graded pairs$", check = nrow(ti))))
X_CAND <- 114
add_box("cand", X_CAND, XR, y_nom - 1, cand, faces = c("bold", rep("plain", 4)), fill = "white", border = "grey40", lty = "22")
y_fdrline <- y_nom + (hbox(2) - 2 * PITCH) / 2 + PITCH / 2 + PITCH                       # centre of the nominal box's FDR line
seg(X1, y_fdrline, X_CAND - TIP, y_fdrline, lty = "22")                                  # the candidates come from (a subset of) the FDR set
y_cand_mid <- y_nom - 1 + hbox(length(cand)) / 2
# --- R30 (A.4): the box-style key (solid, dashed, italic) moved to the legend
y <- y + Y_ARR
add_box("pairs", X0, X1, y, c(sprintf("%s colocalization-supported pairs over %s proteins", led("L010", anchor = "^{} colocalization-supported pairs over", check = nrow(ti)), led("L011", anchor = "colocalization-supported pairs over {} proteins$", check = uniqueN(ti$gene))),
                              sprintf("%s study-wide; %s at %s FDR (all but %s)", led("L959", 1L, anchor = "^{} study-wide; ", check = sig[["Bonferroni"]]), led("L959", 5L, anchor = "study-wide; {} at ", check = sig[["Bonferroni"]] + sig[["FDR"]]),
                                      led("L239", anchor = "study-wide; [0-9]+ at {} FDR \\(all but", fmt = fpct, pct = TRUE), en(p31r_ledger("L959", 4L)))))
y_col0 <- y_scr1; y <- y + hbox(2); y_col1 <- y
# --- grading: tier boxes carry the definitions; the Convergent names sit beside the Convergent definition (F6)
Y_GR <- Y_ARR + 1; y_bar <- y + Y_GR - 2.5
seg(XC, y, XC, y_bar, arrow = FALSE)                                                     # from the pairs box to the bar over the tiers
add_text(XC + 2, y + (Y_GR - 2.5) / 2 - PITCH / 2, "Graded on colocalization support and", "italic", 0, "grey25")
add_text(XC + 2, y + (Y_GR - 2.5) / 2 + PITCH / 2, "a second-platform check (deCODE, ARIC)", "italic", 0, "grey25")
y <- y + Y_GR + 0.5
tint <- function(col, f) { m <- grDevices::col2rgb(col) / 255; grDevices::rgb(t(1 - (1 - m) * f)) }
TIERS <- c("Convergent", "Supported", "Flagged")
TW <- c(Convergent = 50, Supported = 38, Flagged = 38); GAPT <- 2
TXA <- X0 + c(0, cumsum(TW + GAPT))[1:3]; TXC <- TXA + TW / 2
tier_lines <- list(
  Convergent = c("Every Convergent criterion met;", "same direction on a second", "platform; no weakness", paste(en(CONV_PAIRS), collapse = ", ")),
  Supported  = c("All remaining pairs:", "no weakness found"),
  Flagged    = c("At least one weakness in", "colocalization, corroboration", "or direction"))
H_TIER <- hbox(max(lengths(tier_lines)) + 1)
for (i in seq_along(TIERS)) {
  t_ <- TIERS[i]
  add_box(paste0("tier_", t_), TXA[i], TXA[i] + TW[[t_]], y, c(sprintf("%s %s", led("L014", t_, anchor = paste0("^{} ", t_, "$"), check = tiers[[t_]]), t_), tier_lines[[t_]]),
          faces = c("bold", rep("plain", length(tier_lines[[t_]]))), fill = tint(PAL_TIER[[t_]], 0.22), border = PAL_TIER[[t_]], lwd = 0.8, h = H_TIER, top = TRUE)
}
seg(TXC[1], y_bar, TXC[3], y_bar, arrow = FALSE)
for (xc in TXC) arrow_v(xc, y_bar, y + 0.0)
y_gr0 <- y_col1; y <- y + H_TIER; y_gr1 <- y
# --- follow-up (Path A F4): ONE signpost box in two columns, naming where each follow-up analysis is shown. Its counts are printed in
# those figures and in Table 2, not here, so no number on this figure has a second copy. Gone from the submitted figure: the four follow-up
# rows, the FGFR4-T2D box (Table 2 and Figure 3 show it) and the dashed connector from the multi-signal candidates to the kidney row (the
# candidates are listed in the Supplemental Material).
for (xc in TXC) seg(xc, y, xc, y + 2, arrow = FALSE)
seg(TXC[1], y + 2, TXC[3], y + 2, arrow = FALSE)
GAP_FU <- 5.5
arrow_v(XC, y + 2, y + GAP_FU); y <- y + GAP_FU
y_fu0 <- y
FU_PTR <- c("Figure 2; Table 2", "Figure 3", "Figure 4a", "Figures 4 and 5")    # every pointer drawn (checked by the label audit)
FU <- list(list("Checks in other data", "Figure 2; Table 2"), list("East Asian data", "Figure 3"),
           list("Second signal for the same protein", "Figure 4a"), list("TGFB1, PAM, ARG1, DPEP1, UMOD", "Figures 4 and 5"))
stopifnot(setequal(vapply(FU, `[[`, "", 2), FU_PTR))
fh <- hbox(2); XM <- (X0 + XR) / 2
boxes[["fu"]] <- data.frame(id = "fu", x0 = X0, x1 = XR, y0 = y, y1 = y + fh, fill = "white", border = COL_SET[["border"]], lty = "solid", lwd = 0.4)
seg(XM, y + 1, XM, y + fh - 1, arrow = FALSE)                                             # column divider
for (cl in 1:2) {
  ks <- c(cl, cl + 2); cx0 <- if (cl == 1) X0 else XM; cx1 <- if (cl == 1) XM else XR
  px <- cx0 + PADH + max(tw(vapply(FU[ks], `[[`, "", 1), "plain")) + 3                      # pointers in a column, left-aligned after the widest name
  if (px + max(tw(vapply(FU[ks], `[[`, "", 2), "bold")) > cx1 - PADH) stop("follow-up column ", cl, " too wide")
  for (j in 1:2) {
    f <- FU[[ks[j]]]; yk <- y + PADV + PITCH / 2 + (j - 1) * PITCH
    add_text(cx0 + PADH, yk, f[[1]], "plain", 0, box = "fu")
    add_text(px, yk, f[[2]], "bold", 0, box = "fu")
  }
}
y <- y + fh; y_fu1 <- y
H <- ceiling(y_fu1 + 2)                                                                  # page height follows the layout
stopifnot(H <= FIG_HMAX_MM)
# --- stage labels down the left margin, each with a bracket spanning its rows
stages <- data.frame(label = c("Inputs", "Screen", "Colocalization", "Grading", "Follow-up"),
                     y0 = c(2, y_scr0, y_col0, y_gr0, y_fu0), y1 = c(y_in_end, y_scr1, y_col1, y_gr1, y_fu1))
stopifnot(max(tw(stages$label, "bold")) < 21.5 - 1.5)

# ---------------------------------------------------------------------------------------------------------------
# 3. Label audit: re-read the DRAWN labels and check every result-bearing word against the data
# ---------------------------------------------------------------------------------------------------------------
TX <- do.call(rbind, texts)
LAB <- TX$label
one <- function(rx) {
  h <- regmatches(LAB, regexec(rx, LAB, perl = TRUE)); h <- h[lengths(h) > 0]
  if (length(h) != 1) stop("label audit: /", rx, "/ matched ", length(h), " drawn lines (want 1)")
  h[[1]][-1]
}
PR <- "([A-Z][A-Z0-9]*)–([A-Za-z0-9]+)"                                                   # a printed PROTEIN–OUTCOME pair
# Path A F4: the corroborated-pairs row and the FGFR4-T2D box are gone (Table 2 and Figure 5 show them): neither may be drawn, and the
# pointers drawn are exactly FU_PTR, each once
PTR <- LAB[grepl("^(Figures? |Panel )", LAB)]
stopifnot(!any(grepl(paste0(PR, ".*\\(in East Asians\\)$"), LAB)), !any(grepl(paste0("^", PR, "$"), LAB)),
          length(PTR) == length(FU_PTR), setequal(PTR, FU_PTR))
a <- one(paste0("^", PR, ", ", PR, ", ", PR, "$"))                                         # the Convergent names beside the definition
stopifnot(setequal(paste(a[c(1, 3, 5)], a[c(2, 4, 6)], sep = "-"), CONV_PAIRS), setequal(CONV_PAIRS, unlist(p31r_ledger("L015"))))
a <- one(paste0("\\(all but ", PR, "\\)$"))
stopifnot(paste(a[1], a[2], sep = "-") == paste(NOTFDR$gene, NOTFDR$outcome, sep = "-"))
a <- list(FinnGen = strsplit(one("^FinnGen: (.+)$"), ", ")[[1]], MEGASTROKE = one("^MEGASTROKE: ([^;]+); CKDGen: .+$"), CKDGen = strsplit(one("^MEGASTROKE: .+; CKDGen: (.+)$"), ", ")[[1]])
stopifnot(!anyDuplicated(unlist(a)), setequal(unlist(a), c(OUT_FG, OUT_MS, OUT_CK)), length(unlist(a)) == p31r_ledger("L002"))
for (t_ in TIERS) one(sprintf("^[0-9]+ %s$", t_))
# words that must not appear on this figure (plan section 1, 'Must not show or imply'; S2-D24)
bad_w <- grep("replicat|validat|enrich|over-represent|diverg|follows|Fisher|concordant|Highest|screen: |\\b84\\b|as at UMOD|robust", LAB, ignore.case = TRUE, value = TRUE)
if (length(bad_w)) stop("label audit: removed wording is back: ", paste(bad_w, collapse = " | "))

# registry: merge identical calls; count = number of calls (= drawn occurrences). Cross-checks against the DRAWN labels
# (the generator's own text, not the PDF): (i) each entry's anchor, with its number, matches exactly `count` drawn lines;
# (ii) the drawn labels hold exactly as many numbers as led() calls, once gene-like tokens (T2D, PP.H4, ARG1), figure and
# table pointers are masked, so no number reaches the page without passing through led()
key <- vapply(REG$e, function(e) paste(e$text, e$id %||% "", paste(e$idx, collapse = "/"), e$anchor, isTRUE(e$pct), sep = "|"), character(1))
REGL <- lapply(unique(key), function(k) { e <- REG$e[[match(k, key)]]; n <- sum(key == k); if (n > 1) e$count <- n; e })
for (e in REGL) {
  rx <- gsub("{}", gsub("([.()+?*^$|\\[\\]])", "\\\\\\1", e$text), e$anchor, fixed = TRUE)
  hits <- sum(lengths(regmatches(LAB, gregexpr(rx, LAB, perl = TRUE))))
  if (hits != (e$count %||% 1L)) stop(sprintf("registry/label mismatch for '%s' (%s, anchor %s): drawn %d, registered %d", e$text, e$id, e$anchor, hits, e$count %||% 1L))
}
mlab <- gsub("Tables? [0-9]+", " ", gsub("\\b[A-Za-z]+[0-9][A-Za-z0-9]*\\b", " ", LAB[!grepl("^Figures? ", LAB)], perl = TRUE))
n_drawn <- sum(lengths(regmatches(mlab, gregexpr("(?<![A-Za-z0-9.,])[0-9](?:[0-9]{0,2}(?:,[0-9]{3})+|[0-9]*)(?:\\.[0-9]+)?%?", mlab, perl = TRUE))))
if (n_drawn != length(REG$e)) stop("drawn labels hold ", n_drawn, " numbers but led() printed ", length(REG$e), ": a number was typed")
message("Figure 1: label audit passed; ", length(REGL), " registry entries (", length(REG$e), " printed numbers)")

# ---------------------------------------------------------------------------------------------------------------
# 4. Draw
# ---------------------------------------------------------------------------------------------------------------
B <- do.call(rbind, boxes); SG <- do.call(rbind, segs)
# a DASHED arrow is drawn as a dashed shaft that stops inside the head plus a short SOLID segment carrying the head:
# linetype applies to a closed head's outline too, which drew ragged dashed heads (3a re-verification regression)
HEAD_IN <- 1.0
dh <- SG$arrow & SG$lty != "solid"
if (any(dh)) {
  d <- SG[dh, ]; L_ <- sqrt((d$xend - d$x)^2 + (d$yend - d$y)^2); ux <- (d$xend - d$x) / L_; uy <- (d$yend - d$y) / L_
  stopifnot(all(L_ > 2 * HEAD_IN))
  shaft <- transform(d, xend = xend - HEAD_IN * ux, yend = yend - HEAD_IN * uy, arrow = FALSE)
  head <- transform(d, x = xend - HEAD_IN * ux, y = yend - HEAD_IN * uy, lty = "solid", arrow = TRUE)
  SG <- rbind(SG[!dh, ], shaft, head)
}
B$ya <- H - B$y1; B$yb <- H - B$y0
TX$yp <- H - TX$y
SG$yp <- H - SG$y; SG$yendp <- H - SG$yend
ST <- stages; ST$ya <- H - ST$y1; ST$yb <- H - ST$y0; ST$ym <- (ST$ya + ST$yb) / 2

p <- ggplot() +
  geom_segment(data = ST, aes(x = 22.5, xend = 22.5, y = ya + 0.6, yend = yb - 0.6), colour = "grey70", linewidth = 0.6) +
  geom_text(data = ST, aes(x = 21, y = ym, label = label), hjust = 1, size = ANNOT, family = BASE_FONT, fontface = "bold", colour = "grey35") +
  geom_rect(data = B, aes(xmin = x0, xmax = x1, ymin = ya, ymax = yb, linetype = I(lty), linewidth = I(lwd)),
            fill = B$fill, colour = B$border) +
  geom_segment(data = SG[!SG$arrow, ], aes(x = x, y = yp, xend = xend, yend = yendp, linetype = I(lty)),
               colour = "grey35", linewidth = 0.4, lineend = "square") +
  geom_segment(data = SG[SG$arrow, ], aes(x = x, y = yp, xend = xend, yend = yendp),
               colour = "grey35", linewidth = 0.4, linetype = "solid",
               arrow = arrow(length = unit(1.4, "mm"), type = "closed", angle = 25), linejoin = "mitre") +
  geom_text(data = TX, aes(x = x, y = yp, label = label, fontface = face, hjust = hjust), colour = TX$col,
            size = ANNOT, family = BASE_FONT, vjust = 0.5, lineheight = 1) +
  scale_x_continuous(limits = c(0, 170), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, H), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 170), ylim = c(0, H), expand = FALSE, clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_p31r() +
  theme(axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(), axis.title.x = element_blank(), axis.title.y = element_blank(),
        axis.ticks.length = unit(0, "pt"), panel.grid = element_blank(), panel.border = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA), plot.background = element_rect(fill = "white", colour = NA),
        legend.position = "none", plot.margin = margin(0, 0, 0, 0))

# (Path A F4) the flowchart is panel a: it is composed with panel b and saved at the end; its registry entries (REGL) are merged there


# ################################################################## Path A F4: panel b = submitted panel 2a (P31R_Fig2.R blocks)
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

TIER_F  <- file.path(V3_ROOT, "v3.2/_engine_root/results/repro_phase1_hg38/_fig_results/phase4_annotation/table_s_pair_evidence_tiered.csv")   # canonical copy B
W2_F    <- file.path(V3_ROOT, "R1_stage1/S1R1_R2_02_tgfb1/results.tsv")
W4B_F   <- file.path(V3_ROOT, "R1_stage1/S1R1_R2_04b_arg1sets/results.tsv")
pe   <- p31r_read(TIER_F)
w2   <- p31r_read(W2_F, sep = "\t", colClasses = "character")
w4b  <- p31r_read(W4B_F, sep = "\t", colClasses = "character")
qrow <- function(d, id) { r <- d[quantity_id == id]; if (nrow(r) != 1) stop("quantity id not found exactly once: ", id); r }
qv   <- function(d, id, col = "value") as.numeric(qrow(d, id)[[col]])

# ---------------------------------------------------------------- panel a invariants: what is plotted must reproduce the ledger
stopifnot(nrow(pe) == num("L010"), !anyDuplicated(pe[, .(gene, outcome)]), uniqueN(pe$gene) == num("L011"),
          uniqueN(pe$outcome) == num("L002"), !anyNA(pe$PP.H4_p12_1e6))
p6 <- pe$PP.H4_p12_1e6
TH_HI <- num("L236")   # 0.80: robust to the conservative prior = PP.H4 stays at the colocalization rule's minimum (Methods)
TH_LO <- 0.5           # one half (Results "fell below one half"); never printed, pinned by the L016 counts below
stopifnot(TH_HI == 0.8, sum(p6 >= TH_HI) == num("L016", "robust"), sum(p6 >= TH_LO & p6 < TH_HI) == num("L016", "atten"),
          sum(p6 < TH_LO) == num("L016", "fragile"))
tc <- table(pe$evidence_tier)
stopifnot(tc[["Convergent"]] == num("L014", "Convergent"), tc[["Supported"]] == num("L014", "Supported"), tc[["Flagged"]] == num("L014", "Flagged"))
stopifnot(identical(sort(paste0(pe[evidence_tier == "Convergent"]$gene, "-", pe[evidence_tier == "Convergent"]$outcome)), unlist(p31r_ledger("L015"))))
OUT_ORD <- c("T2D", "eGFR", "AF", "CAD", "HF", "Stroke", "CKD", "NAFLD")
OUT_LAB <- c(T2D = "T2D", eGFR = "eGFR", AF = "AF", CAD = "CAD", HF = "HF", Stroke = "stroke", CKD = "CKD", NAFLD = "NAFLD")
oc_n <- table(pe$outcome)
stopifnot(setequal(names(oc_n), OUT_ORD), all(diff(as.integer(oc_n[OUT_ORD])) <= 0))
for (o in OUT_ORD) stopifnot(oc_n[[o]] == num("L013", o))
xc <- table(pe$crossplatform_class)
ROWS <- data.table(
  cls = c("concordant", "discordant", "conflicting", "not assayed (panel gap)", "not evaluable (weak instrument)", "no usable variant",
          "assay discordant (within platform)"),
  lab = c("Same direction", "Opposite direction", "Cohorts disagree", "Not assayed", "Weak instrument", "No usable variant", "Assays disagree"),
  grp = c(rep("ev", 3), rep("ne", 4)),
  lid = c("L034", "L034", "L034", "L259", "L259", "L259", "L259"), lix = c(1, 2, 3, 3, 4, 5, 6))
stopifnot(setequal(names(xc), ROWS$cls))
for (i in seq_len(nrow(ROWS))) stopifnot(xc[[ROWS$cls[i]]] == num(ROWS$lid[i], ROWS$lix[i]))
stopifnot(sum(xc[ROWS[grp == "ev"]$cls]) == num("L259", 1), sum(xc[ROWS[grp == "ne"]$cls]) == num("L259", 2))
stopifnot(all(pe[PP.H4_p12_1e6 < TH_LO]$evidence_tier == "Flagged"))
L024 <- unlist(p31r_ledger("L024", "pairs"))
stopifnot(sum(startsWith(L024, "BRAP-")) == num("L024", "BRAP"), sum(startsWith(L024, "CCND2-")) == num("L024", "CCND2"),
          nrow(pe[gene == "BRAP"]) == num("L024", "BRAP"), nrow(pe[gene == "CCND2"]) == num("L024", "CCND2"),
          uniqueN(pe[gene %in% c("BRAP", "CCND2")]$crossplatform_class) == 1,
          uniqueN(pe[gene == "BRAP"]$lead_snps) == 1, uniqueN(pe[gene == "CCND2"]$lead_snps) == 1)
# Supported pairs with no evaluable arm (L226 elements 1-2): 35 of the 45; the lower block holds them
sup_ne <- pe[evidence_tier == "Supported" & crossplatform_class %in% ROWS[grp == "ne"]$cls]
stopifnot(nrow(sup_ne) == num("L226", 1), sum(pe$evidence_tier == "Supported") == num("L226", 2))
# core-complete (all core criteria): 16 = 3 Convergent + 11 Supported (no evaluable arm) + 2 Flagged (L962 core_complete)
cc <- pe[core_complete == TRUE | core_complete == "True" | core_complete == "TRUE" | core_complete == 1]
stopifnot(nrow(cc) == num("L962", c("core_complete", "core")), sum(cc$evidence_tier == "Convergent") == num("L962", c("core_complete", "convergent")),
          sum(cc$evidence_tier == "Supported") == num("L962", c("core_complete", "supported_no_arm")),
          sum(cc$evidence_tier == "Flagged") == num("L962", c("core_complete", "flagged")),
          all(cc[evidence_tier == "Supported"]$crossplatform_class %in% ROWS[grp == "ne"]$cls))
# LD admissibility (Rule 3(i)): computed for 2 of the 81 pairs; both are Supported and inadmissible (stored s above the limit)
S_LIM <- num("L923")
s_tg <- qv(w2, "S2.susie.protein.s_max"); s_ag <- qv(w4b, "S4.s.max.ARG1_T2D")
stopifnot(abs(s_tg - num("L726")) < 1e-9, abs(s_ag - num("L820")) < 1e-9, s_tg > S_LIM, s_ag > S_LIM, S_LIM == 0.1,
          num("L964", "assessed") == 2, num("L964", "not_assessed") == 79, num("L964", "n_pairs") == num("L010"),
          all(pe[(gene == "TGFB1" & outcome == "CAD") | (gene == "ARG1" & outcome == "T2D")]$evidence_tier == "Supported"))
INADM <- c(paste0("TGFB1", EN, "CAD"), paste0("ARG1", EN, "T2D"))

# ================================================================== panel a: evidence map (as before, plus the S2-D24 notes and marks)
DX <- 0.024
lane_of <- function(x, lanes) {
  off <- rep(NA_real_, length(x)); used <- vector("list", length(lanes))
  for (i in order(x)) for (l in seq_along(lanes)) {
    if (all(abs(used[[l]] - x[i]) >= DX)) { used[[l]] <- c(used[[l]], x[i]); off[i] <- lanes[l]; break }
  }
  if (anyNA(off)) stop("lane overflow")
  off
}
a <- copy(pe)[, x := PP.H4_p12_1e6]
a[, pair := paste0(gene, EN, outcome)]
a[, locus := fifelse(gene %in% c("BRAP", "CCND2"), gene, "")]
a <- merge(a, ROWS[, .(crossplatform_class = cls, lab, grp)], by = "crossplatform_class")
LABPOS <- data.table(pair = paste0(c("ARG1", "IL6R", "PAM", "RAD23B", "PCSK9", "TGFB1"), EN, c("T2D", "CAD", "T2D", "T2D", "CAD", "CAD")),
                     tier = c(1, 1, 1, 2, 2, 1), hj = c(0.5, 1, 0.5, 1, 1, 1), dxl = c(0, 0.006, 0, 0.008, 0.012, 0.037))
stopifnot(all(LABPOS$pair %in% a$pair), all(a[evidence_tier == "Convergent"]$pair %in% LABPOS$pair), all(INADM %in% LABPOS$pair))
IL6R_X <- a[pair == paste0("IL6R", EN, "CAD")]$x
stopifnot(abs(IL6R_X - num("L204", 3)) < 5e-4, IL6R_X < TH_HI)
ON_HI <- a[abs(x - TH_HI) < DX / 2]
stopifnot(nrow(ON_HI) >= 1, all(ON_HI$x < TH_HI), paste0("FN1", EN, "CAD") %in% ON_HI$pair)
LABPOS[, txt := pair]
LABPOS[pair %in% INADM, txt := paste0(pair, "‡")]               # LD-admissibility mark: a glyph plus a key entry, not a hue
a[, labelled := pair %in% LABPOS$pair]
a[, `:=`(off = NA_real_, y = NA_real_)]
LOC_UP <- 1.1
a[locus != "", loff := { o <- order(x); r <- numeric(.N); last <- -Inf
  for (j in o) { if (x[j] - last < DX) r[j] <- LOC_UP else last <- x[j] }; r }, by = locus]
stopifnot(a[locus != "" & loff > 0, .N] == 1, a[locus != "" & loff > 0]$pair == paste0("BRAP", EN, "Stroke"))
SUMM_LANES <- 1.6
TIERH <- 1.6                                   # lane units between label tiers (a 7-pt label box is about 1.2 lanes high at this panel height)
ytab <- data.table()
ycur <- 0
for (i in rev(seq_len(nrow(ROWS)))) {
  r <- ROWS[i]
  inrow <- a$crossplatform_class == r$cls
  sel <- inrow & a$locus == "" & !a$labelled
  has_lab <- any(inrow & a$labelled)
  lane_off <- lane_of(a$x[sel], if (has_lab) c(0, -1, -2, -3) else c(0, 1, -1, 2, -2))
  a$off[sel] <- lane_off
  lo <- min(lane_off); hi <- max(lane_off)
  if (has_lab) {
    stopifnot(all(diff(sort(a$x[inrow & a$labelled])) >= DX))
    hi <- hi + 1; a$off[inrow & a$labelled] <- hi
  }
  ntier <- if (has_lab) max(LABPOS$tier[LABPOS$pair %in% a$pair[inrow]]) else 0
  if (r$cls == "not assayed (panel gap)") {
    a$off[a$gene == "CCND2"] <- hi + 1.4; a$off[a$gene == "BRAP"] <- hi + 2.6; hi <- hi + 2.6
    ntier <- 1
  }
  pad_hi <- 1.1 + TIERH * ntier + if (i == 1) SUMM_LANES else 0
  if (r$cls == "assay discordant (within platform)") pad_hi <- pad_hi + 2.4   # room for the three-line definition of the not-evaluable rows INSIDE this one row band (S2-D25: no note crosses a divider)
  base <- ycur + 0.9 - lo
  a$y[inrow] <- base + a$off[inrow]
  ytab <- rbind(ytab, data.table(cls = r$cls, lab = r$lab, grp = r$grp, lid = r$lid, lix = r$lix, ymid = base + (lo + hi) / 2,
                                 ylo = ycur, yhi = base + hi + pad_hi))
  ycur <- base + hi + pad_hi
  if (i == 4) ycur <- ycur + 3
}
stopifnot(!anyNA(a$y))
a[locus != "", y0line := y]
a[locus != "", y := y + loff]
ytab$txt <- NA_character_
for (k in seq_len(nrow(ytab))) {
  n_pts <- sum(a$crossplatform_class == ytab$cls[k])
  stopifnot(n_pts == num(ytab$lid[k], ytab$lix[k]))
  ytab$txt[k] <- paste0(ytab$lab[k], " (", L(ytab$lid[k], ytab$lix[k], anchor = paste0(ytab$lab[k], " \\({}\\)")), ")")
}
GRP_LAB <- c(ev = paste0("Testable (", L("L259", 1), ")"), ne = paste0("Not testable (", L("L259", 2), ")"))
stopifnot(sum(a$grp == "ev") == num("L259", 1), sum(a$grp == "ne") == num("L259", 2))
a[, grpf := factor(GRP_LAB[grp], levels = GRP_LAB)]
ytab[, grpf := factor(GRP_LAB[grp], levels = GRP_LAB)]
TIER_LAB <- c(Convergent = paste0("Convergent (", L("L014", "Convergent", anchor = "Convergent \\({}\\)"), ")"),
              Supported = paste0("Supported (", L("L014", "Supported", anchor = "Supported \\({}\\)"), ")"),
              Flagged = paste0("Flagged (", L("L014", "Flagged", anchor = "Flagged \\({}\\)"), ")"))
for (t in names(TIER_LAB)) stopifnot(grepl(paste0("(", sum(a$evidence_tier == t), ")"), TIER_LAB[[t]], fixed = TRUE))
a[, tierf := factor(evidence_tier, levels = names(PAL_TIER))]
lp <- merge(a[labelled == TRUE, .(pair, x, y, grpf)], LABPOS, by = "pair")
lp[, `:=`(xl = x + dxl, yl = y + 0.25 + TIERH * tier)]
seps <- ytab[, .(y = ylo[ylo > min(ylo)]), by = grpf]
stopifnot(nrow(seps) == nrow(ytab) - 2)
loc <- a[locus != "", .(x0 = min(x), x1 = max(x), y = y0line[1], n = .N), by = .(locus, grpf)]
stopifnot(all(loc[, .N, by = locus]$N == 1), all(a[locus != "", .N, by = .(locus, y0line)][, .N, by = locus]$N == 1))
stubs <- a[locus != "" & loff > 0, .(x, y0 = y0line, y1 = y, grpf)]
stopifnot(loc[locus == "BRAP"]$n == num("L024", "BRAP"), loc[locus == "CCND2"]$n == num("L024", "CCND2"))
loc[, txt := fifelse(locus == "BRAP", paste0("BRAP: ", L("L024", "BRAP", anchor = "BRAP: {} pairs"), " pairs"),
                     paste0("CCND2: ", L("L024", "CCND2", anchor = "CCND2: {} pairs"), " pairs"))]
loc[, `:=`(lx = fifelse(locus == "BRAP", x0 - 0.012, x0 - 0.014), ly = fifelse(locus == "BRAP", y + 1.6, y),
           lhj = fifelse(locus == "BRAP", 0, 1))]
stopifnot(loc[locus == "CCND2"]$x0 < TH_LO, loc[locus == "BRAP"]$x0 - 0.012 > TH_LO)
XB <- c(0, 0.2, 0.4, 0.6, 0.8, 1.0)
XB_LAB <- reg_ticks(p31r_lab(XB), "2a_x_pph4", "linear", "panel a x, PP.H4")
top_ev <- ytab[grp == "ev", max(yhi)]
# R30 (A.5, A.6): every sentence of this panel (the summary line, the three row definitions, the core-complete and double-dagger notes and the
# not-testable definitions) and the three band counts moved to the legend; the double-dagger marks stay; the row geometry is unchanged

TOP_EV <- max(a[grp == "ev"]$y)
VL <- rbind(data.table(grpf = factor(GRP_LAB[["ev"]], levels = GRP_LAB), x = c(TH_LO, TH_HI), y0 = -Inf, y1 = TOP_EV),
            data.table(grpf = factor(GRP_LAB[["ne"]], levels = GRP_LAB), x = c(TH_LO, TH_HI), y0 = -Inf, y1 = Inf))
stopifnot(all(lp[grpf == GRP_LAB[["ev"]]]$yl - 0.6 > TOP_EV + 0.45),
          max(lp[grpf == GRP_LAB[["ev"]]]$yl) + 0.6 < top_ev - 0.3 - 1.0)
LBL <- function(d, fill) geom_label(data = d, aes(x = xl, y = yl, label = txt, hjust = hj), inherit.aes = FALSE, vjust = 0.5, size = ANNOT,
                                    family = BASE_FONT, fill = fill, border.colour = NA, label.padding = unit(0.5, "pt"), label.r = unit(0, "pt"))
XTITLE_A <- "PP.H4 under the conservative prior"
blk <- ytab[, .(y = c(min(ylo), max(yhi))), by = grpf]
pa <- ggplot(a, aes(x, y)) +
  geom_blank(data = blk, aes(x = 0.5, y = y), inherit.aes = FALSE) +
  geom_hline(data = seps, aes(yintercept = y), colour = "grey80", linewidth = 0.25) +
  geom_segment(data = VL, aes(x = x, xend = x, y = y0, yend = y1), inherit.aes = FALSE, linetype = "22", linewidth = 0.35, colour = "grey45") +
  geom_segment(data = loc, aes(x = x0, xend = x1, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.5, colour = "grey25") +
  geom_segment(data = stubs, aes(x = x, xend = x, y = y0, yend = y1), inherit.aes = FALSE, linewidth = 0.5, colour = "grey25") +
  geom_text(data = loc, aes(x = lx, y = ly, label = txt, hjust = lhj), inherit.aes = FALSE, vjust = 0.5, size = ANNOT, family = BASE_FONT) +
  geom_segment(data = lp, aes(x = x, xend = x, y = y, yend = yl - 0.42), inherit.aes = FALSE, linewidth = 0.25, colour = "grey30") +
  LBL(lp, "white") +
  geom_point(aes(fill = tierf), shape = 21, size = 2.1, stroke = 0.3, colour = "grey15") +
  facet_grid(grpf ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = PAL_TIER, labels = TIER_LAB, name = "Evidence tier", drop = FALSE) +
  scale_x_continuous(limits = c(0, 1.02), breaks = XB, labels = XB_LAB, expand = c(0, 0)) +
  scale_y_continuous(breaks = ytab$ymid, labels = ytab$txt, expand = expansion(add = c(0.35, 0.35))) +
  labs(x = XTITLE_A, y = "Instrument on a second platform (deCODE, ARIC)") +
  theme_p31r() +
  theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -4, 0),
        axis.ticks.y = element_blank(), axis.ticks.x.top = element_blank(), axis.line.x.top = element_blank(),
        strip.text.y = element_text(angle = 90), panel.spacing.y = unit(3, "pt"),
        legend.key.spacing.x = unit(6, "pt")) +
  guides(fill = guide_legend(override.aes = list(size = 2.6)))

# ================================================================== compose + save (Path A F4)
HA <- 105.4                     # panel b at the submitted panel 2a's rendered height (P31R_Fig2.R, HA default): its geometry is unchanged
HF <- H                         # the flowchart's own height (section 2; 1 data unit = 1 mm)
HT <- HF + HA
message(sprintf("panel heights: a %.1f  b %.1f  total %.1f mm", HF, HA, HT))
stopifnot(HT <= FIG_HMAX_MM)
pf <- p + labs(tag = "a") + theme(plot.tag.position = c(0, 1), plot.tag.location = "panel",
                                  plot.tag = element_text(size = TAG_PT, face = "bold", family = BASE_FONT, hjust = 0, vjust = 1,
                                                     margin = margin(0.5, 0, 0, 0, "mm")))   # R30 (A.2): on the page, as panel b
fig <- wrap_elements(full = pf) / (pa + labs(tag = "b")) + plot_layout(heights = unit(c(HF, 1), c("mm", "null"))) & theme(plot.margin = margin(0, 0, 0, 0))
p31r_save(fig, FIG, w_mm = FIG_W_MM, h_mm = HT)
dfd <- file.path(P31R_FIGS, "data", "Figure_1_pathA"); dir.create(dfd, showWarnings = FALSE, recursive = TRUE)
fwrite(a[, .(gene, outcome, pair, evidence_tier, crossplatform_class, PP.H4_conservative = PP.H4_p12_1e6, core_complete, x_plotted = x, y_plotted = y)], file.path(dfd, "fig1b_plotted.tsv"), sep = "\t")

# ================================================================== registry: panel a entries (REGL, label audit) + panel b entries (REG)
.norm <- function(t) gsub(" ", "", gsub("−", "-", t))
# R30: the second figure number of the pointer 'Figures 3 and 4' (the gate masks 'Figures 3' but not '... and 4'); the 29 Nov figure had
# the same unclaimed digit in 'Figures 3b and 4'
stopifnot(sum(LAB == "Figures 4 and 5") == 1)
.reg_add("literals", list(text = "5", why = "other: the second figure number of the pointer 'Figures 4 and 5'",
                          not_ledger = "a figure number, not a count", anchor = "^Figures 4 and {}$"))
ALL <- c(REGL, REG$ledger, REG$literals)
alltx <- vapply(ALL, function(e) .norm(e$text), "")
for (e in ALL) if (sum(alltx == .norm(e$text)) > 1 && is.null(e$anchor)) stop("registry: shared text '", e$text, "' (", e$id %||% e$axis, ") has no anchor")
for (kind in c("ledger", "literals")) for (e in REG[[kind]]) stopifnot(is.integer(e$count), e$count >= 1L)
out <- list(panels = c("a", "b"), ledger = c(REGL, REG$ledger), derived = list(), literals = REG$literals)
regd <- file.path(P31R_FIGS, "registry"); dir.create(regd, showWarnings = FALSE)
writeLines(enc2utf8(as.character(jsonlite::toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA))), file.path(regd, paste0(FIG, ".json")), useBytes = TRUE)
message("registry written: ", length(REGL), " panel a + ", length(REG$ledger), " panel b ledger entries, ", length(REG$literals), " literal entries")
if (!is.null(.WDEV)) try(dev.off(.WDEV), silent = TRUE)
