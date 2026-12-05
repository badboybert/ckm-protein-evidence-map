# F8r 2026-11-30 (USER, before F8b): built from P31R_PA_FigS7.R (md5 0dff03e4) by rp0/f8r_assemble_generators_2026-11-30.py; 1 edit(s), each applied once:
#   1. out <- list(panels = character(0), ledger = REG$ledger, derived = list(), literals = REG$literals) -> # F8r (gate failure 2): the registry declares the three data files this unit reads (manifest rows FigureS7, pa
# Paper 3.1 Path A -- supplemental unit FigureS7: the six pairs chosen first, discovery against the second data set (submitted panel 2b),
# assembled by rp0/assemble_pathA_f7_supp_2026-11-30.py from VERBATIM blocks of scripts/P31R_Fig2.R (md5 879c0dd17fc787225b3f15e1f2cb27bb): header, helpers, data, b_inv, mm, b_draw, registry.
# Edits (each once): no panel letter; the literature-status column removed (its RAD23B code and its 'Table 2' pointer were stale after
# step 8; the reads and checks behind it are not copied); 'External p' -> 'Second data set p', key 'external check' -> 'second data set'
# (the Figure 2 vocabulary, review A.3); verdict header without '(rule in Methods)' (the legend names the rule).
# Run: Rscript "<archive>/code/R2_rewrite/figures/scripts/P31R_PA_FigS7.R"

.this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), winslash = "/")
source(file.path(dirname(.this), "P31R_fig_common.R"))
suppressPackageStartupMessages({ library(ggtext) })

FIG <- "FigureS7"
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

# ================================================================== data (fail-closed reads, pinned in the render log)
W11_F   <- file.path(V3_ROOT, "R1_stage1/S1R1_R2_11_extchecks/results.tsv")
W3_F    <- file.path(V3_ROOT, "R1_stage1/S1R1_R2_03_extcoloc/results.tsv")
CORR_F  <- file.path(V3_ROOT, "R1_stage1/S1R1_R2_10_integration/corroboration.tsv")
w11  <- p31r_read(W11_F, sep = "\t", colClasses = "character")
w3   <- p31r_read(W3_F, sep = "\t", colClasses = "character")
corr <- p31r_read(CORR_F, sep = "\t", colClasses = "character")
qrow <- function(d, id) { r <- d[quantity_id == id]; if (nrow(r) != 1) stop("quantity id not found exactly once: ", id); r }
qv   <- function(d, id, col = "value") as.numeric(qrow(d, id)[[col]])

# ---------------------------------------------------------------- panel b invariants
PR <- data.table(pair = c("PAM-T2D", "RAD23B-T2D", "ARG1-T2D", "PCSK9-CAD", "TGFB1-CAD", "FGFR4-T2D (EAS)"),
                 k1 = c("PAM_T2D", "RAD23B_T2D", "ARG1_T2D", "PCSK9_CAD", "TGFB1_CAD", "FGFR4_T2D"),
                 ckey = c("PAM_T2D", "RAD23B_T2D", "ARG1_T2D", "PCSK9_CAD", "TGFB1_CAD", "FGFR4_T2D_EAS"),
                 lab = paste0(c("PAM", "RAD23B", "ARG1", "PCSK9", "TGFB1", "FGFR4"), EN, "T2D"),
                 resource = c("DIAMANTE", "DIAMANTE", "DIAMANTE", "CARDIoGRAMplusC4D", "CARDIoGRAMplusC4D", "TPMI, East Asian"),
                 ledger_ids = c("L040", "L041", "L042", "L043", "L044", "L045"), lidx = 1:6)
PR[4:5, lab := paste0(c("PCSK9", "TGFB1"), EN, "CAD")]
stopifnot(nrow(PR) == num("L268"))
est <- rbindlist(lapply(seq_len(nrow(PR)), function(i) {
  k <- PR$k1[i]; w <- qrow(w11, paste0("C1.", k, ".wald")); d <- qrow(w11, paste0("C1.", k, ".disc_wald"))
  lid <- PR$ledger_ids[i]
  # the W11 re-derivation holds the same Wald ratio, SE and p as the ledger's six rows (L040-L045); FGFR4's stored discovery is full precision
  stopifnot(abs(as.numeric(w$value) - num(lid, 1)) < 1e-9, abs(as.numeric(w$se) - num(lid, 2)) < 1e-9, abs(as.numeric(w$p) - num(lid, 3)) < 1e-12,
            abs(as.numeric(d$value) - num(lid, 5)) < 5e-5)
  pres <- qv(w11, paste0("C1.", k, ".p_resource"))
  stopifnot(abs(pres / num("L960", PR$lidx[i]) - 1) < 1e-9)       # the resource's own p (L960) classifies
  cl <- qrow(w11, paste0("C1.", k, ".class"))$value
  stopifnot(cl == "concordant", sign(as.numeric(w$value)) == sign(as.numeric(d$value)))
  data.table(pair = PR$pair[i], ext = as.numeric(w$value), ext_lo = as.numeric(w$ci_lo), ext_hi = as.numeric(w$ci_hi), ext_se = as.numeric(w$se),
             disc = as.numeric(d$value), disc_se = as.numeric(d$se), disc_lo = as.numeric(d$value) - 1.959964 * as.numeric(d$se),
             disc_hi = as.numeric(d$value) + 1.959964 * as.numeric(d$se), p_res = pres,
             pal = qrow(w11, paste0("C1.", k, ".palindromic"))$value, pal_note = qrow(w11, paste0("C1.", k, ".palindromic"))$notes)
}))
stopifnot(all(abs(est$ext_lo - (est$ext - 1.959964 * est$ext_se)) < 1e-6), all(abs(est$ext_hi - (est$ext + 1.959964 * est$ext_se)) < 1e-6))   # stored CI = Wald, first-order SE
# palindromic instruments: PAM-T2D oriented by allele frequency (frequencies agree), RAD23B-T2D by a forward-strand assumption
stopifnot(identical(est[pal == "TRUE"]$pair, c("PAM-T2D", "RAD23B-T2D")), grepl("frequencies agree", est[pair == "PAM-T2D"]$pal_note),
          grepl("forward-strand assumption", est[pair == "RAD23B-T2D"]$pal_note), all(est[pal == "FALSE"]$pal_note == "strand status: not palindromic"))
# corroboration verdicts, computed by the integration step from the key ids; three pairs corroborated (L985)
cm <- function(pk) { r <- corr[pkey == pk]; stopifnot(nrow(r) == 1); r }
vd <- rbindlist(lapply(seq_len(nrow(PR)), function(i) { r <- cm(PR$ckey[i]); data.table(pair = PR$pair[i], verdict = r$verdict, s3 = r$s3_branch, s2 = r$s2_branch) }))
CORR_PAIRS <- unlist(p31r_ledger("L985", "pairs"))
stopifnot(sum(vd$verdict == "CORROBORATED") == num("L985", "n"), setequal(sub(" \\(EAS\\)", "", vd[verdict == "CORROBORATED"]$pair), CORR_PAIRS),
          vd[pair == "RAD23B-T2D"]$s3 == "4", vd[pair == "PCSK9-CAD"]$s3 == "2 (with add-on)", vd[pair == "TGFB1-CAD"]$s2 == "(a)",
          all(vd[verdict != "CORROBORATED"]$pair %in% c("RAD23B-T2D", "PCSK9-CAD", "TGFB1-CAD")))
REASON <- c("RAD23B-T2D" = "shared variant unresolved", "PCSK9-CAD" = "conservative prior", "TGFB1-CAD" = "opposite conditional signs")
# external regional colocalization (W3): PAM, RAD23B, TGFB1, PCSK9 only; no S3 rows exist for ARG1-T2D or FGFR4-T2D, so those two cells read "not run"
stopifnot(!any(grepl("^S3\\.(ARG1|FGFR4)", w3$quantity_id)), all(c("PAM_T2D", "RAD23B_T2D", "TGFB1_CAD", "PCSK9_CAD") %in% sub("^S3\\.([A-Z0-9]+_[A-Z0-9]+)\\..*", "\\1", w3$quantity_id)))
s3 <- function(k, pr, h) qv(w3, sprintf("S3.%s.pmaf.%s.%s", k, pr, h))
for (z in list(c("L743", "PAM_T2D", "1e-05", "H4"), c("L744", "PAM_T2D", "1e-06", "H4"), c("L745", "PCSK9_CAD", "1e-06", "H3"), c("L746", "PCSK9_CAD", "1e-05", "H4"),
               c("L747", "PCSK9_CAD", "1e-06", "H4"), c("L748", "RAD23B_T2D", "1e-05", "H3"), c("L749", "RAD23B_T2D", "1e-06", "H3"), c("L750", "RAD23B_T2D", "1e-05", "H4"),
               c("L751", "RAD23B_T2D", "1e-06", "H4"), c("L752", "TGFB1_CAD", "1e-05", "H4"), c("L753", "TGFB1_CAD", "1e-06", "H4")))
  stopifnot(abs(s3(z[2], z[3], z[4]) - num(z[1])) < 1e-9)
stopifnot(num("L240", 3) == 1e-5, num("L241") == 1e-6)         # the two priors the cells are labelled with (never printed as numbers here)

# ================================================================== helpers for the two table-style panels (b, c): a 170-mm frame, 1 unit = 1 mm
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
PTM <- function(d, shape, fill, col, size = 2, stroke = 0.4) geom_point(data = d, aes(x = x, y = y), inherit.aes = FALSE, shape = shape, fill = fill, colour = col, size = size, stroke = stroke)
chk_w9 <- function(txt, w, what) { mm <- regmatches(txt, regexec("^(.* × )10(−[0-9]+)$", txt))[[1]]   # 7 pt text, 9-pt '10', 7-pt exponent
  m <- if (length(mm)) wmm(mm[2], pt = 7) + wmm("10", pt = 9) + wmm(mm[3], pt = 7) else wmm(txt, pt = 7); if (m > w) stop(what, " overflows its column: ", round(m, 1), " > ", w, " mm: ", txt); invisible(m) }
chk_w <- function(txt, w, what, bold = FALSE) { m <- max(vapply(strsplit(txt, "\n", fixed = TRUE)[[1]], wmm, 0, bold = bold)); if (m > w) stop(what, " overflows its column: ", round(m, 1), " > ", w, " mm: ", gsub("\n", "/", txt)); invisible(m) }

# ================================================================== panel b: the six pairs selected in advance
XC <- list(lab = 5, w_lab = 27.5, f0 = 34, fw = 28.5, p = 64, w_p = 16, h = 82, w_h = 29.5, v = 113, w_v = 28.5, l = 143, w_l = 26.5)
XL <- c(-0.75, 0.42); X2MM <- function(v) XC$f0 + (v - XL[1]) / diff(XL) * XC$fw
stopifnot(min(c(est$disc_lo, est$ext_lo)) > XL[1], max(c(est$disc_hi, est$ext_hi)) < XL[2])
CELL <- data.table(pair = PR$pair)
CELL[, p_md := mapply(function(i) P("L960", i)$md, PR$lidx)]
NOTRUN <- "not run; the rule needed concordance only"
CELL[, h4 := c(paste0(L("L743", digits = 2), " / ", L("L744", digits = 2)),
               paste0(L("L750", digits = 2), " / ", L("L751", digits = 4), "\nPP.H3 ", L("L748", digits = 2), " / ", L("L749", digits = 2)),
               wrap_mm(NOTRUN, XC$w_h),
               paste0(L("L746", digits = 2), " / ", L("L747", digits = 2), "\nPP.H3 ", L("L745", digits = 2), ", conservative"),
               paste0(L("L752", digits = 2), " / ", L("L753", digits = 2)),
               wrap_mm(NOTRUN, XC$w_h))]
CELL[, h4_run := !(pair %in% c("ARG1-T2D", "FGFR4-T2D (EAS)"))]
CELL[, verdict := vapply(seq_len(.N), function(i) if (vd$verdict[i] == "CORROBORATED") "Corroborated"
                         else paste0("Not corroborated:\n", wrap_mm(REASON[[pair[i]]], XC$w_v)), "")]
CELL[, vgrey := vd$verdict != "CORROBORATED"]
CELL[, lab1 := paste0(PR$lab, c("†", "§", "", "", "", ""))]
CELL[, lab2 := PR$resource]
stopifnot(identical(CELL$pair[PR$pair %in% est[pal == "TRUE"]$pair], c("PAM-T2D", "RAD23B-T2D")))
CELL[, fgfr := ifelse(pair == "FGFR4-T2D (EAS)", wrap_mm("sign and p only", XC$p - XC$f0 - 1.9), "")]
CELL[, nl := vapply(seq_len(.N), function(i) max(nlines(h4[i]), nlines(verdict[i]), if (nzchar(fgfr[i])) nlines(fgfr[i]) else 1L, 2L), 0)]
CELL[, rh := LINE_MM * nl + 1.3]
for (i in seq_len(nrow(CELL))) {
  chk_w(CELL$h4[i], XC$w_h, "regional column"); chk_w(CELL$verdict[i], XC$w_v, "verdict column")
  if (wmm(CELL$lab1[i], pt = BODY_PT) > XC$w_lab) stop("pair label overflows its column at 9 pt: ", CELL$lab1[i]); chk_w(CELL$lab2[i], XC$w_lab, "resource label")
  if (nzchar(CELL$fgfr[i])) chk_w(CELL$fgfr[i], XC$p - XC$f0 - 1.5, "FGFR4 forest text")
  chk_w9(plain_md(CELL$p_md[i]), XC$w_p, "p column")
}
HDR_L <- c(p = "Second data\nset p", h = "Regional PP.H4,\ndefault / conservative", v = "Corroboration\nverdict")
chk_w(HDR_L[["h"]], XC$w_h, "header", TRUE); chk_w(HDR_L[["v"]], XC$w_v, "header", TRUE); chk_w(HDR_L[["p"]], XC$h - XC$p - 1, "header", TRUE)
HDR_H <- 2 * LINE_MM + 1.7
# key block (inside the graphic): marker key with the palindrome marks, then the ancestry statement (the ARG1 choice is stated once, in the Results: R13)
KEY_W <- 163
K1 <- list(c("sq", "discovery (FinnGen)"), c("dm", "second data set"), c("t", "† palindromic, oriented by allele frequency"), c("t", "§ palindromic, forward-strand assumption"))
GAP <- 5
widths <- vapply(K1, function(z) (if (z[1] == "t") 0 else 3.4) + wmm(z[2]), 0)
if (sum(widths) + GAP * (length(K1) - 1) > KEY_W) stop("marker key line too long: ", round(sum(widths) + GAP * 3, 1))
K_TXT <- c(paste0("CARDIoGRAMplusC4D is mixed ancestry (", LPCT("L314", 3, "{} European"), " European, ",
                  LPCT("L314", 4, "{} South Asian"), " South Asian, ", LPCT("L314", 5, "{} East Asian"),
                  " East Asian)."))
K_TXT <- vapply(K_TXT, wrap_mm, "", w_mm = KEY_W)
stopifnot(all(vapply(K_TXT, function(s) max(vapply(strsplit(s, "\n")[[1]], wmm, 0)) <= KEY_W, TRUE)))
K_N <- 1L + sum(vapply(K_TXT, nlines, 0L))
AXB_H <- 6.0                                                       # axis line + tick labels (9 pt)
K_H <- LINE_MM * K_N + 1.4
Hb <- AXB_H + K_H + sum(CELL$rh) + HDR_H
CELL[, ytop := Hb - HDR_H - c(0, cumsum(rh)[-.N])]
CELL[, ymid := ytop - rh / 2][, ybot := ytop - rh]
hdr <- data.table(x = c(XC$h, XC$v), y = Hb - 0.9, txt = unname(HDR_L[c("h", "v")]))
hdr_md <- data.table(x = XC$p, y = Hb - 0.9, txt = "Second data<br>set *p*")
hdr_ax <- data.table(x = XC$f0 + XC$fw - 1.5, y = Hb - 0.9, txt = "Log-odds per SD of\nprotein (95% CI)")
chk_w(hdr_ax$txt, 40, "forest header", TRUE)
EB <- merge(est, CELL[, .(pair, ymid)], by = "pair")[pair != "FGFR4-T2D (EAS)"]
OFF <- 1.25
disc_df <- EB[, .(x = X2MM(disc), y = ymid + OFF, xlo = X2MM(disc_lo), xhi = X2MM(disc_hi))]
ext_df  <- EB[, .(x = X2MM(ext), y = ymid - OFF, xlo = X2MM(ext_lo), xhi = X2MM(ext_hi))]
XLB <- c(-0.6, -0.3, 0, 0.3)
XLB_LAB <- reg_ticks(p31r_lab(XLB), "2b_x_logodds", "linear", "panel b x, log-odds per SD of protein")
y_ax <- K_H + AXB_H - 0.6
zero_seg <- data.table(x = X2MM(0), xend = X2MM(0), y = CELL[pair == "TGFB1-CAD", ybot], yend = CELL[pair != "FGFR4-T2D (EAS)", max(ytop)] - 0.3)
tick_seg <- data.table(x = X2MM(XLB), xend = X2MM(XLB), y = y_ax, yend = y_ax - 0.9)
ax_seg <- data.table(x = X2MM(XLB[1]), xend = X2MM(XLB[length(XLB)]), y = y_ax, yend = y_ax)
rowsep <- data.table(x = XC$lab, xend = 169.5, y = CELL$ybot[-nrow(CELL)], yend = CELL$ybot[-nrow(CELL)])
rule_top <- data.table(x = XC$lab, xend = 169.5, y = Hb - HDR_H, yend = Hb - HDR_H)
# key lines, bottom-up: the marker line sits lowest
yk <- LINE_MM * (seq_len(K_N) - 0.5) + 0.6
kx <- XC$lab; key_items <- list()
for (j in seq_along(K1)) {
  z <- K1[[j]]
  if (z[1] == "t") { key_items[[j]] <- list(kind = "t", x = kx, txt = z[2]); kx <- kx + wmm(z[2]) + GAP
  } else { key_items[[j]] <- list(kind = z[1], x = kx + 1.2, txt = z[2], xt = kx + 3.4); kx <- kx + 3.4 + wmm(z[2]) + GAP }
}
key_sq <- data.table(x = key_items[[1]]$x, y = yk[1]); key_dm <- data.table(x = key_items[[2]]$x, y = yk[1])
key_t <- rbindlist(lapply(key_items, function(k) data.table(x = k$xt %||% k$x, y = yk[1], txt = k$txt)))
kt <- data.table(txt = unlist(strsplit(K_TXT, "\n", fixed = TRUE)))
kt[, `:=`(x = XC$lab, y = yk[1] + LINE_MM * rev(seq_len(.N)))]
pc_df <- data.table(x = XC$p, y = CELL$ymid, txt = CELL$p_md)
# S8 step 3 (F1): pair labels at the theme's 9-pt axis-text size (AXT); the FGFR4 forest note is shortened to 'sign and p only' (ancestry wording is in the legend)
lab1_df <- data.table(x = XC$lab, y = CELL$ymid + 1.6, txt = CELL$lab1)
lab2_df <- data.table(x = XC$lab, y = CELL$ymid - 1.55, txt = CELL$lab2)
h4_df <- data.table(x = XC$h, y = CELL$ymid, txt = CELL$h4)
h4_run <- h4_df[CELL$h4_run == TRUE]; h4_nr <- h4_df[CELL$h4_run == FALSE]
vd_df <- data.table(x = XC$v, y = CELL$ymid, txt = CELL$verdict, grey = CELL$vgrey)
fg_df <- data.table(x = XC$f0 + 0.5, y = CELL[pair == "FGFR4-T2D (EAS)"]$ymid, txt = CELL[pair == "FGFR4-T2D (EAS)"]$fgfr)
pb <- mm_base(Hb) +
  SEG(rowsep, 0.25, "grey80") + SEG(rule_top, 0.35, "grey45") +
  SEG(zero_seg, 0.35, "grey45", "22") + SEG(ax_seg, 0.35) + SEG(tick_seg, 0.35) +
  geom_segment(data = disc_df, aes(x = xlo, xend = xhi, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.45, colour = PAL_NEUTRAL[["mid"]]) +
  geom_segment(data = ext_df, aes(x = xlo, xend = xhi, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.45, colour = PAL_NEUTRAL[["dark"]]) +
  PTM(disc_df, 22, PAL_NEUTRAL[["light"]], PAL_NEUTRAL[["mid"]]) + PTM(ext_df, 23, PAL_NEUTRAL[["dark"]], PAL_NEUTRAL[["dark"]]) +
  TXT0(data.table(x = X2MM(XLB), y = y_ax - 2.6, txt = XLB_LAB), hj = 0.5, size = AXT) +
  TXT0(lab1_df, size = AXT) + TXT0(lab2_df, col = "grey35") +
  TXT0(fg_df, col = "grey20") +
  RTX(pc_df) + RTX(hdr_md, vj = 1) + TXT0(hdr_ax, hj = 1, vj = 1, fontface = "bold") +
  TXT0(h4_run) + TXT0(h4_nr, col = "grey35", fontface = "italic") +
  TXT0(vd_df[grey == FALSE]) + TXT0(vd_df[grey == TRUE], col = "grey35") +
  TXT0(hdr, vj = 1, fontface = "bold") +
  PTM(key_sq, 22, PAL_NEUTRAL[["light"]], PAL_NEUTRAL[["mid"]]) + PTM(key_dm, 23, PAL_NEUTRAL[["dark"]], PAL_NEUTRAL[["dark"]]) +
  TXT0(key_t) + TXT0(kt) +
  labs()

# ================================================================== save (Path A F7: one panel, no letter)
H <- Hb
message(sprintf("FigureS7: 170 x %.1f mm", H))
stopifnot(H <= FIG_HMAX_MM)
p31r_save(pb, FIG, w_mm = FIG_W_MM, h_mm = H)
dfd <- file.path(P31R_FIGS, "data", "FigureS7_pathA"); dir.create(dfd, showWarnings = FALSE, recursive = TRUE)
fwrite(merge(est, CELL[, .(pair, p_md, h4, verdict)], by = "pair"), file.path(dfd, "figS7_plotted.tsv"), sep = "\t")

# ================================================================== registry (written from the same calls that printed the numbers)
.norm <- function(t) gsub(" ", "", gsub("−", "-", t))
alltx <- c(vapply(REG$ledger, function(e) .norm(e$text), ""), vapply(REG$literals, function(e) .norm(e$text), ""))
for (kind in c("ledger", "literals")) for (e in REG[[kind]]) {
  if (sum(alltx == .norm(e$text)) > 1 && is.null(e$anchor)) stop("registry: shared text '", e$text, "' (", e$id %||% e$axis, ") has no anchor")
  stopifnot(is.integer(e$count), e$count >= 1L)
}
# F8r (gate failure 2): the registry declares the three data files this unit reads (manifest rows FigureS7, panel '-'); the ledger is
# pinned by G8 and read through p31r_ledger, so it is not a plotted source
.src <- function(p) { stopifnot(startsWith(p, paste0(V3_ROOT, "/"))); list(path = substring(p, nchar(V3_ROOT) + 2), panel = "-") }
out <- list(panels = character(0), ledger = REG$ledger, derived = list(), literals = REG$literals, sources = lapply(c(W11_F, W3_F, CORR_F), .src))
regd <- file.path(P31R_FIGS, "registry"); dir.create(regd, showWarnings = FALSE)
writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(regd, paste0(FIG, ".json")), useBytes = TRUE)
message("registry written: ", length(out$ledger), " ledger, ", length(out$literals), " literal entries")
if (!is.null(.WDEV)) try(dev.off(.WDEV), silent = TRUE)
