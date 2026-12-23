# p13 step 2a item 2: DRAFT Figure 4 panel c from N1_RESULTS.tsv (does not touch the built Figure 4).
# x = discovery A - B difference (FinnGen; Table S18), y = external difference (DIAMANTE T2D / CARDIoGRAMplusC4D CAD),
# both log-odds per SD of protein, 95% intervals = estimate +/- 1.959964 SE. Five 'differ' pairs filled; PCSK9-CAD marked.
# Writes the plotted data (TSV) and a 300-dpi PNG to cowriter/out. Project standard: body 9 pt, in-panel 7 pt, letter 11 pt bold.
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
suppressPackageStartupMessages({library(ggplot2); library(ggrepel)})
V3  <- .P31R_V3
OUT <- file.path(V3, "R2_rewrite/review_R2/reposition_2026-11-22/cowriter/out")
d <- read.delim(file.path(V3, "R1_stage1/S1R1_R2_18_p13_ext/N1_RESULTS.tsv"), stringsAsFactors = FALSE)
stopifnot(nrow(d) == 12, all(d$status == "testable"))
z <- qnorm(0.975)
p <- data.frame(pair = d$pair, discovery_class = d$disc_cls, external_class = d$cls,
                disc_d = d$disc_d, disc_lo = d$disc_d - z * d$disc_se_d, disc_hi = d$disc_d + z * d$disc_se_d,
                ext_d = d$d, ext_lo = d$d - z * d$se_d, ext_hi = d$d + z * d$se_d, ext_p = d$p_d)
G_D <- "Discovery “differ”"; G_I <- "Discovery “inconclusive”"
G_P <- "PCSK9–CAD (its reproduced result is kB, not d; see figure legend)"
p$group <- ifelse(p$pair == "PCSK9-CAD", G_P, ifelse(p$discovery_class == "differ", G_D, G_I))
p$label <- sub("-", "–", p$pair)
p$label[p$pair == "NUMB-T2D"] <- "NUMB–T2D\n(difference replicated, p 0.037)"
stopifnot(abs(d$p_d[d$pair == "NUMB-T2D"] - 0.037) < 0.0005, d$cls[d$pair == "NUMB-T2D"] == "difference replicated")
dat_out <- file.path(OUT, "PATHA_P13_Figure_4c_DRAFT_data_2026-12-22.tsv")
write.table(p[, 1:11], dat_out, sep = "\t", quote = FALSE, row.names = FALSE)
cols <- setNames(c("#CC79A7", "grey55", "#E69F00"), c(G_D, G_I, G_P))
shp  <- setNames(c(21, 1, 23), c(G_D, G_I, G_P))
# fixed label targets with leader lines; within each column the order is chosen so that no two leaders cross
fx <- data.frame(pair = c("PCSK9-CAD", "IL17RB-T2D", "PRSS27-T2D", "PAM-T2D", "GRP-T2D", "RTBDN-T2D",
                          "FN1-CAD", "NUMB-T2D", "MINDY1-T2D", "LY96-T2D"),
                 col = c("p", rep("c", 5), rep("r", 4)),
                 lx = c(-0.30, rep(0.25, 5), rep(1.12, 4)),
                 ly = c(0.62, -0.32, -0.42, -0.52, -0.62, -0.72, 0.84, 0.72, 0.60, 0.48),
                 hj = c(0.5, rep(0, 9)))
fx <- merge(fx, p[, c("pair", "disc_d", "ext_d", "label")], by = "pair"); stopifnot(nrow(fx) == 10)
cross <- function(a, b, c, d) { o <- function(p, q, r) sign((q[1]-p[1])*(r[2]-p[2]) - (q[2]-p[2])*(r[1]-p[1]))
  o(a, b, c) * o(a, b, d) < 0 && o(c, d, a) * o(c, d, b) < 0 }
perms <- function(v) if (length(v) <= 1) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(r) c(v[i], r))))
for (cl in c("c", "r")) {
  k <- which(fx$col == cl); ys <- sort(fx$ly[k], decreasing = TRUE); bn <- Inf
  for (pm in perms(seq_along(k))) { ly <- ys[pm]; n <- 0
    for (i in 1:(length(k)-1)) for (j in (i+1):length(k))
      n <- n + cross(c(fx$disc_d[k[i]], fx$ext_d[k[i]]), c(fx$lx[k[i]], ly[i]), c(fx$disc_d[k[j]], fx$ext_d[k[j]]), c(fx$lx[k[j]], ly[j]))
    if (n < bn) { bn <- n; best <- ly } }
  fx$ly[k] <- best; cat("column", cl, "leader-line crossings:", bn, "\n") }
g <- ggplot(p, aes(disc_d, ext_d)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(ymin = ext_lo, ymax = ext_hi, colour = group), width = 0, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = disc_lo, xmax = disc_hi, colour = group), height = 0, linewidth = 0.35) +
  geom_point(aes(shape = group, colour = group, fill = group), size = 2, stroke = 0.6) +
  geom_segment(data = fx, aes(x = disc_d, y = ext_d, xend = lx, yend = ly), colour = "grey30", linewidth = 0.2) +
  geom_text(data = fx, aes(x = lx, y = ly, label = label, hjust = hj), size = 7 / .pt, lineheight = 0.9) +
  geom_text_repel(data = p[!p$pair %in% fx$pair, ], aes(label = label), size = 7 / .pt, min.segment.length = 0,
                  segment.size = 0.2, max.overlaps = Inf, seed = 4, box.padding = 0.6, point.padding = 0.3, force = 3) +
  geom_point(data = p[p$pair == "PCSK9-CAD", ], aes(shape = group, colour = group, fill = group), size = 2.4, stroke = 0.6, show.legend = FALSE) +
  scale_colour_manual(values = cols, name = NULL) + scale_shape_manual(values = shp, name = NULL) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(breaks = seq(-1, 1, 0.5), labels = function(x) sub("-", "\u2212", format(x))) +
  scale_y_continuous(breaks = seq(-1, 1, 0.5), labels = function(x) sub("-", "\u2212", format(x))) +
  coord_equal(xlim = c(-1.3, 2.05), ylim = c(-1.05, 1.05), expand = FALSE, clip = "off") +
  labs(x = "Discovery difference, lead \u2212 second signal\n(FinnGen; log-odds per SD of protein)",
       y = "External difference, lead \u2212 second signal\n(DIAMANTE T2D or CARDIoGRAMplusC4D CAD; log-odds per SD of protein)", tag = "c") +
  theme_classic(base_size = 9, base_family = "sans") +
  theme(legend.position = "top", legend.direction = "vertical", legend.text = element_text(size = 7), legend.key.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(size = 11, face = "bold"))
png_out <- file.path(OUT, "PATHA_P13_Figure_4c_DRAFT_2026-12-22.png")
ggsave(png_out, g, width = 150, height = 140, units = "mm", dpi = 300, device = ragg::agg_png)
cat("wrote", dat_out, "\nwrote", png_out, "\n")
