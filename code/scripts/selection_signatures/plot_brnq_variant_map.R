#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else "analyses/selection_signatures/family_discovery/brnq_comparison/variant_map"
read_table <- function(name) read.delim(file.path(root, name), check.names = FALSE)
variants <- read_table("variants.tsv")
tm <- read_table("transmembrane.tsv")
domains <- read_table("domains.tsv")
confidence <- read_table("confidence.tsv")
stopifnot(nrow(variants) == 16, nrow(tm) == 12, nrow(confidence) == 459)
inside <- variants$predicted_tm != "outside_predicted_TM"
colors <- ifelse(inside, "#0072B2", "#D55E00")

draw_map <- function() {
  layout(matrix(1:4, ncol = 1), heights = c(3.2, 1.8, 2.2, 1.6))
  par(oma = c(1.7, 0, 3.4, 0), family = "sans")
  par(mar = c(2.6, 8, 1.5, 1.8))
  plot(NA, xlim = c(1, 459), ylim = c(0, 4.5), xaxs = "i", axes = FALSE,
       xlab = "", ylab = "")
  axis(1, at = c(1, seq(50, 450, 50), 459), cex.axis = .85)
  axis(2, at = c(.5, 1.5, 2.5), labels = c("Binding sites", "Predicted TM", "Pfam family"),
       las = 1, tick = FALSE, cex.axis = .9)
  rect(1, 2.2, 459, 2.8, col = "#EEEEEE", border = NA)
  rect(domains$start, 2.2, domains$end, 2.8, col = "#CCBCE3", border = "#75628C")
  text(230, 2.5, "Branch_AA_trans / PF05525 (10-437)", cex = .95)
  segments(1, 1.5, 459, 1.5, col = "grey65")
  rect(tm$start, 1.17, tm$end, 1.83, col = "#BDDCEB", border = "#497D96")
  text((tm$start + tm$end) / 2, 1.5, seq_len(nrow(tm)), cex = .8)
  text(230, .5, "No curated active/binding-site annotations; substrate-contact residues unresolved",
       cex = .88, col = "grey30")
  segments(variants$position, 2.85, variants$position, 3.3, col = colors, lwd = 1.3)
  points(variants$position, rep(3.38, nrow(variants)), pch = 19, col = colors, cex = .8)
  legend("top", legend = c("Substitution in predicted TM helix", "Outside predicted TM helices"),
         col = c("#0072B2", "#D55E00"), pch = 19, bty = "n", horiz = TRUE, cex = .88)
  title(main = "A  |  Full-length protein features and observed substitutions", adj = 0, cex.main = 1)

  par(mar = c(2.7, 8, 1.5, 1.8))
  plot(confidence$position, confidence$plddt, type = "l", col = "grey35",
       xlim = c(1, 459), ylim = c(0, 100), xaxs = "i", axes = FALSE,
       xlab = "Amino-acid position (1-based; full-length CP18 / family 1)", ylab = "")
  axis(1, at = c(1, seq(50, 450, 50), 459), cex.axis = .85)
  axis(2, at = c(0, 50, 70, 100), las = 1, cex.axis = .8)
  mtext("pLDDT", 2, line = 3.1)
  abline(h = 70, lty = 2, col = "grey65")
  points(variants$position, variants$family1_plddt, pch = 19, col = colors, cex = .85)
  title(main = "B  |  AlphaFold local confidence for the exact family-1 sequence", adj = 0, cex.main = 1)

  par(mar = c(2.5, 8, 1.6, 1.8))
  plot(NA, xlim = c(.3, 16.7), ylim = c(.3, 3.2), axes = FALSE, xlab = "", ylab = "")
  axis(2, at = c(2, 1), labels = c("Family 1 / fast", "Family 2 / slow"),
       las = 1, tick = FALSE, cex.axis = .9)
  for (i in seq_len(nrow(variants))) {
    rect(i - .43, 1.65, i + .43, 2.35, col = "#E8F0F6", border = "white")
    rect(i - .43, .65, i + .43, 1.35, col = "#F9EADF", border = "white")
  }
  text(seq_len(16), 2, variants$family1_aa, cex = 1.12)
  text(seq_len(16), 1, variants$family2_aa, cex = 1.12)
  text(seq_len(16), 2.77, variants$position, cex = .85, col = colors)
  axis(1, at = seq_len(16), labels = ifelse(inside, variants$predicted_tm, "non-TM"),
       las = 2, tick = FALSE, cex.axis = .75)
  title(main = "C  |  All 16 observed differences (columns equally spaced, not protein distance)", adj = 0, cex.main = 1)

  par(mar = c(3.1, 8, 1.3, 1.8))
  plot(NA, xlim = c(1, 459), ylim = c(0, 1), axes = FALSE, xaxs = "i", xlab = "", ylab = "")
  segments(1, .5, 459, .5, col = "grey70")
  for (i in seq_len(nrow(tm))) rect(tm$start[i], .33, tm$end[i], .67, col = "#BDDCEB", border = NA)
  segments(variants$position, .25, variants$position, .75, col = colors, lwd = 1.5)
  axis(1, at = c(1, seq(50, 450, 50), 459), cex.axis = .8)
  text(230, .92, "Physical spacing: the sequence differences are concentrated toward the C terminus", cex = .88)
  title(main = "D  |  Variation-location summary", adj = 0, cex.main = 1)
  mtext("clust_203: BrnQ1-like candidate (Prokka brnQ2), 459 aa",
        outer = TRUE, side = 3, line = 1.7, cex = 1.3, font = 2)
  mtext("Family 1 = CP18 / cp4.2; family 2 = CP30 / cp10.2 | Predicted topology, not experimentally mapped",
        outer = TRUE, side = 3, line = .25, cex = .9)
  mtext("Pfam match is a family annotation; pLDDT measures model confidence, not functional importance. No binding pocket is inferred.",
        outer = TRUE, side = 1, line = .35, cex = .85)
}

png(file.path(root, "brnq_variant_map.png"), width = 2800, height = 2100, res = 200, type = "cairo")
draw_map()
dev.off()
pdf(file.path(root, "brnq_variant_map.pdf"), width = 14, height = 10.5, useDingbats = FALSE)
draw_map()
dev.off()
svg(file.path(root, "brnq_variant_map.svg"), width = 14, height = 10.5)
draw_map()
dev.off()
