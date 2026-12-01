#!/usr/bin/env Rscript
# Validation plot: distribution of PICRUSt2-predicted digestive-CAZyme
# content per Liao ASV, summarised by the GTDB family of each ASV's
# closest reference genome, in the aesthetic style of cgc_family_tree_panels.pdf
# (ladderized tree without tip labels, alternating grey phylum strip,
# and phylum labels on the right).

suppressPackageStartupMessages({
  library(data.table)
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

args <- commandArgs(trailingOnly = TRUE)
if (!exists("prediction_path", inherits = FALSE)) {
  prediction_path <- if (length(args) >= 1 && nzchar(args[[1]])) args[[1]] else "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
}
if (!exists("output_stem", inherits = FALSE)) {
  output_stem <- if (length(args) >= 2 && nzchar(args[[2]])) args[[2]] else "picrust_custom_traits_asv_family_tree"
}
axis_label <- if (grepl("all_digestive", output_stem)) {
  "Predicted digestive CAZymes (secreted + non-secreted) per ASV"
} else {
  "Predicted digestive CAZymes with signal peptide (per ASV)"
}

REF_WS <- "analyses/picrust_custom_traits/reference"
MIN_ASVS_PER_FAMILY <- 10
SEED <- 1
STRIP_FILLS <- c("gray82", "gray45")

# --- Step 1: Per-ASV predicted digestive CAZyme total ---
cat("Reading predictions from", prediction_path, "...\n")
pred <- fread(prediction_path)
asv_totals <- data.table(
  ASV = pred$sequence,
  predicted_digestive_cazymes = rowSums(as.matrix(pred[, -1, with = FALSE]))
)
cat(sprintf("ASVs with predictions: %d\n", nrow(asv_totals)))

# --- Step 2: Each ASV's closest reference genome ---
asv_tax <- fread(
  file.path(REF_WS, "qc/taxonomy_sanity_check/ASV_taxonomy_comparison.tsv.gz"),
  select = c("ASV", "closest_reference_genome", "NSTI")
)

# --- Step 3: GTDB r226 taxonomy ---
bac120_tax <- fread(
  "analyses/bacteroides_pul/mag_pul_summary/bac120_taxonomy_r226.tsv",
  sep = "\t", header = FALSE, col.names = c("genome_id", "taxonomy")
)
bac120_tax[, accession := sub("^(RS_|GB_)", "", genome_id)]
bac120_tax[, phylum := sub("^[a-z]__", "", tstrsplit(taxonomy, ";", keep = 2)[[1]])]
bac120_tax[, family := sub("^[a-z]__", "", tstrsplit(taxonomy, ";", keep = 5)[[1]])]

asv_data <- merge(asv_totals, asv_tax, by = "ASV")
asv_data <- merge(
  asv_data,
  bac120_tax[, .(accession, phylum, family)],
  by.x = "closest_reference_genome",
  by.y = "accession"
)
asv_data <- asv_data[!is.na(family) & family != ""]

fam_counts <- asv_data[, .N, by = family][N >= MIN_ASVS_PER_FAMILY]
cat(sprintf("Families retained (>=%d ASVs): %d, covering %d ASVs\n",
            MIN_ASVS_PER_FAMILY, nrow(fam_counts), sum(fam_counts$N)))

# --- Step 4: Representative-tip family tree from GTDB bac120 tree ---
bac120_tree <- read.tree("analyses/bacteroides_pul/mag_pul_summary/bac120_r226.tree")

set.seed(SEED)
key <- bac120_tax[family %chin% fam_counts$family & genome_id %chin% bac120_tree$tip.label]
key <- key[, .SD[sample(.N, 1)], by = family][, .(genome_id, family, phylum)]
cat(sprintf("Families with a representative tip in the bac120 tree: %d / %d\n",
            nrow(key), nrow(fam_counts)))

family_tree <- ladderize(keep.tip(bac120_tree, key$genome_id))
tree_plot <- ggtree(family_tree, ladderize = FALSE, size = 0.35)
tips <- as.data.table(tree_plot$data)[isTip == TRUE, .(genome_id = label, y)]
key <- merge(key, tips, by = "genome_id")
setorder(key, y)
n_tips <- nrow(key)
y_limits <- c(0.5, n_tips + 0.5)

# --- Step 5: Family-level distributions ---
fam_stats <- merge(
  asv_data[, .(ASV, family, predicted_digestive_cazymes)],
  key[, .(family, y, phylum)],
  by = "family"
)
fam_stats <- fam_stats[, .(
  n_asvs = .N,
  median = as.numeric(median(predicted_digestive_cazymes, na.rm = TRUE)),
  lo = as.numeric(quantile(predicted_digestive_cazymes, 0.025, na.rm = TRUE)),
  hi = as.numeric(quantile(predicted_digestive_cazymes, 0.975, na.rm = TRUE))
), by = .(family, y, phylum)]

# --- Step 6: Alternating phylum blocks in tip order ---
runs <- rle(key$phylum)
block_end <- cumsum(runs$lengths)
block_start <- block_end - runs$lengths + 1L
blocks <- data.table(
  phylum = runs$values,
  ymin = key$y[block_start] - 0.5,
  ymax = key$y[block_end] + 0.5,
  fill = STRIP_FILLS[seq_along(runs$values) %% 2L + 1L]
)
blocks[, ymid := (ymin + ymax) / 2]

make_strip <- function(with_labels = FALSE) {
  x_max <- if (with_labels) 12 else 1
  p <- ggplot(blocks) +
    geom_rect(aes(xmin = 0, xmax = 1, ymin = ymin, ymax = ymax, fill = fill)) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0, x_max), expand = c(0, 0)) +
    scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
    theme_void()
  if (with_labels) {
    p <- p + ggrepel::geom_text_repel(
      aes(x = 1.2, y = ymid, label = phylum),
      hjust = 0, size = 2.6, fontface = "bold", direction = "y",
      nudge_x = 0.6, min.segment.length = 0, segment.size = 0.25,
      segment.colour = "gray40", box.padding = 0.08, seed = SEED
    )
  }
  p
}

# --- Step 7: Plot panels ---
tree_panel <- tree_plot +
  scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
  theme(plot.margin = margin(2, 0, 2, 2))

data_panel <- ggplot(fam_stats, aes(y = y)) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.55, colour = "gray55") +
  geom_point(aes(x = median), size = 0.9, colour = "black") +
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.04))) +
  scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
  labs(x = axis_label, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(colour = "black"),
    axis.title.x = element_text(colour = "black", margin = margin(t = 4)),
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    plot.margin = margin(2, 2, 2, 2)
  )

figure <- wrap_plots(
  list(tree_panel, make_strip(FALSE), data_panel, make_strip(TRUE)),
  nrow = 1,
  widths = c(1.1, 0.05, 1.8, 0.9)
)

out_pdf <- file.path("document/plots", paste0(output_stem, ".pdf"))
out_png <- file.path("document/plots", paste0(output_stem, ".png"))
dir.create(dirname(out_pdf), showWarnings = FALSE, recursive = TRUE)

height <- max(6, n_tips * 0.11)
ggsave(out_pdf, figure, width = 7.5, height = height, limitsize = FALSE)
ggsave(out_png, figure, width = 7.5, height = height, dpi = 200, limitsize = FALSE)

cat(sprintf("Wrote %s and %s\n", out_pdf, out_png))

# Quick numeric summary for the write-up
top_tbl <- fam_stats[order(-median)]
cat("\nTop 12 families by median predicted digestive CAZymes per ASV:\n")
print(as.data.frame(head(top_tbl[, .(family, phylum, n_asvs, median, lo, hi)], 12)))
cat("\nBottom 8:\n")
print(as.data.frame(tail(top_tbl[, .(family, phylum, n_asvs, median, lo, hi)], 8)))
