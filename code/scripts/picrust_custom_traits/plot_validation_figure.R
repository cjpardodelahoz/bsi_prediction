#!/usr/bin/env Rscript
# Consolidated PICRUSt2 validation figure.
#   A (top):    per-sample PICRUSt2 summed copies (ASVs >= 0.1%) vs metagenomic gene copies,
#               four Fig 1E features (scatter built by correlate_sample_cwm_vs_metagenome.R).
#   B (bottom): one GTDB family tree with four aligned panels of per-ASV PICRUSt2 predictions
#               (median and 95% range by family of each ASV's closest reference genome).

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ape)
  library(ggtree)
})

# Provides p_01pct (panel A) and asv_features (per-ASV digestive/secreted/host glycan/pectin predictions).
source("code/scripts/picrust_custom_traits/correlate_sample_cwm_vs_metagenome.R", local = TRUE)

OUT_STEM <- "document/plots/picrust_custom_traits_validation_figure"
MIN_ASVS_PER_FAMILY <- 10
SEED <- 1
STRIP_FILLS <- c("gray82", "gray45")
BACTEROIDACEAE_TEAL <- "#4ae1d9"
PSEUDOMONADOTA_RED <- "#e15454"
LABEL_FAMILIES <- c("Bacteroidaceae", "Akkermansiaceae", "Tannerellaceae", "Barnesiellaceae",
                    "Enterobacteriaceae", "Pseudomonadaceae")

# --- Step 6: Per-ASV family from the closest reference genome (GTDB r226) ---
asv_tax <- fread(file.path(REF, "qc/taxonomy_sanity_check/ASV_taxonomy_comparison.tsv.gz"),
                 select = c("ASV", "closest_reference_genome"))
asv_tax[, ASV := as.character(ASV)]
bac120_tax <- fread("analyses/bacteroides_pul/mag_pul_summary/bac120_taxonomy_r226.tsv",
                    sep = "\t", header = FALSE, col.names = c("genome_id", "taxonomy"))
bac120_tax[, accession := sub("^(RS_|GB_)", "", genome_id)]
bac120_tax[, phylum := sub("^[a-z]__", "", tstrsplit(taxonomy, ";", keep = 2)[[1]])]
bac120_tax[, family := sub("^[a-z]__", "", tstrsplit(taxonomy, ";", keep = 5)[[1]])]

asv_data <- merge(asv_features[, .(ASV, picrust_digestive, picrust_secreted, picrust_host_glycan, picrust_pectin)],
                  asv_tax, by = "ASV")
asv_data <- merge(asv_data, bac120_tax[, .(accession, phylum, family)],
                  by.x = "closest_reference_genome", by.y = "accession")
asv_data <- asv_data[!is.na(family) & family != ""]
fam_counts <- asv_data[, .N, by = family][N >= MIN_ASVS_PER_FAMILY]
cat(sprintf("Families retained (>=%d ASVs): %d, covering %d ASVs\n",
            MIN_ASVS_PER_FAMILY, nrow(fam_counts), sum(fam_counts$N)))

# --- Step 7: Representative-tip family tree ---
bac120_tree <- read.tree("analyses/bacteroides_pul/mag_pul_summary/bac120_r226.tree")
set.seed(SEED)
key <- bac120_tax[family %chin% fam_counts$family & genome_id %chin% bac120_tree$tip.label]
key <- key[, .SD[sample(.N, 1)], by = family][, .(genome_id, family, phylum)]
family_tree <- ladderize(keep.tip(bac120_tree, key$genome_id))
tree_plot <- ggtree(family_tree, ladderize = FALSE, size = 0.35)
tips <- as.data.table(tree_plot$data)[isTip == TRUE, .(genome_id = label, y)]
key <- merge(key, tips, by = "genome_id")
setorder(key, y)
n_tips <- nrow(key)
y_limits <- c(0.5, n_tips + 0.5)

# --- Step 8: Family-level distributions per feature ---
metrics <- c(digestive = "picrust_digestive", secreted = "picrust_secreted",
             host_glycan = "picrust_host_glycan", pectin = "picrust_pectin")
fam_stats <- rbindlist(lapply(names(metrics), function(m) {
  d <- merge(asv_data[, .(family, value = get(metrics[[m]]))], key[, .(family, y, phylum)], by = "family")
  d[, .(metric = m, n_asvs = .N,
        median = as.numeric(median(value)),
        lo = as.numeric(quantile(value, 0.025)),
        hi = as.numeric(quantile(value, 0.975))), by = .(family, y, phylum)]
}))
fwrite(fam_stats[order(metric, -y)], paste0(OUT_STEM, "_family_stats.csv"))

# --- Step 9: Alternating phylum strips ---
runs <- rle(key$phylum)
block_end <- cumsum(runs$lengths)
block_start <- block_end - runs$lengths + 1L
blocks <- data.table(phylum = runs$values,
                     ymin = key$y[block_start] - 0.5,
                     ymax = key$y[block_end] + 0.5,
                     fill = STRIP_FILLS[seq_along(runs$values) %% 2L + 1L])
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
    p <- p + geom_text_repel(aes(x = 1.2, y = ymid, label = phylum),
                             hjust = 0, size = 2.6, fontface = "bold", direction = "y",
                             nudge_x = 0.6, min.segment.length = 0, segment.size = 0.25,
                             segment.colour = "gray40", box.padding = 0.08, seed = SEED)
  }
  p
}

make_panel <- function(metric_id, x_label, label_families = FALSE) {
  d <- fam_stats[metric == metric_id]
  d[, dot_colour := fifelse(family == "Bacteroidaceae", BACTEROIDACEAE_TEAL,
                            fifelse(phylum == "Pseudomonadota", PSEUDOMONADOTA_RED, "black"))]
  d[, line_colour := fifelse(family == "Bacteroidaceae", BACTEROIDACEAE_TEAL,
                             fifelse(phylum == "Pseudomonadota", PSEUDOMONADOTA_RED, "gray55"))]
  x_max <- max(d$hi, na.rm = TRUE)
  p <- ggplot(d, aes(y = y)) +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = line_colour), linewidth = 0.55) +
    geom_point(aes(x = median, colour = dot_colour), size = 0.9) +
    scale_colour_identity() +
    scale_x_continuous(expand = expansion(mult = c(0.06, 0.02))) +
    scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
    labs(x = paste(strwrap(x_label, width = 20), collapse = "\n"), y = NULL) +
    theme_minimal(base_size = 8) +
    theme(axis.text.y = element_blank(), axis.title.y = element_blank(),
          axis.text.x = element_text(colour = "black"),
          axis.title.x = element_text(colour = "black", margin = margin(t = 4)),
          panel.grid = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          plot.margin = margin(2, 2, 2, 2))
  if (label_families) {
    lab <- d[family %chin% LABEL_FAMILIES]
    label_x <- x_max * 0.3
    # Bacteroidaceae's interval spans the panel, so its label is dropped below the line.
    p <- p + geom_text_repel(
      data = lab, aes(x = median, label = family),
      nudge_x = label_x - lab$median, nudge_y = fifelse(lab$family == "Bacteroidaceae", -1.2, 0),
      direction = "y", hjust = 0, size = 2.3, fontface = "italic",
      segment.size = 0.25, segment.colour = "gray40", min.segment.length = 0,
      box.padding = 0.15, xlim = c(NA, NA), seed = SEED)
  }
  p
}

tree_panel <- tree_plot +
  scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
  theme(plot.margin = margin(2, 0, 2, 2))

tree_figure <- wrap_plots(
  list(tree_panel, make_strip(),
       make_panel("digestive", "Predicted digestive CAZymes"), make_strip(),
       make_panel("secreted", "Predicted digestive CAZymes with signal peptide"), make_strip(),
       make_panel("host_glycan", "Secreted CAZymes, host glycan"), make_strip(),
       make_panel("pectin", "Secreted CAZymes, pectin", label_families = TRUE), make_strip(TRUE)),
  nrow = 1,
  widths = c(1.1, 0.05, 0.75, 0.05, 0.75, 0.05, 0.75, 0.05, 0.75, 0.9)
)

# --- Step 10: Combine and save ---
FIG_WIDTH <- 9
scatter_height <- 8.5
tree_height <- max(6, n_tips * 0.11)
combined <- wrap_plots(list(wrap_elements(full = p_01pct), wrap_elements(full = tree_figure)),
                       ncol = 1, heights = c(scatter_height, tree_height)) +
  plot_annotation(tag_levels = "A")

total_height <- scatter_height + tree_height
ggsave(paste0(OUT_STEM, ".pdf"), combined, width = FIG_WIDTH, height = total_height, limitsize = FALSE)
ggsave(paste0(OUT_STEM, ".png"), combined, width = FIG_WIDTH, height = total_height, dpi = 200, limitsize = FALSE)
cat(sprintf("Wrote %s.pdf / .png and %s_family_stats.csv\n", OUT_STEM, OUT_STEM))
