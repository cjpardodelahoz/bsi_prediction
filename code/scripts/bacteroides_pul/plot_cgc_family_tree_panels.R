#!/usr/bin/env Rscript
# Family-level CGC content figure, v2 layout: ladderized GTDB family tree on the
# left and four aligned distribution panels on the right.
#
# Panels (tree-proximal to tree-distal):
#   1. digestive CGCs per genome (CGCs holding at least one GH/PL/CE gene)
#   2. digestive CGCs per genome holding at least one secreted digestive CAZyme
#   3. secreted digestive CAZymes annotated as host-glycan active
#   4. secreted digestive CAZymes annotated as pectin active
#
# Substrates come from the dbCAN-sub subfamily "Substrate" (high-level) field,
# compiled by code/scripts/bacteroides_pul/compile_dbcansub_substrates.sh.
#
# Self-contained: does not read or modify anything used by the original
# single-panel figure in bacteroides_pul.qmd.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(ape)
  library(ggtree)
})

CGC_FILE     <- "analyses/bacteroides_pul/mag_pul_summary/compiled_cgcs.tsv"
SIGNALP_FILE <- "analyses/bacteroides_pul/mag_pul_summary/compiled_signalp.tsv"
DBCANSUB_FILE<- "analyses/bacteroides_pul/mag_pul_summary/compiled_dbcansub_substrates.tsv.gz"
GTDB_FILE    <- "analyses/enterococcus_diversity_II/binning/short/isabl1/gtdb/gtdbtk.bac120.summary.tsv"
CHECKM_FILE  <- "analyses/bacteroides_pul/checkm2/quality_report.tsv"
TREE_FILE    <- "analyses/bacteroides_pul/mag_pul_summary/bac120_r226.tree"
TAXONOMY_FILE<- "analyses/bacteroides_pul/mag_pul_summary/bac120_taxonomy_r226.tsv"
OUT_STEM     <- "document/plots/cgc_family_tree_panels"

SEED <- 1
STRIP_FILLS <- c("gray82", "gray45")
# Same teal/red used for Bacteroidaceae and Pseudomonadota in the BSI-prediction plots.
BACTEROIDACEAE_TEAL <- "#4ae1d9"
PSEUDOMONADOTA_RED <- "#e15454"
LABEL_FAMILIES <- c("Bacteroidaceae", "Akkermansiaceae", "Tannerellaceae",
                    "Enterobacteriaceae", "Pseudomonadaceae")

split_ranks <- function(dt, col) {
  ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")
  parts <- tstrsplit(dt[[col]], ";", fixed = TRUE)
  for (i in seq_along(ranks)) {
    value <- if (i <= length(parts)) parts[[i]] else NA_character_
    dt[, (ranks[i]) := sub("^[a-z]__", "", value)]
  }
  # Prevotellaceae is split across placeholder families in the MAG taxonomy
  dt[grepl("revotella", genus), family := "Prevotellaceae"]
  invisible(dt)
}

# --- Step 1: MAG taxonomy and assembly QC ---
cat("Reading MAG taxonomy and QC...\n")
gtdb <- fread(GTDB_FILE, sep = "\t", quote = "")
checkm <- fread(CHECKM_FILE, sep = "\t", quote = "")
full_report <- merge(gtdb[, .(mag = user_genome, classification)],
                     checkm[, .(mag = Name, Completeness, Contamination, Contig_N50)],
                     by = "mag", all.x = TRUE)
split_ranks(full_report, "classification")
quality <- full_report[Contamination <= 10 & Completeness >= 90 & Contig_N50 >= 50000 &
                         !is.na(family) & family != "UBA932"]
cat(sprintf("Quality-filtered MAGs: %d across %d families\n", nrow(quality), uniqueN(quality$family)))

# --- Step 2: digestive CAZyme genes inside CGCs ---
cat("Reading compiled CGCs...\n")
cgc <- fread(CGC_FILE, sep = "\t", quote = "",
             select = c("mag", "CGC#", "Gene Type", "Protein ID", "Gene Annotation"),
             col.names = c("mag", "cgc_id", "gene_type", "protein_id", "annotation"))
cgc <- cgc[mag %chin% quality$mag]

# Same convention as the original figure: drop any CGC containing a glycosyltransferase.
gt_cgcs <- unique(cgc[grepl("GT", annotation, fixed = TRUE), .(mag, cgc_id)])
cgc <- cgc[!gt_cgcs, on = .(mag, cgc_id)]
caz <- cgc[gene_type == "CAZyme"]

ann <- caz$annotation
subfam <- sub("^[^|]*\\|", "", ann)
n_pipe <- lengths(regmatches(ann, gregexpr("|", ann, fixed = TRUE)))
needs_scan <- which(n_pipe != 1L & grepl("GH|PL|CE", ann))
if (length(needs_scan)) {
  scanned <- vapply(strsplit(ann[needs_scan], "|", fixed = TRUE), function(fields) {
    hit <- fields[grepl("GH|PL|CE", fields)]
    if (!length(hit)) return(NA_character_)
    sub("\\+.*$", "", hit[1])
  }, character(1))
  subfam[needs_scan] <- fifelse(is.na(scanned), subfam[needs_scan], scanned)
}
caz[, cazy_subfam := subfam]
caz <- caz[grepl("GH|PL|CE", cazy_subfam)]
caz[, cazy_fam := sub("_.*$", "", cazy_subfam)]
cat(sprintf("Digestive CAZyme genes in CGCs: %d across %d CGCs\n", nrow(caz), nrow(unique(caz[, .(mag, cgc_id)]))))

# --- Step 3: signal-peptide calls ---
cat("Reading compiled SignalP...\n")
sp <- fread(SIGNALP_FILE, sep = "\t", quote = "", select = c("mag", "# ID", "Prediction"),
            col.names = c("mag", "full_id", "prediction"))
sp[, protein_id := tstrsplit(full_id, "|", fixed = TRUE, keep = 3L)]
sp <- unique(sp[, .(mag, protein_id, secreted = prediction != "OTHER")])
caz <- merge(caz, sp, by = c("mag", "protein_id"), all.x = TRUE, sort = FALSE)
caz[is.na(secreted), secreted := FALSE]

# --- Step 4: dbCAN-sub high-level substrate annotation ---
cat("Reading compiled dbCAN-sub substrates...\n")
dbsub <- fread(DBCANSUB_FILE, sep = "\t", quote = "")
dbsub[, cazy_fam := sub("_.*$", "", subfam)]
dbsub[, host_glycan := grepl("(^|,[[:space:]]*)host glycan([[:space:]]*,|$)", substrate)]
dbsub[, pectin := grepl("(^|,[[:space:]]*)pectin([[:space:]]*,|$)", substrate)]
dbsub <- dbsub[host_glycan | pectin,
               .(host_glycan = any(host_glycan), pectin = any(pectin)),
               by = .(mag, protein_id, cazy_fam)]
caz <- merge(caz, dbsub, by = c("mag", "protein_id", "cazy_fam"), all.x = TRUE, sort = FALSE)
caz[is.na(host_glycan), host_glycan := FALSE]
caz[is.na(pectin), pectin := FALSE]

# --- Step 5: per-genome counts ---
mag_counts <- caz[, .(
  n_digestive_cgcs          = uniqueN(cgc_id),
  n_digestive_cgcs_secreted = uniqueN(cgc_id[secreted]),
  n_secreted_hostglycan     = sum(secreted & host_glycan),
  n_secreted_pectin         = sum(secreted & pectin)
), by = mag]
mag_counts <- merge(mag_counts, quality[, .(mag, family)], by = "mag")

# --- Step 6: family tree from GTDB r226 ---
cat("Building family tree...\n")
bac120_tree <- read.tree(TREE_FILE)
bac120_tax <- fread(TAXONOMY_FILE, sep = "\t", header = FALSE,
                    col.names = c("genome", "classification"))
split_ranks(bac120_tax, "classification")

set.seed(SEED)
key <- bac120_tax[family %chin% unique(mag_counts$family) & genome %chin% bac120_tree$tip.label]
key <- key[, .SD[sample(.N, 1)], by = family][, .(genome, family, phylum)]

family_tree <- ladderize(keep.tip(bac120_tree, key$genome))
tree_plot <- ggtree(family_tree, ladderize = FALSE, size = 0.35)
tips <- as.data.table(tree_plot$data)[isTip == TRUE, .(genome = label, y)]
key <- merge(key, tips, by = "genome")
setorder(key, y)
n_tips <- nrow(key)
y_limits <- c(0.5, n_tips + 0.5)
cat(sprintf("Families on the tree: %d\n", n_tips))

# --- Step 7: family-level distributions ---
stats <- merge(mag_counts, key[, .(family, y, phylum)], by = "family")
metrics <- c("n_digestive_cgcs", "n_digestive_cgcs_secreted", "n_secreted_hostglycan", "n_secreted_pectin")
long <- melt(stats, id.vars = c("family", "y", "phylum"), measure.vars = metrics,
             variable.name = "metric", value.name = "count")
fam_stats <- long[, .(
  n_mags = .N,
  median = as.numeric(median(count, na.rm = TRUE)),
  lo = as.numeric(quantile(count, 0.025, na.rm = TRUE)),
  hi = as.numeric(quantile(count, 0.975, na.rm = TRUE))
), by = .(family, y, phylum, metric)]

# --- Step 8: alternating phylum blocks in tip order ---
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

make_panel <- function(metric_id, x_label, wrap_width = 20, label_families = FALSE) {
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
    labs(x = paste(strwrap(x_label, width = wrap_width), collapse = "\n"), y = NULL) +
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

  if (label_families) {
    lab <- d[family %chin% LABEL_FAMILIES]
    beside <- lab[family != "Bacteroidaceae"]
    # Bacteroidaceae reaches the right edge, so its label sits above the interval.
    above <- lab[family == "Bacteroidaceae"]
    p <- p +
      geom_text(data = beside, aes(x = hi + x_max * 0.03, label = family),
                hjust = 0, size = 2.3, fontface = "italic") +
      geom_segment(data = above, aes(x = hi, xend = hi, y = y + 0.35, yend = y + 1.2),
                   linewidth = 0.25, colour = "gray40") +
      geom_text(data = above, aes(x = hi, y = y + 1.7, label = family),
                hjust = 1, size = 2.3, fontface = "italic")
  }
  p
}

tree_panel <- tree_plot +
  scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
  theme(plot.margin = margin(2, 0, 2, 2))

panels <- list(
  make_panel("n_digestive_cgcs", "Digestive CGCs"),
  make_panel("n_digestive_cgcs_secreted", "Digestive CGCs with secreted CAZymes"),
  make_panel("n_secreted_hostglycan", "Secreted CAZymes, host glycan"),
  make_panel("n_secreted_pectin", "Secreted CAZymes, pectin", label_families = TRUE)
)

figure <- wrap_plots(
  list(tree_panel, make_strip(), panels[[1]], make_strip(), panels[[2]],
       make_strip(), panels[[3]], make_strip(), panels[[4]], make_strip(TRUE)),
  nrow = 1,
  widths = c(1.1, 0.05, 0.75, 0.05, 0.75, 0.05, 0.75, 0.05, 0.75, 0.9)
)

dir.create(dirname(OUT_STEM), showWarnings = FALSE, recursive = TRUE)
height <- max(6, n_tips * 0.11)
ggsave(paste0(OUT_STEM, ".pdf"), figure, width = 11, height = height, limitsize = FALSE)
ggsave(paste0(OUT_STEM, ".png"), figure, width = 11, height = height, dpi = 200, limitsize = FALSE)
fwrite(fam_stats[order(metric, -y)], paste0(OUT_STEM, "_family_stats.csv"))

cat(sprintf("Wrote %s.pdf / .png and %s_family_stats.csv\n", OUT_STEM, OUT_STEM))
