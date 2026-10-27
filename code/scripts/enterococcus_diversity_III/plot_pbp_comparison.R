#!/usr/bin/env Rscript
#
# plot_pbp_comparison.R
# Phase IV Prong 4 — Visualise PBP and cell wall gene pairwise AA identity
#
# Inputs:
#   analyses/enterococcus_diversity_III/class_a_pbp/within_patient_summary.tsv
#   analyses/enterococcus_diversity_III/class_a_pbp/pbp_presence_absence.tsv
#   analyses/enterococcus_diversity_III/cell_wall_survey/cell_wall_presence_absence.tsv
#   analyses/enterococcus_diversity_III/cell_wall_survey/blastp/*_all_vs_all.tsv
#
# Outputs (analyses/enterococcus_diversity_III/figures/):
#   fig_pbp_identity_heatmap.pdf/png   — within-patient %AA identity heatmap
#   fig_cell_wall_pa.pdf/png           — presence/absence of flagged cell wall genes

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(forcats)
})

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
ANA    <- "analyses/enterococcus_diversity_III"
CL_DIR <- file.path(ANA, "class_a_pbp")
CW_DIR <- file.path(ANA, "cell_wall_survey")
OUT    <- file.path(ANA, "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. Within-patient PBP identity heatmap
# ---------------------------------------------------------------------------
wp <- read.delim(file.path(CL_DIR, "within_patient_summary.tsv"), stringsAsFactors = FALSE)

# Clean up gene labels and pair labels
wp <- wp %>%
  mutate(
    gene_label = case_when(
      gene == "pona"   ~ "ponA",
      gene == "pbpa"   ~ "pbpA",
      gene == "pbp1b"  ~ "pbp1B",
      gene == "pbp2a"  ~ "pbp2A",
      gene == "pbp2b"  ~ "pbp2B",
      gene == "pbp2b2" ~ "pbp2B2",
      gene == "pbp5"   ~ "pbp5",
      gene == "daca"   ~ "dacA",
      gene == "ddla"   ~ "ddlA",
      gene == "ftsw"   ~ "ftsW",
      gene == "ftsw3"  ~ "ftsW3",
      gene == "lrga"   ~ "lrgA",
      gene == "lrgb"   ~ "lrgB",
      gene == "mura"   ~ "murA",
      gene == "murb"   ~ "murB",
      gene == "murc"   ~ "murC",
      gene == "murd"   ~ "murD",
      gene == "mure"   ~ "murE",
      gene == "murf"   ~ "murF",
      gene == "murg"   ~ "murG",
      TRUE             ~ gene
    ),
    pair_label = case_when(
      grepl("novelST_vs_ST789",    within_patient_pair) ~ "Patient 1044\nFast vs slow",
      grepl("ST18_vs_ST736$",      within_patient_pair) ~ "Patient 1179\nFast vs slow",
      grepl("ST18_vs_ST736_I",     within_patient_pair) ~ "Patient 1179\nST18 vs ST736 (1179I)",
      TRUE ~ within_patient_pair
    )
  ) %>%
  # Drop tgt (false positive — tRNA transglycosylase) and unknown
  filter(!gene %in% c("tgt", "unknown")) %>%
  # Drop the redundant third within-patient pair (1179I vs ST18 duplicates the
  # 1179C ST18-vs-ST736 comparison already shown in the second column)
  filter(!grepl("ST18_vs_ST736_I", within_patient_pair))

# Keep only first occurrence per gene×pair (best hit) to avoid duplicates
wp_dedup <- wp %>%
  group_by(pair_label, gene_label) %>%
  slice_max(pident, n = 1, with_ties = FALSE) %>%
  ungroup()

# Sort all genes independently by identity within each patient panel.
pair_order <- c("Patient 1179\nFast vs slow", "Patient 1044\nFast vs slow")
pbp_genes   <- c("ponA", "pbp1B", "pbp2A", "pbp2B", "pbp2B2", "pbpA", "pbp5")
cw_genes    <- c("dacA", "ddlA", "murA", "murB", "murC", "murD", "murE", "murF", "murG",
                 "ftsW", "ftsW3", "lrgA", "lrgB")
gene_order  <- c(pbp_genes, cw_genes)
present_genes <- intersect(gene_order, unique(wp_dedup$gene_label))
wp_dedup <- wp_dedup %>%
  filter(gene_label %in% present_genes) %>%
  arrange(match(pair_label, pair_order), pident, match(gene_label, gene_order)) %>%
  mutate(
    pair_label = factor(pair_label, levels = pair_order),
    gene_panel = paste(pair_label, gene_label, sep = "___"),
    gene_panel = factor(gene_panel, levels = rev(unique(gene_panel)))
  )
gene_panel_labels <- setNames(wp_dedup$gene_label, as.character(wp_dedup$gene_panel))

# Main heatmap
# Styling matched to plot_pbp1b_lollipop.R: theme_minimal with framed columns,
# no gridlines, base_size 12, black text throughout, top legend, ~3mm in-tile
# labels, tile borders at the same linewidth as the lollipop's backbone rect.
pct_label_size_mm <- 3.0           # in-tile % identity label size (mm, geom_text units) -- matches lollipop mutation labels
axis_label_size_pt <- 11           # shared X/Y axis label size (pt)
base_size_pt        <- 12          # matches theme_minimal(base_size = 12) in plot_pbp1b_lollipop.R

p_heatmap <- ggplot(wp_dedup, aes(x = pair_label, y = gene_panel, fill = pident)) +
  facet_wrap(vars(pair_label), nrow = 1, scales = "free") +
  scale_y_discrete(labels = gene_panel_labels) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(mismatch > 0,
                               paste0(round(pident, 1), "% (", mismatch, " AA)"),
                               "100%")),
            size = pct_label_size_mm, colour = "black") +
  scale_fill_gradientn(
    colours = c("#d73027", "#fc8d59", "#fee090", "#ffffbf", "#e0f3f8", "#4575b4"),
    values  = c(0, 0.93, 0.97, 0.99, 0.999, 1),
    limits  = c(95, 100),
    oob     = scales::squish,
    name    = "% AA identity"
  ) +
  labs(x = NULL, y = NULL) +
  guides(fill = guide_colorbar(direction = "horizontal", title.position = "top",
                                barwidth = unit(5, "cm"), barheight = unit(0.3, "cm"))) +
  theme_minimal(base_size = base_size_pt) +
  theme(
    text             = element_text(colour = "black"),
    axis.text.x      = element_text(angle = 0, hjust = 0.5, colour = "black", size = axis_label_size_pt),
    axis.text.y      = element_text(colour = "black", face = "italic", size = axis_label_size_pt),
    legend.text      = element_text(colour = "black", size = base_size_pt * 0.8),
    legend.title     = element_text(colour = "black", size = base_size_pt),
    legend.position  = "top",
    panel.grid       = element_blank(),
    strip.text       = element_blank(),
    panel.spacing.x  = unit(0.3, "cm"),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    axis.ticks       = element_blank()
  )

ggsave(file.path(OUT, "fig_pbp_identity_heatmap.pdf"), p_heatmap, width = 4.4, height = 5.4)
ggsave(file.path(OUT, "fig_pbp_identity_heatmap.png"), p_heatmap, width = 4.4, height = 5.4, dpi = 300)
dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave("document/plots/fig_pbp_identity_heatmap.pdf", p_heatmap, width = 4.4, height = 5.4)
message("[OK] fig_pbp_identity_heatmap")

# ---------------------------------------------------------------------------
# 2. Cell wall gene presence/absence — flagged genes only
# ---------------------------------------------------------------------------
cw_pa <- read.delim(file.path(CW_DIR, "cell_wall_presence_absence.tsv"),
                    stringsAsFactors = FALSE, check.names = FALSE)

# Keep only flagged genes (absent_in_some or copy_variation)
cw_pa_flag <- cw_pa %>%
  filter(note != "" & !grepl("^product:", canonical_gene))

if (nrow(cw_pa_flag) > 0) {
  genome_cols <- setdiff(colnames(cw_pa_flag), c("canonical_gene", "n_genomes_present", "note"))

  # Annotate genome columns with ST info
  st_map <- c(
    "1044E_novelST" = "NovelST", "1044N_ST789" = "ST789",
    "1179C_ST18"    = "ST18",    "1179C_ST736"  = "ST736",
    "1179I_ST736"   = "ST736",
    "cp18" = "ST18", "cp19" = "ST18", "cp20" = "ST18", "cp21" = "ST18", "cp23" = "ST18",
    "cp30" = "ST736","cp31" = "ST736","cp32" = "ST736","cp33" = "ST736"
  )

  pa_long <- cw_pa_flag %>%
    pivot_longer(cols = all_of(genome_cols), names_to = "genome", values_to = "status") %>%
    mutate(
      ST       = st_map[genome],
      present  = status != "absent",
      status_f = case_when(
        status == "absent"            ~ "Absent",
        grepl("chromosome", status)  ~ "Chromosome",
        grepl("plasmid",    status)  ~ "Plasmid",
        TRUE                         ~ "Present"
      ),
      gene_label = canonical_gene,
      genome_f   = factor(genome, levels = genome_cols)
    )

  # Order genes: absent_in_some first, then copy_variation
  gene_order_flag <- cw_pa_flag %>%
    arrange(note, canonical_gene) %>%
    pull(canonical_gene) %>%
    unique()

  pa_long <- pa_long %>%
    mutate(gene_label = factor(gene_label, levels = gene_order_flag))

  p_cw_pa <- ggplot(pa_long, aes(x = genome_f, y = gene_label, fill = status_f)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_manual(
      values = c("Absent" = "grey85", "Chromosome" = "#4e79a7",
                 "Plasmid" = "#f28e2b", "Present" = "#4e79a7"),
      name = "Location"
    ) +
    # ST separators
    geom_vline(xintercept = 5.5,  linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_vline(xintercept = 2.5,  linetype = "dotted",  colour = "grey70", linewidth = 0.3) +
    labs(x = NULL, y = NULL,
         title = "Cell wall gene presence/absence — flagged genes",
         subtitle = "Genes absent from ≥1 genome or showing copy number variation") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 9),
      plot.title  = element_text(size = 10, face = "bold")
    )

  ggsave(file.path(OUT, "fig_cell_wall_pa.pdf"), p_cw_pa, width = 10, height = 8)
  ggsave(file.path(OUT, "fig_cell_wall_pa.png"), p_cw_pa, width = 10, height = 8, dpi = 200)
  message("[OK] fig_cell_wall_pa")
} else {
  message("[SKIP] No flagged genes to plot in cell_wall_presence_absence.tsv")
}

message("[DONE] plot_pbp_comparison.R")
