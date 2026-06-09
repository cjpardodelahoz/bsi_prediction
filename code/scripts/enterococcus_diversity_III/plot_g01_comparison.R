#!/usr/bin/env Rscript
# plot_g01_comparison.R
# Phase IX-A supplement: structural comparison of G01-L and G01-S plasmids.
#
# Uses the all-vs-all BLASTn results from blastn_plasmids.sh to plot alignment
# blocks from each G01 contig against the largest reference (EFMCP20_2, 268,711 bp).
# This reveals which portion of the reference each backbone represents (deletions
# vs insertions) and confirms that G01-S maps to a conserved sub-region.
#
# Outputs:
#   analyses/enterococcus_diversity_III/figures/fig_g01_comparison.pdf/png

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(forcats)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
ROOT      <- "/Users/pardodc/projects/bsi_prediction"
BLAST_TSV <- file.path(ROOT, "analyses/enterococcus_diversity_III/plasmid_clustering/blastn_all_vs_all.tsv")
GROUPS_TSV <- file.path(ROOT, "analyses/enterococcus_diversity_III/plasmid_clustering/plasmid_groups.tsv")
FIG_DIR   <- file.path(ROOT, "analyses/enterococcus_diversity_III/figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Reference contig: the largest G01-L (EFMCP20_2, 268,711 bp from cp20)
REF_CONTIG <- "EFMCP20_2"
REF_LEN    <- 268711

# ── Load data ─────────────────────────────────────────────────────────────────
blast_cols <- c("qseqid","sseqid","pident","length","mismatch","gapopen",
                "qstart","qend","sstart","send","evalue","bitscore","qlen","slen")
blast <- read_tsv(BLAST_TSV, col_names = blast_cols, comment = "#",
                  show_col_types = FALSE)

groups <- read_tsv(GROUPS_TSV, show_col_types = FALSE)

# ── Select G01 contigs ────────────────────────────────────────────────────────
g01 <- groups %>% filter(group == "G01")

# G01-L: the large backbone contigs (>100 kb non-fragment circular or large linear)
# G01-S: the small circular elements (~55-65 kb, all circular)
g01 <- g01 %>%
  mutate(sub = case_when(
    size_bp > 100000 ~ "G01-L",
    size_bp <= 100000 & topology == "circular" ~ "G01-S",
    TRUE ~ "fragment"
  ))

# Only keep G01-L and G01-S (skip assembly fragments and the ref itself)
g01_query <- g01 %>%
  filter(sub %in% c("G01-L","G01-S"), contig_id != REF_CONTIG)

# ── Build isolate labels ──────────────────────────────────────────────────────
iso_st <- c(
  cp18="ST18", cp19="ST18", cp20="ST18", cp21="ST18", cp23="ST18",
  cp30="ST736", cp31="ST736", cp32="ST736", cp33="ST736"
)

g01_query <- g01_query %>%
  mutate(
    label = sprintf("%s  %s  %s bp",
                    isolate, sub,
                    formatC(size_bp, format="d", big.mark=",")),
    ST = iso_st[isolate]
  )

# Order rows: G01-L first, then G01-S; within each, ST18 before ST736, by size desc
g01_query <- g01_query %>%
  arrange(factor(sub, c("G01-L","G01-S")), factor(ST, c("ST18","ST736")), desc(size_bp))

g01_query$label <- factor(g01_query$label, levels = rev(unique(g01_query$label)))

# ── Extract BLAST alignments: query vs REF_CONTIG ────────────────────────────
hits <- blast %>%
  filter(sseqid == REF_CONTIG,
         qseqid %in% g01_query$contig_id,
         pident >= 90) %>%
  left_join(g01_query %>% select(contig_id, label, sub, ST, size_bp),
            by = c("qseqid" = "contig_id")) %>%
  mutate(
    # Normalise subject coordinates so sstart < send
    ref_start = pmin(sstart, send),
    ref_end   = pmax(sstart, send)
  )

cat(sprintf("[INFO] %d BLAST HSPs found (query vs %s, pident >= 90%%)\n",
            nrow(hits), REF_CONTIG))

# ── Build coverage summary per query ─────────────────────────────────────────
# What fraction of the reference is covered by each query?
coverage_summary <- hits %>%
  group_by(qseqid, label, sub, ST, size_bp) %>%
  summarise(
    n_hsp       = n(),
    ref_covered = {
      ivs <- IRanges::IRanges(start = ref_start, end = ref_end)
      sum(IRanges::width(IRanges::reduce(ivs)))
    },
    pct_ref     = ref_covered / REF_LEN * 100,
    mean_pident = mean(pident),
    .groups = "drop"
  ) %>%
  arrange(sub, ST, desc(size_bp))

# Fallback if IRanges not available: simple sum
if (!requireNamespace("IRanges", quietly = TRUE)) {
  coverage_summary <- hits %>%
    group_by(qseqid, label, sub, ST, size_bp) %>%
    summarise(
      n_hsp       = n(),
      ref_covered = sum(ref_end - ref_start + 1),
      pct_ref     = ref_covered / REF_LEN * 100,
      mean_pident = mean(pident),
      .groups = "drop"
    ) %>%
    arrange(sub, ST, desc(size_bp))
}

cat("[INFO] Coverage summary:\n")
print(coverage_summary %>% select(qseqid, sub, ST, size_bp, ref_covered, pct_ref, mean_pident))

# ── Main figure: alignment blocks on reference ────────────────────────────────
# Each row = one query; rectangles show aligned segments on the reference

# Add a y-position for each query label
label_order  <- levels(g01_query$label)
label_ypos   <- setNames(seq_along(label_order), label_order)

hits_plot <- hits %>%
  mutate(y = label_ypos[as.character(label)])

# Colour by sub-element type × ST
sub_st_colours <- c(
  "G01-L ST18"  = "#2166ac",
  "G01-L ST736" = "#4dac26",
  "G01-S ST18"  = "#74add1",
  "G01-S ST736" = "#a6d96a"
)
hits_plot$col_key <- paste(hits_plot$sub, hits_plot$ST)

# Reference genome bar
ref_bar <- data.frame(y = 0, ref_start = 1, ref_end = REF_LEN,
                      col_key = "Reference")
ref_colour <- c("Reference" = "grey80")
all_colours <- c(sub_st_colours, ref_colour)

# Build y-axis labels dataframe
y_labels <- g01_query %>%
  mutate(y = label_ypos[as.character(label)]) %>%
  select(y, label)
y_labels <- bind_rows(data.frame(y=0, label="Reference (EFMCP20_2\n268,711 bp)"), y_labels)

fig_blocks <- ggplot() +
  # Reference bar
  geom_rect(data = ref_bar,
            aes(xmin = ref_start, xmax = ref_end, ymin = y - 0.35, ymax = y + 0.35,
                fill = col_key), alpha = 0.5) +
  # Query alignment blocks
  geom_rect(data = hits_plot,
            aes(xmin = ref_start, xmax = ref_end, ymin = y - 0.35, ymax = y + 0.35,
                fill = col_key, alpha = pident/100)) +
  scale_fill_manual(
    values = all_colours,
    name   = "Element / ST"
  ) +
  scale_alpha_continuous(range = c(0.5, 1), guide = "none") +
  scale_x_continuous(
    labels = function(x) paste0(round(x/1e3), " kb"),
    expand = c(0.01, 0),
    name   = paste0("Position on reference (EFMCP20_2, ", formatC(REF_LEN, format="d", big.mark=","), " bp)")
  ) +
  scale_y_continuous(
    breaks = y_labels$y,
    labels = y_labels$label,
    expand = c(0.04, 0)
  ) +
  # Vertical lines every 50 kb
  geom_vline(xintercept = seq(0, REF_LEN, by = 50000),
             colour = "grey85", linewidth = 0.3) +
  # Separator between G01-L and G01-S
  {
    n_L  <- sum(g01_query$sub == "G01-L")
    n_S  <- sum(g01_query$sub == "G01-S")
    if (n_L > 0 && n_S > 0) {
      max_S_y <- max(label_ypos[as.character(g01_query$label[g01_query$sub == "G01-S"])])
      min_L_y <- min(label_ypos[as.character(g01_query$label[g01_query$sub == "G01-L"])])
      sep_y <- (max_S_y + min_L_y) / 2
      geom_hline(yintercept = sep_y, linetype = "dashed", colour = "grey60")
    } else {
      geom_blank()
    }
  } +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.y        = element_text(size = 9),
    legend.position    = "right"
  ) +
  labs(
    title    = "G01 plasmid family: alignment of all members to largest reference",
    subtitle = paste0("BLASTn HSPs ≥90% identity; opacity ∝ % identity; reference = EFMCP20_2 (", 
                      formatC(REF_LEN, format="d", big.mark=","), " bp)")
  )

# ── Save ─────────────────────────────────────────────────────────────────────
ggsave(file.path(FIG_DIR, "fig_g01_comparison.pdf"), fig_blocks,
       width = 13, height = 7, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "fig_g01_comparison.png"), fig_blocks,
       width = 13, height = 7, dpi = 200)

cat(sprintf("[DONE] Figures saved: fig_g01_comparison.pdf/png\n"))
