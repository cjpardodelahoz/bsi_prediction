#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tidyverse))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
report <- file.path(args[1], "analyses/selection_signatures/pgap2_grid/report")
metrics <- read_tsv(file.path(report, "metrics.tsv"), show_col_types = FALSE) |>
  mutate(
    sensitivity = factor(sensitivity, levels = c("strict", "moderate", "soft")),
    orth_id = factor(sprintf("%.2f", orth_id), levels = c("0.98", "0.95", "0.90")),
    hconf_thre = factor(sprintf("%.2f", hconf_thre), levels = c("1.00", "0.99", "0.95"))
  )
stopifnot(nrow(metrics) == 27L, !anyDuplicated(metrics$run_id))

heatmap <- function(fields, labels, filename, title, digits = 0) {
  data <- metrics |>
    select(sensitivity, orth_id, hconf_thre, all_of(fields)) |>
    pivot_longer(all_of(fields), names_to = "metric", values_to = "value") |>
    mutate(
      metric = factor(metric, levels = fields, labels = labels),
      label = format(round(value, digits), trim = TRUE, big.mark = ",")
    )
  # Independent scales per metric avoid comparing unlike quantities.
  plots <- lapply(levels(data$metric), function(metric_name) {
    ggplot(filter(data, metric == metric_name), aes(orth_id, hconf_thre, fill = value)) +
      geom_tile(color = "white") +
      geom_text(aes(label = label), size = 3.2) +
      facet_wrap(vars(sensitivity), nrow = 1) +
      scale_fill_gradient(low = "#F0F6FA", high = "#4B8FBB") +
      labs(title = paste(title, metric_name, sep = ": "),
           x = "orth_id", y = "hconf_thre", fill = NULL) +
      theme_bw() +
      theme(legend.position = "bottom")
  })
  png(file.path(report, filename), width = 1800, height = 500 * length(plots), res = 170)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(length(plots), 1)))
  for (i in seq_along(plots)) {
    print(plots[[i]], vp = grid::viewport(layout.pos.row = i, layout.pos.col = 1))
  }
  dev.off()
}

heatmap(
  c("groups", "single_copy_core_99", "duplicated_groups"),
  c("Total groups", "Single-copy groups present in >=99%", "Groups with within-genome duplicates"),
  "pangenome_grid.png", "Partition diagnostics"
)
heatmap(
  c("pbp1b_groups_high_confidence", "pbp1b_largest_group_fraction",
    "pbp1b_noncontrol_members", "pbp1b_groups_overlapping_related_pbp_controls"),
  c("Pbp1B groups (high-confidence best hits)", "Fraction in largest Pbp1B group",
    "Additional members in Pbp1B groups", "Pbp1B groups overlapping related-PBP controls"),
  "pbp1b_grid.png", "Pbp1B control", digits = 3
)
heatmap(
  c("baseline_pairs_retained", "run_pairs_in_baseline"),
  c("Baseline co-clustered gene pairs retained", "Run co-clustered pairs also in baseline"),
  "partition_stability.png", "Agreement with baseline", digits = 3
)

cross <- read_tsv(file.path(report, "pbp1b_cross.tsv"), show_col_types = FALSE) |>
  group_by(run_id) |>
  mutate(group = paste0("group ", match(group, unique(group)))) |>
  ungroup() |>
  left_join(select(metrics, run_id, sensitivity, orth_id, hconf_thre), by = "run_id") |>
  mutate(config = paste0("o", orth_id, "/h", hconf_thre))
p <- ggplot(cross, aes(config, genomes, fill = classification)) +
  geom_col() +
  facet_grid(sensitivity ~ group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c(fast_type = "#E69F00", slow_type = "#0072B2",
                               intermediate = "#CC79A7", insufficient_coverage = "grey60")) +
  labs(x = "orth_id / hconf_thre", y = "Best-hit genomes", fill = "Sequence class",
       title = "Pbp1B sequence classes within each run's groups",
       subtitle = "Group numbers are local display labels, not equivalent loci across runs") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
ggsave(file.path(report, "pbp1b_class_partitions.png"), p, width = 14, height = 9, dpi = 180)

writeLines(c(
  "# PGAP2 primary-grid report",
  "",
  "All 27 configurations passed exact gene-coverage and membership/PAV validation.",
  "The default configuration reuses the validated baseline; 26 are new joint runs.",
  "",
  "## Figures",
  "",
  "![Partition size, core membership, and duplication diagnostics.](pangenome_grid.png)",
  "",
  "![Pbp1B retention and potential overmerging diagnostics.](pbp1b_grid.png)",
  "",
  "![Pairwise co-clustering agreement with the default baseline.](partition_stability.png)",
  "",
  "![Allele-class composition of each run's Pbp1B groups.](pbp1b_class_partitions.png)",
  "",
  "## Interpretation",
  "",
  "Raw metrics: [metrics.tsv](metrics.tsv); class counts: [pbp1b_cross.tsv](pbp1b_cross.tsv).",
  "Neither maximum core size nor recovery of Pbp1B alone defines an optimal parameterization.",
  "High-confidence Pbp1B hits have >=90% reference coverage/identity and >=100-bit",
  "separation from the second HMM hit. All-copy metrics retain fragments and FM036.",
  "Additional Pbp1B-group members are genes outside the 639 baseline Pbp1B-like",
  "members; this flags changes for inspection, not proven erroneous merging.",
  "The related-PBP controls are baseline groups clust_297 and clust_14839:",
  "their independence is provisional, not experimentally validated orthology.",
  "Baseline pair retention falling suggests splitting; run-pair agreement falling",
  "suggests merging relative to baseline. Neither baseline nor its pairs are truth.",
  "These gene-pair-weighted metrics emphasize large families and are not an",
  "independent accuracy benchmark. Cluster names are run-specific."
), file.path(report, "report.md"))

table_lines <- vapply(seq_len(nrow(metrics)), function(i) {
  row <- metrics[i, ]
  paste0("| ", row$run_id, " | ", row$groups, " | ", row$single_copy_core_99,
         " | ", row$duplicated_groups, " | ", row$pbp1b_groups_high_confidence,
         " | ", row$pbp1b_noncontrol_members, " |")
}, character(1))
cat(paste(c(
  "",
  "## Configuration results",
  "",
  paste0("Total group counts range from ", min(metrics$groups), " to ", max(metrics$groups), "."),
  paste0(sum(metrics$pbp1b_groups_high_confidence == 1),
         "/27 configurations put all high-confidence best-hit Pbp1B candidates in one group."),
  "This is a control outcome, not a sufficient parameter-selection criterion.",
  "",
  "| Configuration | Total groups | Single-copy >=99% core | Duplicated groups | High-confidence Pbp1B groups | Additional Pbp1B-group members |",
  "|---|---:|---:|---:|---:|---:|",
  table_lines
), collapse = "\n"), "\n", file = file.path(report, "report.md"), append = TRUE)
