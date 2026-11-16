#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tidyverse))
root <- "/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery"
audit <- "/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery_audit"
report <- file.path(root, "report")
metrics <- read_tsv(file.path(report, "locus_metrics.tsv"), show_col_types = FALSE)
stability <- read_tsv(file.path(report, "stability.tsv"), show_col_types = FALSE)
ranking <- read_tsv(file.path(report, "candidate_ranking.tsv"), show_col_types = FALSE)
loci <- read_tsv(file.path(audit, "locus_audit.tsv"), show_col_types = FALSE)
stopifnot(nrow(metrics) == 1600L, !anyDuplicated(metrics$group))
theme_set(theme_bw(base_size = 12))

flow <- tibble(
  stage = factor(c("PGAP2 groups", "Occupancy eligible", "Protein-QC eligible", "Clusterable"),
                 levels = c("PGAP2 groups", "Occupancy eligible", "Protein-QC eligible", "Clusterable")),
  count = c(nrow(loci), sum(loci$presequence_eligible), nrow(metrics),
            sum(metrics$clustering_status == "ok"))
)
p <- ggplot(flow, aes(stage, count)) + geom_col(fill = "#4B8FBB") +
  geom_text(aes(label = scales::comma(count)), vjust = -0.3) +
  scale_y_continuous(expand = expansion(mult = c(0, .1))) +
  labs(x = NULL, y = "Loci", title = "Locus eligibility and clustering")
ggsave(file.path(report, "eligibility.png"), p, width = 8, height = 5, dpi = 180)

p <- ggplot(metrics, aes(unique_proteins)) + geom_histogram(binwidth = 2, fill = "#4B8FBB", color = "white") +
  labs(x = "Unique exact proteins after overlap filtering", y = "Loci",
       title = "Exact protein diversity", subtitle = "Exact sequences are not allelic families")
ggsave(file.path(report, "exact_variants.png"), p, width = 8, height = 5, dpi = 180)

s <- stability |> filter(method == "complete") |>
  mutate(threshold_label = factor(threshold, levels = sort(unique(threshold))),
         family_category = factor(if_else(major_families >= 5, "5+", as.character(major_families)),
                                  levels = c("0", "1", "2", "3", "4", "5+")))
p <- ggplot(s, aes(threshold_label, fill = family_category)) + geom_bar() +
  labs(x = "Amino-acid mismatch fraction", y = "Clusterable loci",
       fill = "Major families", title = "Family counts across distance thresholds",
       subtitle = "Major: >=5% of callable genomes and >=10 genomes; complete linkage")
ggsave(file.path(report, "families_by_threshold.png"), p, width = 9, height = 5.5, dpi = 180)

one <- stability |> filter(method == "complete", abs(threshold - .01) < 1e-10)
two <- stability |> filter(method == "complete", abs(threshold - .02) < 1e-10)
frequency_data <- bind_rows(one, two) |> filter(!is.na(major_between_mean))
family_levels <- sort(unique(frequency_data$major_families))
frequency_xlim <- range(frequency_data$f2)
frequency_ylim <- range(frequency_data$major_between_mean)

plot_frequency <- function(data, cutoff, filename) {
  pbp_frequency <- data |> filter(group == "clust_2771")
  stopifnot(nrow(pbp_frequency) == 1L, !is.na(pbp_frequency$f2),
            !is.na(pbp_frequency$major_between_mean))
  p <- ggplot(data |> filter(!is.na(major_between_mean)),
              aes(f2, major_between_mean, color = factor(major_families, levels = family_levels))) +
    geom_point(alpha = .55) +
    geom_point(data = pbp_frequency,
               aes(fill = factor(major_families, levels = family_levels)),
               shape = 21, size = 3.5, color = "black", stroke = 1, show.legend = FALSE) +
    geom_segment(data = pbp_frequency,
                 aes(x = f2, y = major_between_mean,
                     xend = f2 + .025, yend = major_between_mean + .018),
                 color = "black", linewidth = .45, inherit.aes = FALSE) +
    geom_label(data = pbp_frequency,
               aes(x = f2 + .025, y = major_between_mean + .018, label = "Pbp1B"),
               hjust = 0, color = "black", fill = "white", label.size = .2,
               size = 3.5, inherit.aes = FALSE) +
    scale_color_discrete(drop = FALSE) +
    scale_fill_discrete(drop = FALSE, guide = "none") +
    coord_cartesian(xlim = frequency_xlim, ylim = frequency_ylim) +
    labs(x = "Second-largest family frequency", y = "Mean between-major-family AA distance",
         color = "Major families", title = paste0("Frequency and family separation at ", cutoff),
         subtitle = "Only loci with at least two major families have a between-family distance")
  ggsave(file.path(report, filename), p, width = 8, height = 5.5, dpi = 180)
}
plot_frequency(one, "1%", "frequency_separation.png")
plot_frequency(two, "2%", "frequency_separation_2pct.png")

p <- ggplot(one |> filter(!is.na(st_balanced_f2_median)),
            aes(f2, st_balanced_f2_median)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(alpha = .4, color = "#0072B2") +
  labs(x = "Raw second-family frequency", y = "ST-balanced median second-family frequency",
       title = "Sensitivity to sequence-type representation at 1%",
       subtitle = "100 draws of one genome per known ST; unknown STs omitted")
ggsave(file.path(report, "st_balancing.png"), p, width = 7, height = 6, dpi = 180)

p <- ggplot(metrics |> filter(!is.na(nt_pi), !is.na(mean_pairwise_aa)),
            aes(nt_pi, mean_pairwise_aa)) +
  geom_point(alpha = .4, color = "#4B8FBB") +
  labs(x = "Mean nucleotide diversity per covered site", y = "Mean pairwise AA distance",
       title = "Protein divergence and nucleotide diversity",
       subtitle = "Descriptive locus-level comparison; neither metric is a selection test")
ggsave(file.path(report, "protein_nucleotide_diversity.png"), p, width = 7, height = 6, dpi = 180)

pbp <- read_tsv(file.path(report, "pbp1b_class_cross.tsv"), show_col_types = FALSE) |>
  filter(method == "complete") |>
  mutate(threshold = factor(threshold, levels = sort(unique(threshold))))
if (nrow(pbp) > 0) {
  p <- ggplot(pbp, aes(as.integer(family), genomes, fill = sequence_class)) +
    geom_col(width = .85) + facet_wrap(vars(threshold), scales = "free_x") +
    scale_x_continuous(breaks = function(x) {
      values <- pretty(x, n = 5)
      values[values >= 1 & values == floor(values)]
    }) +
    labs(x = "Family (ranked by size, local to each threshold)", y = "Callable genomes",
         fill = "Diagnostic sequence class", title = "Pbp1B control across thresholds",
         subtitle = "Sequence classes are not independently measured phenotypes")
  ggsave(file.path(report, "pbp1b_family_control.png"), p, width = 11, height = 7, dpi = 180)
}

p <- ggplot(stability |> filter(method == "complete"), aes(factor(threshold), linkage_ari)) +
  geom_boxplot(outlier.alpha = .2) +
  labs(x = "AA mismatch fraction", y = "Adjusted Rand index",
       title = "Agreement between complete and average linkage")
ggsave(file.path(report, "linkage_stability.png"), p, width = 9, height = 5, dpi = 180)
