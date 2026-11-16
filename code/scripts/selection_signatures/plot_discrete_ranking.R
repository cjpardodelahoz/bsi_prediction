#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tidyverse))
root <- "/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery/discrete_ranking_1pct"
all <- read_tsv(file.path(root, "all_loci.tsv"), show_col_types = FALSE)
ranked <- read_tsv(file.path(root, "ranking.tsv"), show_col_types = FALSE)
stopifnot(nrow(all) > 0, !anyDuplicated(all$group),
          sum(all$group == "clust_2771") == 1, nrow(ranked) == sum(all$eligible))
top <- ranked |> filter(rank <= 10)
pbp <- all |> filter(group == "clust_2771")
p <- ggplot(all, aes(separation_gap, median_between_residue_differences)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(color = "grey70", alpha = .5, size = 1.4) +
  geom_point(data = ranked, color = "#0072B2", alpha = .65, size = 1.8) +
  geom_point(data = top, shape = 21, size = 3, fill = "#E69F00", color = "black") +
  geom_text(data = top, aes(label = rank), nudge_y = 1.5, check_overlap = TRUE, size = 2.8) +
  geom_point(data = pbp, shape = 23, size = 4, fill = "#CC79A7", color = "black") +
  geom_text(data = pbp, aes(label = "Pbp1B"), nudge_x = .001, nudge_y = 3,
            hjust = 0, size = 3.2) +
  labs(title = "Discreteness and absolute divergence at the 1% cutoff",
       subtitle = "Grey: all loci with >=2 major families; blue: eligible; orange: top 10 ranks",
       x = "10th percentile between minus larger within-family 90th percentile (fraction)",
       y = "Median differing residues between the two largest families",
       caption = "Purple diamond: Pbp1B; ranks ordered by median residue differences. Genome-pair weighted.") +
  theme_bw(base_size = 11)
ggsave(file.path(root, "ranking_landscape.png"), p, width = 10, height = 6.5, dpi = 180)
