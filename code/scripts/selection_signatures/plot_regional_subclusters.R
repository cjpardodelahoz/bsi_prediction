#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tidyverse))
regional <- "/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery/regional_linkage_1pct"
root <- file.path(regional, "subclusters_1900_2100kb")
stopifnot(file.exists(file.path(root, "complete.tsv")))
loci <- read_tsv(file.path(regional, "1900_2100kb/loci.tsv"), show_col_types = FALSE) |>
  mutate(index = row_number(), midpoint = (start+end)/2)
families <- read_tsv(file.path(regional, "1900_2100kb/families.tsv"),
                     col_types = cols(.default = col_integer(), accession = col_character(), st = col_character()))
labels <- c(clust_2771 = "Pbp1B", clust_203 = "BCAA", clust_4462 = "fbp", clust_13198 = "ntpI")
theme_set(theme_bw(base_size = 11))
panels <- function(plots, path, width = 2600, height = 1800, rows = 2, cols = 2) {
  png(path, width = width, height = height, res = 170)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(rows, cols)))
  for (i in seq_along(plots)) {
    print(plots[[i]], vp = grid::viewport(layout.pos.row = (i-1) %/% cols + 1,
                                         layout.pos.col = (i-1) %% cols + 1))
  }
  dev.off()
}
for (metric in c("ari", "r2")) {
  directory <- file.path(root, metric)
  membership <- read_tsv(file.path(directory, "memberships.tsv"), show_col_types = FALSE) |>
    left_join(loci |> select(group, index, midpoint), by = "group") |>
    mutate(threshold_label = factor(paste0("Minimum ", threshold), levels = paste0("Minimum ", c(.9, .8, .7, .6))),
           display_cluster = if_else(cluster_loci > 1, cluster, NA_character_))
  unique_clusters <- sort(unique(na.omit(membership$display_cluster)))
  colors <- setNames(rep(grDevices::hcl.colors(20, "Dynamic"), length.out = length(unique_clusters)), unique_clusters)
  tracks <- lapply(c("unconstrained", "contiguous"), function(algorithm) {
    sub <- membership |> filter(.data$algorithm == .env$algorithm)
    ggplot(sub, aes(index, threshold_label, fill = display_cluster)) +
      geom_tile(color = "white", linewidth = .15) +
      scale_fill_manual(values = colors, na.value = "grey90") +
      geom_vline(xintercept = loci$index[loci$group %in% names(labels)], linetype = "dotted", linewidth = .4) +
      scale_x_continuous(breaks = loci$index[loci$group %in% names(labels)],
                         labels = labels[loci$group[loci$group %in% names(labels)]]) +
      labs(title = paste(metric, algorithm, "groups across thresholds"),
           subtitle = "Columns: all 106 loci in reference order; grey = singleton; colors identify groups within each row",
           x = "Equal spacing per locus, not physical distance", y = NULL) +
      theme(legend.position = "none", panel.grid = element_blank())
  })
  panels(tracks, file.path(directory, "threshold_partitions.png"), height = 1300, rows = 2, cols = 1)
  co <- read_tsv(file.path(directory, "coclustering.tsv"), show_col_types = FALSE) |>
    filter(threshold == .8) |>
    left_join(loci |> select(group1 = group, i = index), by = "group1") |>
    left_join(loci |> select(group2 = group, j = index), by = "group2")
  co <- bind_rows(co, co |> mutate(temp = i, i = j, j = temp) |> select(-temp))
  stability <- lapply(c("unconstrained", "contiguous"), function(algorithm) {
    ggplot(co |> filter(.data$algorithm == .env$algorithm), aes(i, j, fill = st_coclustering_fraction)) +
      geom_raster() + coord_equal() +
      scale_fill_gradient(low = "white", high = "#08306B", limits = c(0, 1)) +
      scale_x_continuous(breaks = loci$index[loci$group %in% names(labels)],
                         labels = labels[loci$group[loci$group %in% names(labels)]]) +
      scale_y_reverse(breaks = loci$index[loci$group %in% names(labels)],
                       labels = labels[loci$group[loci$group %in% names(labels)]]) +
      labs(title = paste(metric, algorithm, "ST co-clustering at 0.8"),
           subtitle = "Fraction of 100 common one-genome-per-ST draws; diagonal blank",
           x = NULL, y = NULL, fill = "Fraction") +
      theme(panel.grid = element_blank())
  })
  panels(stability, file.path(directory, "st_coclustering_08.png"), height = 1300, rows = 1, cols = 2)
  constrained <- membership |> filter(algorithm == "contiguous")
  segments <- constrained |>
    group_by(threshold_label, cluster, cluster_loci) |>
    summarise(start = min(start), end = max(end), .groups = "drop")
  physical <- ggplot(segments, aes(x = start/1e6, xend = end/1e6, y = threshold_label, yend = threshold_label,
                                   color = if_else(cluster_loci > 1, cluster, NA_character_))) +
    geom_segment(linewidth = 6) +
    geom_point(data = constrained, aes(x = midpoint/1e6, y = threshold_label), inherit.aes = FALSE,
               size = .6) +
    scale_color_manual(values = colors, na.value = "grey85") +
    geom_vline(xintercept = loci$midpoint[loci$group %in% names(labels)]/1e6, linetype = "dotted") +
    labs(title = paste(metric, "coordinate-constrained putative segments"),
         subtitle = "Colored spans connect member CDS coordinates, not proven ancestry tracts; grey = singletons",
         x = "Reference position (Mb)", y = NULL,
         caption = "Dotted lines, left to right: BCAA transporter, Pbp1B, ntpI, fbp.") +
    theme(legend.position = "none", panel.grid.minor = element_blank())
  ggsave(file.path(directory, "physical_segments.png"), physical, width = 13, height = 5, dpi = 180)
}
# Retain original local family IDs rather than imposing common allele identities.
for (metric in c("ari", "r2")) {
membership <- read_tsv(file.path(root, metric, "memberships.tsv"), show_col_types = FALSE) |>
  filter(algorithm == "contiguous", threshold == .8)
focal_clusters <- membership |> filter(group %in% names(labels)) |> distinct(cluster) |> pull(cluster)
profile_plots <- list()
for (cluster in focal_clusters) {
  groups <- membership |> filter(.data$cluster == .env$cluster) |> pull(group)
  matrix <- as.matrix(families[, groups, drop = FALSE])
  storage.mode(matrix) <- "integer"
  # Deterministic lexicographic profile order, not a phylogeny.
  row_order <- do.call(base::order, c(as.data.frame(matrix), list(na.last = TRUE)))
  long <- families |>
    select(accession, all_of(groups)) |>
    pivot_longer(all_of(groups), names_to = "group", values_to = "family") |>
    mutate(y = match(accession, families$accession[row_order]), group = factor(group, levels = groups),
           state = case_when(is.na(family) ~ "Missing", family == 1 ~ "1",
                             family == 2 ~ "2", TRUE ~ "Other"))
  focal_names <- labels[groups[groups %in% names(labels)]]
  profile_plots[[length(profile_plots)+1]] <- ggplot(long, aes(group, y, fill = state)) +
    geom_raster() + scale_fill_manual(values = c("1" = "#0072B2", "2" = "#E69F00", "Other" = "grey65", "Missing" = "white")) +
    labs(title = paste(paste(focal_names, collapse = " / "), "segment"), subtitle = paste(cluster, "; 638 genomes"),
         x = NULL, y = "Genomes ordered by segment profile", fill = "Local family") +
    theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust = 1),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank())
}
panels(profile_plots, file.path(root, paste0("focal_segment_profiles_", metric, "08.png")),
        height = 1500, rows = 1, cols = length(profile_plots))
}
writeLines("status\ncomplete", file.path(root, "plots_complete.tsv"))
