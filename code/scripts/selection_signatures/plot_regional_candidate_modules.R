#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tidyverse))
regional <- "/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery/regional_linkage_1pct"
root <- file.path(regional, "candidate_modules_1pct")
stopifnot(file.exists(file.path(root, "verification.json")))
labels <- c(clust_2771 = "Pbp1B", clust_203 = "BCAA transporter", clust_4462 = "fbp",
            clust_1357 = "SNF2-like", clust_6580 = "EcsB-like")
theme_set(theme_bw(base_size = 11))
focal <- read_tsv(file.path(root, "focal_modules.tsv"), show_col_types = FALSE)
for (region in c("1900_2100kb", "2400_2500kb")) {
  loci <- read_tsv(file.path(regional, region, "loci.tsv"), show_col_types = FALSE) |>
    mutate(midpoint = (start+end)/2)
  landmarks <- loci |> filter(group %in% names(labels)) |>
    mutate(gene_label = unname(labels[group]))
  for (metric in c("ari", "r2")) {
    directory <- file.path(root, region, metric)
    members <- read_tsv(file.path(directory, "memberships.tsv"), show_col_types = FALSE) |>
      filter(method == "average") |>
      left_join(loci |> select(group, midpoint), by = "group") |>
      mutate(cut = factor(threshold), display = if_else(module_loci > 1, module, NA_character_))
    colors <- setNames(rep(grDevices::hcl.colors(20, "Dynamic"), length.out = length(unique(na.omit(members$display)))),
                       sort(unique(na.omit(members$display))))
    track <- ggplot(members, aes(midpoint/1e6, cut, color = display)) +
      geom_point(size = 3) +
      scale_color_manual(values = colors, na.value = "grey80") +
      geom_vline(xintercept = landmarks$midpoint/1e6, linetype = "dotted") +
      geom_label(data = landmarks, aes(midpoint/1e6, Inf, label = gene_label),
                 inherit.aes = FALSE, vjust = 1.1, size = 3, color = "black") +
      scale_y_discrete(expand = expansion(add = c(.6, 1))) +
      labs(title = paste(region, metric, "candidate-only average-linkage modules"),
           subtitle = "Background genes do not determine membership; colors are module IDs within each row; grey = singleton",
           x = "Reference position (Mb)", y = "Association cut") +
      theme(legend.position = "none", panel.grid.minor = element_blank())
    ggsave(file.path(directory, "module_thresholds.png"), track, width = 13, height = 5, dpi = 180)
    probes <- read_tsv(file.path(directory, "probes.tsv"), show_col_types = FALSE)
    # Show each focal module at 0.7 and 0.8, without selecting the prettier cut.
    selected <- focal |> filter(.data$region == .env$region, .data$metric == .env$metric,
                                 method == "average", threshold %in% c(.7, .8)) |>
      distinct(module, .keep_all = TRUE)
    for (number in seq_len(nrow(selected))) {
      selection <- selected[number, ]
      module_id <- selection$module
      group_names <- str_split(selection$members, ";")[[1]]
      module_loci <- loci |> filter(group %in% group_names)
      probe <- probes |> filter(module == module_id) |> mutate(midpoint = (start+end)/2,
                                                                label = if_else(role == "background", "Background probe", "Other candidate"))
      if (!nrow(probe)) next
      probe_landmarks <- landmarks |>
        filter(midpoint >= selection$start, midpoint <= selection$end)
      metric_columns <- c(metric, paste0("st_", metric, "_median"))
      plots <- lapply(metric_columns, function(score) {
        ggplot(probe, aes(midpoint/1e6, .data[[paste0(score, "_median")]], color = label)) +
          geom_hline(yintercept = selection$threshold, linetype = "dashed") +
          geom_vline(xintercept = probe_landmarks$midpoint/1e6, linetype = "dotted",
                     color = "grey50") +
          geom_linerange(aes(ymin = .data[[paste0(score, "_min")]], ymax = .data[[paste0(score, "_max")]]),
                         linewidth = .5, na.rm = TRUE) +
          geom_point(size = 2, na.rm = TRUE) +
          geom_point(data = module_loci, aes(midpoint/1e6, 1.08), inherit.aes = FALSE,
                     shape = 17, color = "black", size = 2) +
          geom_label(data = probe_landmarks, aes(midpoint/1e6, 1.20, label = gene_label),
                     inherit.aes = FALSE, size = 3, color = "black") +
          geom_point(data = probe |> filter(is.na(.data[[paste0(score, "_median")]])),
                     aes(midpoint/1e6, -.08), shape = 4, size = 2, inherit.aes = FALSE) +
          scale_color_manual(values = c("Background probe" = "#0072B2", "Other candidate" = "#E69F00")) +
          coord_cartesian(ylim = c(-.12, 1.27)) +
          labs(title = paste(score, "association of intervening loci with module members"),
               subtitle = paste(region, paste(labels[selection$focal_group], collapse = ""), "module;",
                                selection$loci, "candidates; average-linkage cut", selection$threshold),
               x = "Reference position (Mb)", y = "Median and range across module members", color = NULL,
               caption = "Triangles = module candidates (position only); crosses below zero = undefined; dashed = discovery cut, not a significance threshold.")
      })
      png(file.path(directory, paste0(module_id, "_probes.png")), width = 2400, height = 1400, res = 170)
      grid::grid.newpage()
      grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
      for (i in seq_along(plots)) print(plots[[i]], vp = grid::viewport(layout.pos.row = i))
      dev.off()
    }
  }
}
writeLines("status\ncomplete", file.path(root, "plots_complete.tsv"))
