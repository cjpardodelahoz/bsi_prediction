#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tidyverse))
root <- "/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery/regional_linkage_1pct"
stopifnot(file.exists(file.path(root, "complete.tsv")))
pairs <- read_tsv(file.path(root, "all_pairs.tsv"), show_col_types = FALSE)
pbp <- read_tsv(file.path(root, "pbp1b_pairs.tsv"), show_col_types = FALSE)
names <- c(clust_2771 = "Pbp1B", clust_4462 = "fbp", clust_203 = "BCAA transporter",
           clust_1093 = "ltaS1-like", clust_1357 = "SNF2-like", clust_6580 = "EcsB-like",
           clust_19905 = "PepF-like", clust_20085 = "unresolved", clust_1608 = "P450")
label <- function(group) {
  result <- group
  hit <- group %in% names(names)
  result[hit] <- paste0(group[hit], " (", names[group[hit]], ")")
  result
}
theme_set(theme_bw(base_size = 10))
draw_panels <- function(plots, path, width, height, rows = 1, columns = length(plots)) {
  png(path, width = width, height = height, res = 170)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(rows, columns)))
  for (i in seq_along(plots)) {
    print(plots[[i]], vp = grid::viewport(layout.pos.row = (i-1) %/% columns + 1,
                                         layout.pos.col = (i-1) %% columns + 1))
  }
  dev.off()
}
for (region in unique(pairs$region)) {
  directory <- file.path(root, region)
  loci <- read_tsv(file.path(directory, "loci.tsv"), show_col_types = FALSE) |>
    mutate(midpoint = (start + end)/2)
  families <- read_tsv(file.path(directory, "families.tsv"),
                       col_types = cols(.default = col_integer(), accession = col_character(), st = col_character()))
  subpairs <- pairs |> filter(.data$region == .env$region)
  for (scope in c("candidates", "background")) {
    chosen <- if (scope == "candidates") loci |> filter(passes_criteria == 1) else loci
    ordering <- chosen$group
    rows <- subpairs |> filter(group1 %in% ordering, group2 %in% ordering)
    symmetric <- bind_rows(rows,
                           rows |> mutate(temp = group1, group1 = group2, group2 = temp) |> select(-temp)) |>
      mutate(x = factor(group2, levels = ordering), y = factor(group1, levels = rev(ordering)))
    maps <- lapply(c("ari", "r2", "st_ari_median", "st_r2_median"), function(metric) {
      ggplot(symmetric, aes(x, y, fill = .data[[metric]])) +
        geom_tile() +
        scale_fill_gradientn(colors = c("white", "#D7E9F5", "#479AC4", "#08306B"),
                             limits = c(0, 1), oob = scales::squish, na.value = "grey80") +
        scale_x_discrete(labels = label) + scale_y_discrete(labels = label) +
        labs(title = paste(region, scope, metric), subtitle = "Coordinate order; diagonal blank; undefined = grey; negative ARI shown at zero",
             x = NULL, y = NULL, fill = NULL) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 5),
              axis.text.y = element_text(size = 5), panel.grid = element_blank())
    })
    draw_panels(maps, file.path(directory, paste0(scope, "_association_heatmaps.png")),
                3000, 2800, rows = 2, columns = 2)
  }
  # Cluster genomes by categorical mismatch over jointly called regional loci.
  matrix <- as.matrix(families[, loci$group])
  storage.mode(matrix) <- "integer"
  mismatches <- comparable <- matrix(0, nrow(matrix), nrow(matrix))
  for (j in seq_len(ncol(matrix))) {
    x <- matrix[, j]
    valid <- outer(!is.na(x), !is.na(x), "&")
    different <- outer(x, x, "!=")
    different[!valid] <- FALSE
    mismatches <- mismatches + different
    comparable <- comparable + valid
  }
  stopifnot(all(comparable > 0))
  distance <- mismatches / comparable
  roworder <- hclust(as.dist(distance), method = "average")$order
  anchor <- if ("clust_2771" %in% loci$group) "clust_2771" else {
    loci |> filter(passes_criteria == 1) |> arrange(rank, group) |> slice(1) |> pull(group)
  }
  anchor_calls <- matrix[, anchor]
  orientation <- map_dfr(loci$group, function(group) {
    x <- matrix[, group]
    valid <- !is.na(x) & !is.na(anchor_calls) & x <= 2 & anchor_calls <= 2
    direct <- sum(x[valid] == anchor_calls[valid])
    reversed <- sum(x[valid] != anchor_calls[valid])
    tibble(group = group, anchor = anchor, joint_top_two = sum(valid),
           flip_top_two_for_display = as.integer(reversed > direct),
           maximum_matching_fraction = if (sum(valid)) max(direct, reversed)/sum(valid) else NA_real_)
  })
  write_tsv(orientation, file.path(directory, "display_orientation.tsv"), na = "")
  write_tsv(tibble(row = seq_along(roworder), accession = families$accession[roworder],
                   st = families$st[roworder]),
            file.path(directory, "genome_order.tsv"), na = "")
  profiles <- families |>
    pivot_longer(all_of(loci$group), names_to = "group", values_to = "family") |>
    left_join(orientation |> select(group, flip_top_two_for_display), by = "group") |>
    mutate(display = if_else(flip_top_two_for_display == 1 & family %in% c(1L, 2L), 3L-family, family),
           display = case_when(is.na(display) ~ "Missing", display == 1 ~ "Top family A",
                               display == 2 ~ "Top family B", TRUE ~ "Other family"),
           y = match(accession, families$accession[roworder]))
  st_strip <- families |>
    mutate(st = replace_na(st, "Unknown"), y = match(accession, families$accession[roworder]))
  for (scope in c("candidates", "background")) {
    chosen <- if (scope == "candidates") loci |> filter(passes_criteria == 1) else loci
    profile <- profiles |> filter(group %in% chosen$group) |> mutate(x = factor(group, levels = chosen$group))
    main <- ggplot(profile, aes(x, y, fill = display)) +
      geom_raster() +
      scale_fill_manual(values = c("Top family A" = "#0072B2", "Top family B" = "#E69F00",
                                   "Other family" = "grey65", "Missing" = "white"), drop = FALSE) +
      scale_x_discrete(labels = label) + scale_y_continuous(expand = c(0, 0)) +
      labs(title = paste(region, scope, "1% family profiles"),
           subtitle = paste0("Rows: 638 genomes, clustered using all regional loci; display orientation relative to ", label(anchor)),
           x = "Loci in reference-coordinate order; other families pooled for display only", y = NULL, fill = NULL) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 7),
            axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(),
            legend.position = "bottom")
    strip <- ggplot(st_strip, aes(1, y, fill = st)) +
      geom_raster() + scale_fill_manual(values = setNames(grDevices::hcl.colors(length(unique(st_strip$st)), "Dynamic"), sort(unique(st_strip$st)))) +
      scale_y_continuous(expand = c(0, 0)) +
      labs(title = "ST", x = NULL, y = NULL) +
      theme_void() + theme(legend.position = "none", plot.title = element_text(size = 9))
    grobs <- lapply(list(strip, main), ggplotGrob)
    heights <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$heights))
    png(file.path(directory, paste0(scope, "_genome_profiles.png")), width = 3000, height = 1900, res = 170)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2, widths = c(.6, 20))))
    for (i in 1:2) {
      grobs[[i]]$heights <- heights
      grid::pushViewport(grid::viewport(layout.pos.col = i))
      grid::grid.draw(grobs[[i]])
      grid::popViewport()
    }
    dev.off()
  }
}
loci <- read_tsv(file.path(root, "1900_2100kb/loci.tsv"), show_col_types = FALSE)
pbp <- pbp |>
  mutate(group = if_else(group1 == "clust_2771", group2, group1)) |>
  left_join(loci |> select(group, start, end, passes_criteria), by = "group") |>
  mutate(midpoint = (start+end)/2, status = if_else(passes_criteria == 1, "Passing", "Background"),
         annotation = if_else(group %in% c("clust_203", "clust_4462"), label(group), ""))
panels <- lapply(c("ari", "r2", "st_ari_median", "st_r2_median"), function(metric) {
  ggplot(pbp, aes(midpoint/1e6, .data[[metric]], color = status)) +
    geom_vline(xintercept = mean(c(1961793, 1964138))/1e6, color = "#CC0077") +
    geom_point(size = 2, na.rm = TRUE) +
    geom_text(data = pbp |> filter(annotation != ""), aes(label = annotation),
              size = 2.8, hjust = 0, vjust = -1, na.rm = TRUE, show.legend = FALSE) +
    scale_color_manual(values = c("Passing" = "#0072B2", "Background" = "grey65")) +
    scale_y_continuous(limits = c(-.1, 1.15)) +
    labs(title = paste("Association with Pbp1B:", metric), subtitle = "1% families only; pink line = Pbp1B; undefined pairs omitted",
         x = "Reference position (Mb)", y = metric, color = NULL)
})
draw_panels(panels, file.path(root, "pbp1b_associations.png"), 2500, 1700, rows = 2, columns = 2)
contingencies <- lapply(c("clust_203", "clust_4462"), function(group) {
  row <- pbp |> filter(.data$group == .env$group)
  stopifnot(nrow(row) == 1)
  tab <- expand_grid(pbp_family = 1:2, candidate_family = 1:2)
  tab$count <- if (row$group1 == "clust_2771") c(row$n11, row$n12, row$n21, row$n22) else c(row$n11, row$n21, row$n12, row$n22)
  tab <- tab |> mutate(pbp_family = factor(pbp_family, levels = c(2, 1)),
                      candidate_family = factor(candidate_family))
  ggplot(tab, aes(candidate_family, pbp_family, fill = count)) +
    geom_tile(color = "white", linewidth = 1) +
    geom_text(aes(label = count), size = 6) +
    scale_fill_gradient(low = "white", high = "#6BAED6") +
    labs(title = paste("Pbp1B vs", label(group)),
         subtitle = paste0("Top-two-family pairs: ", row$binary_n, " / ", row$joint_callable,
                           " jointly callable genomes; r2 = ", round(row$r2, 3)),
         x = "Candidate family (original 1% numbering)", y = "Pbp1B family",
         caption = "Other families excluded here; preserved in the full combination tables.") +
    theme(legend.position = "none", panel.grid = element_blank())
})
draw_panels(contingencies, file.path(root, "pbp1b_nutrient_contingencies.png"), 2300, 1000)
writeLines("status\ncomplete", file.path(root, "plots_complete.tsv"))
