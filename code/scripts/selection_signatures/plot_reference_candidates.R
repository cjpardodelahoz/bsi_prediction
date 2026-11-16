#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tidyverse))
root <- "/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery/reference_candidates"
mapping <- read_tsv(file.path(root, "locus_reference_mapping.tsv"), show_col_types = FALSE)
reference <- read_tsv(file.path(root, "reference_cds.tsv"), show_col_types = FALSE)
bins <- read_tsv(file.path(root, "chromosome_bins_100kb.tsv"), show_col_types = FALSE)
chrom <- mapping |>
  filter(mapping_status == "reciprocal_best", replicon == "CP014449.1", clusterable == 1) |>
  mutate(midpoint = (start + end) / 2)
candidates <- chrom |> filter(passes_criteria == 1)
pbp <- chrom |> filter(group == "clust_2771")
stopifnot(nrow(pbp) == 1, nrow(candidates) > 0)
length <- reference |> filter(replicon == "CP014449.1") |> pull(replicon_length) |> unique()
stopifnot(length(length) == 1)
theme_set(theme_bw(base_size = 11))
xscale <- function() scale_x_continuous(limits = c(0, length), breaks = seq(0, length, 500000),
                                        labels = function(x) x/1e6,
                                        expand = expansion(mult = c(0, .01)))
track <- ggplot(chrom, aes(midpoint)) +
  geom_segment(aes(xend = midpoint, y = 0, yend = .35), color = "grey70", linewidth = .3) +
  geom_segment(data = candidates, aes(xend = midpoint, y = .55, yend = 1.1),
               color = "#0072B2", linewidth = .5) +
  geom_vline(data = pbp, aes(xintercept = midpoint), color = "#CC0077", linewidth = .8) +
  geom_text(data = pbp, aes(y = 1.4, label = "Pbp1B"), color = "#CC0077", size = 3.5) +
  xscale() + scale_y_continuous(limits = c(-.1, 1.6), breaks = c(.18, .83),
                               labels = c("Eligible background", "Passing loci")) +
  labs(title = "Discrete protein-family loci on ATCC 700221",
       subtitle = paste0("CP014449.1; ", nrow(candidates), " passing loci mapped to the chromosome; blue = passing, pink = Pbp1B"),
       x = NULL, y = NULL) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
counts <- ggplot(bins, aes((start + end)/2)) +
  geom_rect(aes(xmin = start - 1, xmax = end, ymin = 0, ymax = selected),
            fill = "#0072B2", color = "white", linewidth = .2) +
  geom_line(aes(y = expected_selected), color = "black", linewidth = .65) +
  geom_vline(data = pbp, aes(xintercept = midpoint), color = "#CC0077", linewidth = .6) +
  xscale() +
  labs(x = NULL, y = NULL,
       subtitle = "Passing loci / 100 kb; black line: expected counts given the eligible-gene distribution")
fractions <- ggplot(bins) +
  geom_rect(aes(xmin = start - 1, xmax = end, ymin = 0, ymax = fraction),
            fill = "#0072B2", color = "white", linewidth = .2) +
  geom_hline(yintercept = nrow(candidates)/nrow(chrom), linetype = "dashed") +
  geom_vline(data = pbp, aes(xintercept = midpoint), color = "#CC0077", linewidth = .6) +
  xscale() +
  labs(x = "Chromosome position (Mb)", y = NULL,
       subtitle = "Fraction of eligible loci passing per 100 kb; dashed line: chromosome-wide fraction")
png(file.path(root, "chromosome_distribution.png"), width = 2200, height = 1500, res = 180)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 1, heights = c(1.1, 1, 1))))
grobs <- lapply(list(track, counts, fractions), ggplotGrob)
widths <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$widths))
for (i in seq_along(grobs)) {
  grobs[[i]]$widths <- widths
  grid::pushViewport(grid::viewport(layout.pos.row = i, layout.pos.col = 1))
  grid::grid.draw(grobs[[i]])
  grid::popViewport()
}
dev.off()
