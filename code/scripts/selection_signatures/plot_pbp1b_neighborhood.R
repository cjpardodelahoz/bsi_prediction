#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tidyverse))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- file.path(args[1], "analyses/selection_signatures/pbp1b_neighborhood")
patterns <- read_tsv(file.path(out, "pattern_counts.tsv"), show_col_types = FALSE)
neighbors <- read_tsv(file.path(out, "neighbors.tsv"), show_col_types = FALSE)
stopifnot(sum(neighbors$best_hit == 1 & neighbors$offset == 0) == 638)
top <- patterns |>
  distinct(pattern_id, pattern, total_genomes) |>
  slice_head(n = 20) |>
  mutate(rank = row_number(), y_label = paste0(pattern_id, " (n=", total_genomes, ")"))
tokens <- top |>
  separate_longer_delim(pattern, delim = "|") |>
  group_by(pattern_id) |>
  mutate(offset = row_number() - 6L) |>
  ungroup() |>
  extract(pattern, into = c("group", "strand"), regex = "^(.*):([+-]?)$",
          remove = FALSE) |>
  mutate(y_label = factor(y_label, levels = rev(top$y_label)))
families <- sort(setdiff(unique(tokens$group), c("CONTIG_EDGE", "UNASSIGNED", "Pbp1B")))
colors <- c(setNames(grDevices::hcl.colors(length(families), "Dark 3"), families),
            Pbp1B = "#111111", CONTIG_EDGE = "grey90", UNASSIGNED = "grey65")
p <- ggplot(tokens, aes(y = y_label, color = group)) +
  geom_segment(
    aes(x = offset - if_else(strand == "-", -0.35, 0.35),
        xend = offset + if_else(strand == "-", -0.35, 0.35), yend = y_label),
    linewidth = 3, arrow = grid::arrow(length = grid::unit(0.10, "inches"))
  ) +
  scale_color_manual(values = colors) +
  scale_x_continuous(breaks = -5:5) +
  labs(x = "CDS offset relative to Pbp1B transcription direction", y = NULL,
       title = "Pbp1B neighborhoods: 20 most common exact patterns",
       subtitle = "One best-hit locus per genome; arrows show relative gene orientation; not drawn to physical scale",
       color = "Selected-run group") +
  theme_bw() +
  theme(legend.position = "bottom", legend.text = element_text(size = 7))
ggsave(file.path(out, "neighborhood_patterns.png"), p, width = 13, height = 11, dpi = 180)

frequencies <- read_tsv(file.path(out, "slot_frequencies.tsv"), show_col_types = FALSE)
modal <- frequencies |>
  filter(!group %in% c("CONTIG_EDGE", "UNASSIGNED")) |>
  group_by(classification, offset) |>
  slice_max(genomes, n = 1, with_ties = FALSE) |>
  ungroup()
p <- ggplot(modal, aes(offset, classification, fill = fraction)) +
  geom_tile(color = "white") +
  geom_text(aes(label = paste0(group, "\n", round(100 * fraction), "%")), size = 2.8) +
  scale_x_continuous(breaks = c(-5:-1, 1:5)) +
  scale_fill_gradient(limits = c(0, 1), low = "white", high = "#4B8FBB",
                      labels = scales::label_percent()) +
  labs(x = "CDS offset relative to Pbp1B", y = NULL, fill = "Fraction",
       title = "Most frequent assigned flank group and orientation at each offset",
       subtitle = "Denominator: all best-hit genomes in each sequence class; unassigned/contig edges remain in denominator") +
  theme_bw() +
  theme(legend.position = "bottom")
ggsave(file.path(out, "neighborhood_conservation.png"), p, width = 14, height = 4, dpi = 180)

mix <- patterns |>
  filter(pattern_id %in% top$pattern_id) |>
  mutate(pattern_id = factor(pattern_id, levels = rev(top$pattern_id)))
p <- ggplot(mix, aes(genomes, pattern_id, fill = classification)) +
  geom_col() +
  scale_fill_manual(values = c(fast_type = "#E69F00", slow_type = "#0072B2",
                               intermediate = "#CC79A7")) +
  labs(x = "Genomes", y = NULL, title = "Allele-class composition of the displayed neighborhoods",
       fill = "Sequence class") +
  theme_bw()
ggsave(file.path(out, "neighborhood_class_composition.png"), p, width = 8, height = 7, dpi = 180)

comparisons_file <- file.path(out, "flank_protein_comparisons.tsv")
if (file.exists(comparisons_file)) {
  comparisons <- read_tsv(comparisons_file, show_col_types = FALSE)
  mirrored <- comparisons |>
    rename(left_group = right_group, right_group = left_group,
           left_coverage = right_coverage, right_coverage = left_coverage) |>
    select(left_group, right_group, identity, left_coverage, right_coverage)
  comparisons <- comparisons |>
    select(left_group, right_group, identity, left_coverage, right_coverage) |>
    bind_rows(filter(mirrored, left_group != right_group)) |>
    mutate(shown_identity = if_else(pmin(left_coverage, right_coverage) >= 0.8, identity, NA_real_))
  p <- ggplot(comparisons, aes(left_group, right_group, fill = shown_identity)) +
    geom_tile(color = "white") +
    geom_text(aes(label = if_else(!is.na(shown_identity) & shown_identity >= 0.8,
                                  paste0(round(100 * shown_identity), "%"), "")), size = 2.8) +
    scale_fill_gradient(limits = c(0, 1), low = "white", high = "#4B8FBB",
                        na.value = "grey80", labels = scales::label_percent()) +
    labs(x = NULL, y = NULL, fill = "AA identity",
         title = "Dominant Pbp1B flank groups: modal-protein similarity",
         subtitle = "Grey: aligned residues cover <80% of either protein; similarity is not proof of orthology") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1))
  ggsave(file.path(out, "flank_protein_similarity.png"), p, width = 10, height = 9, dpi = 180)
}
