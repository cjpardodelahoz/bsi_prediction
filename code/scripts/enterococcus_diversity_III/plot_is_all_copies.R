#!/usr/bin/env Rscript
# plot_is_all_copies.R
# Comprehensive view of all 145 IS element copies in EFM006_1 (ST736):
#   A — Genome-wide linear map: all loci coloured by IS family
#   B — Positional conservation: % of 51 public ST736 genomes with IS at each locus
#   C — Flanking gene context: upstream/downstream gene category per IS element
#
# Inputs:
#   analyses/enterococcus_diversity_III/efm006_isescan.tsv       (all 145 IS positions)
#   analyses/enterococcus_diversity_III/efm006_cds.tsv           (Prokka CDS annotations)
#   analyses/enterococcus_diversity_III/isescan_comparison/
#     is_all_copies_conservation.tsv                             (BLAST positional conservation)
# Outputs:
#   document/plots/efaecium_is_all_copies.{pdf,png}

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(here)
})

# ── Colour palettes ───────────────────────────────────────────────────────────
family_colours <- c(
  "ISL3"       = "#e41a1c",
  "IS30"       = "#ff7f00",
  "IS256"      = "#984ea3",
  "IS3"        = "#4dac26",
  "IS110"      = "#377eb8",
  "IS66"       = "#f781bf",
  "IS982"      = "#a65628",
  "IS1182"     = "#969696",
  "IS1380"     = "#6baed6",
  "IS21"       = "#cab2d6",
  "IS4"        = "#1f78b4",
  "IS6"        = "#fdbf6f",
  "IS200/IS605"= "#b15928"
)

context_colours <- c(
  "IS/mobile"   = "#d62728",
  "functional"  = "#2ca02c",
  "hypothetical"= "#aec7e8",
  "none"        = "white"
)

# ── 1. Read IS element positions ──────────────────────────────────────────────
col_names <- c("seqID","family","cluster","isBegin","isEnd","isLen",
               "ncopy4is","start1","end1","start2","end2","score",
               "irId","irLen","nGaps","orfBegin","orfEnd","strand",
               "orfLen","Evalue","Evalue4copy","type","ov","tir")
is_raw <- read_tsv(
  here("analyses","enterococcus_diversity_III","efm006_isescan.tsv"),
  col_names = col_names, comment = "seqID",
  col_types = cols(.default = col_character())
)

is_df <- is_raw |>
  mutate(
    isBegin  = as.integer(isBegin),
    isEnd    = as.integer(isEnd),
    isLen    = as.integer(isEnd - isBegin + 1),
    mid      = (isBegin + isEnd) / 2,
    # Unique label matching the BLAST query format (family_isBegin)
    is_label = paste0(family, "_", isBegin),
    fam_fct  = factor(family, levels = names(family_colours))
  )

cat("IS elements:", nrow(is_df), "\n")
cat("Families:\n"); print(sort(table(is_df$family), decreasing = TRUE))

# ── 2. Read CDS annotations and classify flanking genes ──────────────────────
cds_df <- read_tsv(
  here("analyses","enterococcus_diversity_III","efm006_cds.tsv"),
  col_names = c("locus_tag","start","end","strand","product"),
  col_types = "ciicc"
) |>
  mutate(
    gene_type = case_when(
      grepl("transpos|integrase|recombinase|resolvase|insertion sequence",
            product, ignore.case = TRUE) ~ "IS/mobile",
      grepl("hypothetical",       product, ignore.case = TRUE) ~ "hypothetical",
      TRUE                                                     ~ "functional"
    )
  )

get_flanking <- function(is_begin, is_end, cds) {
  up   <- cds |> filter(end   < is_begin) |> slice_max(end,   n = 1, with_ties = FALSE)
  down <- cds |> filter(start > is_end)   |> slice_min(start, n = 1, with_ties = FALSE)
  tibble(
    up_type   = if (nrow(up)   > 0) up$gene_type[1]   else "none",
    up_prod   = if (nrow(up)   > 0) up$product[1]     else NA_character_,
    down_type = if (nrow(down) > 0) down$gene_type[1] else "none",
    down_prod = if (nrow(down) > 0) down$product[1]   else NA_character_
  )
}

is_df <- is_df |>
  bind_cols(map2_dfr(is_df$isBegin, is_df$isEnd, get_flanking, cds = cds_df))

# ── 3. Read positional conservation results ──────────────────────────────────
cons_raw <- read_tsv(
  here("analyses","enterococcus_diversity_III","isescan_comparison",
       "is_all_copies_conservation.tsv"),
  col_types = cols(.default = col_character())
) |>
  mutate(is_nearby = as.integer(is_nearby))

# Strip the _L / _R flank suffix to get the IS element label
cons <- cons_raw |>
  mutate(is_label = sub("_[LR]$", "", query)) |>
  group_by(is_label, genome_acc) |>
  summarise(is_present = as.integer(any(is_nearby == 1)), .groups = "drop") |>
  group_by(is_label) |>
  summarise(
    n_genomes_hit = n(),
    n_with_is     = sum(is_present),
    pct_cons      = 100 * n_with_is / n_genomes_hit,
    .groups = "drop"
  )

is_df <- is_df |> left_join(cons, by = "is_label")
cat("\nConservation joined for", sum(!is.na(is_df$pct_cons)), "/", nrow(is_df), "loci\n")

# ── 4. Panel A: Genome map ────────────────────────────────────────────────────
GENOME_LEN <- max(is_df$isEnd, na.rm = TRUE) * 1.01

p_map <- ggplot(is_df, aes(fill = fam_fct)) +
  # Chromosome backbone
  annotate("segment", x = 0, xend = GENOME_LEN, y = 0, yend = 0,
           colour = "grey60", linewidth = 0.8) +
  # IS element rectangles below the line
  geom_rect(aes(xmin = isBegin, xmax = isEnd, ymin = -0.4, ymax = 0),
            colour = NA, alpha = 0.9) +
  # Tick above to mark position
  geom_segment(aes(x = mid, xend = mid, y = 0, yend = 0.2, colour = fam_fct),
               linewidth = 0.4, alpha = 0.7) +
  scale_fill_manual(values   = family_colours, name = "IS family", drop = FALSE) +
  scale_colour_manual(values = family_colours, guide = "none", drop = FALSE) +
  scale_x_continuous(
    labels  = function(x) paste0(round(x / 1e6, 1), " Mb"),
    expand  = expansion(mult = 0.01),
    limits  = c(0, GENOME_LEN)
  ) +
  scale_y_continuous(breaks = NULL, limits = c(-0.55, 0.35)) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid      = element_blank(),
    axis.title.y    = element_blank(),
    axis.text.y     = element_blank(),
    legend.position = "right",
    legend.key.size = unit(3, "mm"),
    plot.margin     = margin(4, 4, 0, 4, "mm")
  ) +
  labs(x = NULL,
       title = "EFM006_1 (ST736): all 145 IS element copies on the chromosome",
       subtitle = sprintf(
         "n = %d IS elements across 13 families; positions reflect assembled loci — depth spikes at 7 loci indicate multi-copy collapse of identical sequences by the assembler",
         nrow(is_df)
       ))

# ── 5. Panel B: Conservation track ───────────────────────────────────────────
p_cons <- ggplot(is_df |> filter(!is.na(pct_cons)),
                 aes(x = mid, y = pct_cons, colour = fam_fct, fill = fam_fct)) +
  annotate("rect", xmin = 0, xmax = GENOME_LEN, ymin = 0, ymax = 100,
           fill = "#f5f5f5", colour = NA) +
  geom_segment(aes(xend = mid, yend = 0), linewidth = 0.35, alpha = 0.5) +
  geom_point(size = 1.8, shape = 21, stroke = 0.2, colour = "white", alpha = 0.95) +
  scale_colour_manual(values = family_colours, guide = "none") +
  scale_fill_manual(  values = family_colours, guide = "none") +
  scale_x_continuous(
    labels = function(x) paste0(round(x / 1e6, 1), " Mb"),
    expand = expansion(mult = 0.01),
    limits = c(0, GENOME_LEN)
  ) +
  scale_y_continuous(limits = c(-5, 105), breaks = c(0, 50, 100),
                     labels = c("0%", "50%", "100%")) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.margin        = margin(0, 4, 4, 4, "mm")
  ) +
  labs(x = "Genome position (EFM006_1 chromosome)",
       y = "% ST736 genomes\nwith IS at locus",
       title = NULL)

# ── 6. Panel C: Flanking gene context strip ───────────────────────────────────
ctx <- is_df |>
  arrange(isBegin) |>
  mutate(
    pos_rank  = row_number(),
    up_type   = replace_na(up_type,   "none"),
    down_type = replace_na(down_type, "none"),
    # Short label for y-axis (family + Mb position)
    pos_label = sprintf("%s %.2fMb", family, mid / 1e6)
  )

tile_df <- bind_rows(
  ctx |> mutate(slot = "Upstream gene",     tile_type = up_type),
  ctx |> mutate(slot = "IS element",        tile_type = "IS/mobile"),
  ctx |> mutate(slot = "Downstream gene",   tile_type = down_type)
) |>
  mutate(
    slot      = factor(slot, levels = c("Upstream gene","IS element","Downstream gene")),
    tile_type = factor(tile_type, levels = names(context_colours))
  )

# Side strip for family colour
fam_strip <- ctx |>
  mutate(slot = "Family", tile_type = as.character(fam_fct))

p_context <- ggplot(tile_df,
                    aes(x = slot, y = pos_rank, fill = tile_type)) +
  geom_tile(colour = "white", linewidth = 0.15) +
  # Family colour strip on left
  geom_tile(data = fam_strip,
            aes(x = 0.2, y = pos_rank, fill = NULL),
            width = 0.25, height = 0.95,
            fill = family_colours[fam_strip$tile_type], colour = NA) +
  scale_fill_manual(values = context_colours, name = "Gene category",
                    drop = FALSE) +
  # y-axis: tick every 10 elements, labelled with family + position
  scale_y_continuous(
    breaks = ctx$pos_rank[ctx$pos_rank %% 10 == 1],
    labels = ctx$pos_label[ctx$pos_rank %% 10 == 1],
    expand = expansion(add = 0.5)
  ) +
  scale_x_discrete(expand = expansion(add = 0.4)) +
  theme_minimal(base_size = 8) +
  theme(
    axis.text.y      = element_text(size = 6.5, colour = "grey30"),
    axis.text.x      = element_text(size = 7.5, angle = 30, hjust = 1),
    panel.grid       = element_blank(),
    legend.position  = "right",
    legend.key.size  = unit(3, "mm"),
    plot.margin      = margin(4, 4, 4, 4, "mm")
  ) +
  labs(x = NULL, y = "IS element (sorted by genome position)",
       title = "Flanking gene context")

# ── 7. Assemble and save ──────────────────────────────────────────────────────
left_col  <- (p_map / p_cons) + plot_layout(heights = c(1.3, 1.7))
fig       <- left_col | p_context

ggsave(here("document","plots","efaecium_is_all_copies.pdf"),
       fig, width = 16, height = 11, device = cairo_pdf)
ggsave(here("document","plots","efaecium_is_all_copies.png"),
       fig, width = 16, height = 11, dpi = 180)
message("Saved: efaecium_is_all_copies.pdf / .png")

# ── 8. Print summary ──────────────────────────────────────────────────────────
cat("\n=== Conservation summary by family ===\n")
is_df |>
  group_by(family) |>
  summarise(
    n_loci            = n(),
    med_pct           = round(median(pct_cons, na.rm = TRUE), 1),
    n_conserved_gt50  = sum(pct_cons > 50,  na.rm = TRUE),
    n_strain_specific = sum(pct_cons <= 10, na.rm = TRUE),
    .groups = "drop"
  ) |>
  arrange(desc(n_loci)) |>
  print(n = Inf)

cat("\n=== Flanking context summary ===\n")
is_df |>
  count(up_type, down_type, sort = TRUE) |>
  print(n = 20)
