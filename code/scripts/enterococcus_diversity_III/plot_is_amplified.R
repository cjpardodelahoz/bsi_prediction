#!/usr/bin/env Rscript
# plot_is_amplified.R
# Focused visualization of the 7 depth-amplified IS loci in EFM006_1 (ST736):
#   A — Chromosome linear map showing where the 7 loci are
#   B — Per-locus context strip: upstream gene name | IS element | downstream gene name
#       with conservation % bar on the left
#
# Uses ISEScan-verified family and coordinate annotations; isBegin/isEnd are
# the full IS element boundaries (including TIRs), not the ORF sub-coordinates.
#
# Inputs:
#   analyses/enterococcus_diversity_III/efm006_isescan.tsv
#   analyses/enterococcus_diversity_III/efm006_cds.tsv
#   analyses/enterococcus_diversity_III/isescan_comparison/is_all_copies_conservation.tsv
# Outputs:
#   document/plots/efaecium_is_amplified.{pdf,png}

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(here)
})

# ── Family colours (consistent with all-copies figure) ────────────────────────
family_colours <- c(
  "ISL3"        = "#e41a1c",
  "IS30"        = "#ff7f00",
  "IS256"       = "#984ea3",
  "IS3"         = "#4dac26",
  "IS110"       = "#377eb8",
  "IS66"        = "#f781bf",
  "IS982"       = "#a65628",
  "IS1182"      = "#969696",
  "IS1380"      = "#6baed6",
  "IS21"        = "#cab2d6",
  "IS4"         = "#1f78b4",
  "IS6"         = "#fdbf6f",
  "IS200/IS605" = "#b15928"
)

# Gene-category tile colours
ctx_fill <- c(
  "IS/mobile"   = "#e88080",
  "functional"  = "#7ec87e",
  "hypothetical"= "#aec7e8",
  "none"        = "grey92"
)
# Text colour on each tile background
ctx_text <- c(
  "IS/mobile"   = "white",
  "functional"  = "white",
  "hypothetical"= "grey25",
  "none"        = "grey50"
)

# ── 1. The 7 amplified loci: isBegin values from ISEScan + depth info ─────────
# Depth ratios from the windowed coverage analysis (observed / median depth)
amp_meta <- tribble(
  ~isBegin,  ~depth_ratio, ~est_copies,
  135104,    16.2,         "~16",   # IS1216 / IS6 family
   88960,     2.8,         "~3",    # IS256
 1254478,     2.1,         "~2",    # IS66
 1482473,     3.2,         "~3",    # IS110
 1604484,     2.1,         "~2",    # IS30
 1787058,     3.8,         "~4",    # ISL3
 1935091,     3.0,         "~3"     # IS982  (Prokka annotated as "IS4 transposase"
                                    #         but ISEScan family = IS982)
)

# ── 2. Read ISEScan and filter ────────────────────────────────────────────────
col_names <- c("seqID","family","cluster","isBegin","isEnd","isLen",
               "ncopy4is","start1","end1","start2","end2","score",
               "irId","irLen","nGaps","orfBegin","orfEnd","strand",
               "orfLen","Evalue","Evalue4copy","type","ov","tir")

is_raw <- read_tsv(
  here("analyses","enterococcus_diversity_III","efm006_isescan.tsv"),
  col_names = col_names, comment = "seqID",
  col_types = cols(.default = col_character())
)

is_amp <- is_raw |>
  mutate(isBegin = as.integer(isBegin), isEnd = as.integer(isEnd)) |>
  filter(isBegin %in% amp_meta$isBegin) |>
  mutate(
    mid      = (isBegin + isEnd) / 2,
    is_label = paste0(family, "_", isBegin),
    fam_fct  = factor(family, levels = names(family_colours))
  ) |>
  left_join(amp_meta, by = "isBegin") |>
  arrange(isBegin)

cat("Amplified IS elements (ISEScan coordinates — isBegin/isEnd include TIRs):\n")
print(is_amp |> select(family, isBegin, isEnd, depth_ratio, est_copies))

# ── 3. Flanking gene annotations ──────────────────────────────────────────────
cds_df <- read_tsv(
  here("analyses","enterococcus_diversity_III","efm006_cds.tsv"),
  col_names = c("locus_tag","start","end","strand","product"),
  col_types = "ciicc"
)

classify_gene <- function(prod) {
  case_when(
    grepl("transpos|integrase|recombinase|resolvase|insertion sequence",
          prod, ignore.case = TRUE) ~ "IS/mobile",
    grepl("hypothetical", prod, ignore.case = TRUE) ~ "hypothetical",
    is.na(prod) ~ "none",
    TRUE ~ "functional"
  )
}

get_flanking <- function(is_begin, is_end) {
  up   <- cds_df |> filter(end   < is_begin) |> slice_max(end,   n = 1, with_ties = FALSE)
  down <- cds_df |> filter(start > is_end)   |> slice_min(start, n = 1, with_ties = FALSE)
  tibble(
    up_tag   = if (nrow(up)   > 0) up$locus_tag[1]  else NA_character_,
    up_prod  = if (nrow(up)   > 0) up$product[1]    else NA_character_,
    up_type  = if (nrow(up)   > 0) classify_gene(up$product[1]) else "none",
    dn_tag   = if (nrow(down) > 0) down$locus_tag[1] else NA_character_,
    dn_prod  = if (nrow(down) > 0) down$product[1]   else NA_character_,
    dn_type  = if (nrow(down) > 0) classify_gene(down$product[1]) else "none"
  )
}

flanking <- map2_dfr(is_amp$isBegin, is_amp$isEnd, get_flanking)
is_amp   <- bind_cols(is_amp, flanking)

# Truncate product names for tile labels (keep locus_tag as secondary if long)
trunc_label <- function(tag, prod, n = 26) {
  ifelse(is.na(prod), "—",
         paste0(tag, "\n", str_trunc(prod, n, side = "right", ellipsis = "…")))
}

is_amp <- is_amp |>
  mutate(
    up_label = trunc_label(up_tag, up_prod),
    dn_label = trunc_label(dn_tag, dn_prod),
    is_label_display = paste0(family, "\n", est_copies, " copies\n",
                              round((isEnd - isBegin + 1) / 1e3, 1), " kb IS")
  )

cat("\nFlanking genes:\n")
print(is_amp |> select(family, isBegin, up_tag, up_prod, dn_tag, dn_prod))

# ── 4. Conservation ───────────────────────────────────────────────────────────
cons_raw <- read_tsv(
  here("analyses","enterococcus_diversity_III","isescan_comparison",
       "is_all_copies_conservation.tsv"),
  col_types = cols(.default = col_character())
) |>
  mutate(is_nearby = as.integer(is_nearby))

cons <- cons_raw |>
  mutate(is_label = sub("_[LR]$", "", query)) |>
  group_by(is_label, genome_acc) |>
  summarise(is_present = as.integer(any(is_nearby == 1)), .groups = "drop") |>
  group_by(is_label) |>
  summarise(
    n_genomes = n(),
    n_with_is = sum(is_present),
    pct_cons  = round(100 * n_with_is / n_genomes, 1),
    .groups = "drop"
  )

is_amp <- is_amp |> left_join(cons, by = "is_label")

cat("\nConservation:\n")
print(is_amp |> select(family, isBegin, pct_cons, n_with_is, n_genomes))

# ── 5. Panel A: Chromosome map ────────────────────────────────────────────────
GENOME_LEN <- 2940000

p_map <- ggplot(is_amp, aes(fill = fam_fct, colour = fam_fct)) +
  annotate("segment", x = 0, xend = GENOME_LEN, y = 0, yend = 0,
           colour = "grey55", linewidth = 1.2) +
  # IS element footprints
  geom_rect(aes(xmin = isBegin, xmax = isEnd, ymin = -0.55, ymax = 0),
            colour = NA, alpha = 0.85) +
  # Lollipop sticks
  geom_segment(aes(x = mid, xend = mid, y = 0, yend = 0.45),
               linewidth = 0.9) +
  geom_point(aes(x = mid, y = 0.45), size = 4.5, shape = 21,
             colour = "white", stroke = 0.5, alpha = 0.95) +
  # Locus labels above
  geom_text(aes(x = mid, y = 0.68,
                label = paste0(family, "\n", round(mid / 1e3), " kb")),
            size = 2.6, lineheight = 0.9, colour = "grey15") +
  scale_fill_manual(values   = family_colours, guide = "none") +
  scale_colour_manual(values = family_colours, guide = "none") +
  scale_x_continuous(
    labels = function(x) paste0(x / 1e6, " Mb"),
    expand = expansion(mult = 0.02),
    limits = c(0, GENOME_LEN)
  ) +
  scale_y_continuous(breaks = NULL, limits = c(-0.75, 1.1)) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid    = element_blank(),
    axis.title.y  = element_blank(),
    axis.text.y   = element_blank(),
    plot.margin   = margin(4, 4, 2, 4, "mm")
  ) +
  labs(x = "EFM006_1 chromosome position",
       title = "Seven depth-amplified IS loci in EFM006_1 (ST736)",
       subtitle = paste0(
         "Depth ratios >2\u00d7 chromosome median; IS element boundaries show the full ",
         "element including TIRs (isBegin\u2013isEnd), not just the ORF"
       ))

# ── 6. Panel B: Context strip ─────────────────────────────────────────────────
# Rows sorted by genome position (already arranged above)
ctx <- is_amp |>
  mutate(
    row       = row_number(),
    row_label = paste0(family, " (", round(isBegin / 1e3), " kb)"),
    cons_str  = paste0(pct_cons, "%\n(", n_with_is, "/", n_genomes, ")")
  )

# ─ Tile data: 3 slots per row ─
tile_df <- bind_rows(
  ctx |> mutate(slot = "Upstream gene",   label_text = up_label, fill_cat = up_type),
  ctx |> mutate(slot = "IS element",      label_text = is_label_display, fill_cat = "IS/mobile"),
  ctx |> mutate(slot = "Downstream gene", label_text = dn_label, fill_cat = dn_type)
) |>
  mutate(
    slot      = factor(slot, levels = c("Upstream gene","IS element","Downstream gene")),
    fill_cat  = factor(fill_cat, levels = names(ctx_fill)),
    text_col  = ctx_text[as.character(fill_cat)]
  )

# ─ Conservation bar: thin horizontal bar left of the tile strip ─
# We'll add it as geom_tile with a separate x level
cons_tile <- ctx |>
  mutate(
    slot     = "ST736 conservation",
    fill_cat = "none"
  )

p_ctx <- ggplot() +
  # Conservation bar (proportional fill)
  geom_tile(data = ctx,
            aes(x = "ST736\nconservation", y = row),
            fill = "grey90", colour = "white", width = 0.9, height = 0.85) +
  geom_tile(data = ctx,
            aes(x = "ST736\nconservation", y = row,
                width = 0.9 * pct_cons / 100,
                fill = fam_fct),
            height = 0.85, colour = NA, alpha = 0.85,
            position = position_nudge(x = -(0.9 * (1 - ctx$pct_cons / 100)) / 2)) +
  geom_text(data = ctx,
            aes(x = "ST736\nconservation", y = row, label = cons_str),
            size = 2.0, colour = "grey25", lineheight = 0.85) +
  # Gene context tiles
  geom_tile(data = tile_df,
            aes(x = slot, y = row, fill = fill_cat),
            colour = "white", linewidth = 0.4, width = 0.95, height = 0.85) +
  # Gene labels inside tiles
  geom_text(data = tile_df,
            aes(x = slot, y = row, label = label_text, colour = text_col),
            size = 2.1, lineheight = 0.85) +
  scale_fill_manual(
    values = c(ctx_fill, setNames(unname(family_colours), names(family_colours))),
    name   = "Gene category",
    breaks = names(ctx_fill),   # only show gene categories in legend
    labels = names(ctx_fill),
    drop   = FALSE
  ) +
  scale_colour_identity() +
  scale_y_continuous(
    breaks = ctx$row,
    labels = ctx$row_label,
    expand = expansion(add = 0.5)
  ) +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid       = element_blank(),
    axis.text.y      = element_text(size = 8.5, colour = "grey20", face = "bold"),
    axis.text.x      = element_text(size = 8),
    legend.position  = "right",
    legend.key.size  = unit(3.5, "mm"),
    plot.margin      = margin(2, 4, 4, 4, "mm")
  ) +
  labs(x = NULL, y = NULL,
       title = "Flanking gene context and conservation across 51 public ST736 genomes")

# ── 7. Assemble and save ──────────────────────────────────────────────────────
fig <- p_map / p_ctx + plot_layout(heights = c(1.1, 2.4))

ggsave(here("document","plots","efaecium_is_amplified.pdf"),
       fig, width = 13, height = 10, device = cairo_pdf)
ggsave(here("document","plots","efaecium_is_amplified.png"),
       fig, width = 13, height = 10, dpi = 180)
message("Saved: efaecium_is_amplified.pdf / .png")
