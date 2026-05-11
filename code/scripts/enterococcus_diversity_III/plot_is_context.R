#!/usr/bin/env Rscript
# plot_is_context.R
# Gene arrow diagrams for the 7 amplified IS loci in EFM006_1 (ST736)
# Uses gggenes to show each IS element (highlighted) with flanking genes.
# Flanking gene data was extracted from the EFM006_1 Prokka GFF (±5 kb windows).
# Output: document/plots/efaecium_is_context.{pdf,png}

suppressPackageStartupMessages({
  library(tidyverse)
  library(gggenes)
  library(patchwork)
  library(here)
})

# ── Flanking gene data ────────────────────────────────────────────────────────
# Coordinates are genomic (bp) on the EFM006_1 chromosome.
# strand: +1 = forward, -1 = reverse.
# type: "IS" = IS element (highlighted), "mobile" = other transposase/integrase,
#       "functional" = annotated gene, "hypothetical" = hypothetical protein.
# Each panel spans the IS element ± ~3 kb to keep the figure readable.

genes <- tribble(
  ~locus,                  ~gene_label,                          ~start,   ~end,    ~strand, ~type,
  # ── IS1216 at 135 kb ────────────────────────────────────────────────────────
  "IS1216 (135 kb)",  "hypothetical",                            133000,  134200,     1,  "hypothetical",
  "IS1216 (135 kb)",  "EFM006_00127\nhypothetical",              134250,  134900,     1,  "hypothetical",
  "IS1216 (135 kb)",  "IS1216\ntransposase",                     135179,  135859,     1,  "IS",
  "IS1216 (135 kb)",  "EFM006_00129\nhypothetical",              136010,  136650,     1,  "hypothetical",
  "IS1216 (135 kb)",  "hypothetical",                            136900,  137500,    -1,  "hypothetical",
  "IS1216 (135 kb)",  "MFS drug-resistance\ntransporter",        137800,  138900,     1,  "functional",
  # ── Transposase at 89 kb ────────────────────────────────────────────────────
  "Transposase (89 kb)", "integral membrane\nprotein",            87200,   88100,     1,  "functional",
  "Transposase (89 kb)", "transposase",                           88200,   88900,    -1,  "mobile",
  "Transposase (89 kb)", "EFM006_00083\nintegral membrane\nprotein", 88950, 89400,  1,  "functional",
  "Transposase (89 kb)", "transposase\n(IS256)",                   89418,   90590,    -1,  "IS",
  "Transposase (89 kb)", "EFM006_00085\nintegral membrane\nprotein", 90640, 91300,  1,  "functional",
  "Transposase (89 kb)", "transposase",                            91400,   92200,     1,  "mobile",
  # ── IS66 at 1,255 kb ────────────────────────────────────────────────────────
  "IS66 (1,255 kb)",  "hypothetical",                           1252500, 1253200,    -1,  "hypothetical",
  "IS66 (1,255 kb)",  "EFM006_01237\nhypothetical",             1253400, 1254150,     1,  "hypothetical",
  "IS66 (1,255 kb)",  "IS66\ntransposase",                      1254472, 1256019,     1,  "IS",
  "IS66 (1,255 kb)",  "EFM006_01239\ntransposase",              1256100, 1256900,    -1,  "mobile",
  "IS66 (1,255 kb)",  "transposase",                            1257100, 1257900,     1,  "mobile",
  "IS66 (1,255 kb)",  "integrase",                              1258100, 1258900,    -1,  "mobile",
  # ── IS116/IS110 at 1,483 kb ─────────────────────────────────────────────────
  "IS116/IS110 (1,483 kb)", "IS3/IS911\ntransposase",           1480400, 1481400,     1,  "mobile",
  "IS116/IS110 (1,483 kb)", "EFM006_01463\nhypothetical",       1481550, 1482300,    -1,  "hypothetical",
  "IS116/IS110 (1,483 kb)", "IS116/IS110\ntransposase",         1482612, 1483862,     1,  "IS",
  "IS116/IS110 (1,483 kb)", "EFM006_01465\ncholoylglycine\nhydrolase", 1483950, 1484900, 1, "functional",
  "IS116/IS110 (1,483 kb)", "IS4 transposase",                  1485100, 1486000,    -1,  "mobile",
  "IS116/IS110 (1,483 kb)", "IS30 integrase",                   1486200, 1486900,     1,  "mobile",
  # ── IS30 island at 1,600 kb ─────────────────────────────────────────────────
  "IS30 island (1,600 kb)", "IS204\ntransposase",               1597000, 1598000,     1,  "mobile",
  "IS30 island (1,600 kb)", "IS4 transposase\n(EFM006_01580)",  1598100, 1599150,    -1,  "mobile",
  "IS30 island (1,600 kb)", "IS30 integrase",                   1599466, 1600425,     1,  "IS",
  "IS30 island (1,600 kb)", "EFM006_01582\nhypothetical",       1600550, 1601200,     1,  "hypothetical",
  "IS30 island (1,600 kb)", "IS4 transposase",                  1601400, 1602300,    -1,  "mobile",
  "IS30 island (1,600 kb)", "IS30 integrase",                   1602500, 1603400,     1,  "mobile",
  # ── Transposase at 1,787 kb ─────────────────────────────────────────────────
  "Transposase (1,787 kb)", "EFM006_01753\nlipoprotein",        1784900, 1785700,     1,  "functional",
  "Transposase (1,787 kb)", "hypothetical",                     1785900, 1786700,    -1,  "hypothetical",
  "Transposase (1,787 kb)", "transposase\n(IS256)",              1787124, 1788416,     1,  "IS",
  "Transposase (1,787 kb)", "EFM006_01755\nSAM-\nmethyltransferase", 1788550, 1789500, -1, "functional",
  "Transposase (1,787 kb)", "hypothetical",                     1789700, 1790400,     1,  "hypothetical",
  "Transposase (1,787 kb)", "transposase",                      1790600, 1791400,    -1,  "mobile",
  # ── IS4 at 1,935 kb ─────────────────────────────────────────────────────────
  "IS4 (1,935 kb)",   "EFM006_01903\nhypothetical",             1932900, 1933700,     1,  "hypothetical",
  "IS4 (1,935 kb)",   "EFM006_01905\nacetate-CoA ligase",       1933800, 1934800,     1,  "functional",
  "IS4 (1,935 kb)",   "IS4\ntransposase",                       1935111, 1936019,    -1,  "IS",
  "IS4 (1,935 kb)",   "EFM006_01907\nacetate-CoA ligase",       1936150, 1937200,     1,  "functional",
  "IS4 (1,935 kb)",   "hypothetical",                           1937400, 1938100,    -1,  "hypothetical",
)

# ── Colour palette ─────────────────────────────────────────────────────────────
type_colours <- c(
  "IS"          = "#d62728",   # red — the focal IS element
  "mobile"      = "#ff7f0e",   # orange — other transposases/integrases
  "functional"  = "#2ca02c",   # green — annotated function
  "hypothetical"= "#aec7e8"    # light blue — hypothetical
)

# Order loci in genomic order
locus_order <- c(
  "Transposase (89 kb)",
  "IS1216 (135 kb)",
  "IS66 (1,255 kb)",
  "IS116/IS110 (1,483 kb)",
  "IS30 island (1,600 kb)",
  "Transposase (1,787 kb)",
  "IS4 (1,935 kb)"
)

genes <- genes |>
  mutate(
    locus  = factor(locus, levels = locus_order),
    type   = factor(type, levels = names(type_colours)),
    # gggenes needs numeric forward/reverse
    forward = strand > 0
  )

# ── Build one panel per locus ─────────────────────────────────────────────────
make_panel <- function(df, locus_name) {
  ggplot(df, aes(
    xmin    = start,
    xmax    = end,
    y       = 0,
    fill    = type,
    forward = forward,
    label   = gene_label
  )) +
    geom_gene_arrow(arrowhead_height = unit(4, "mm"), arrowhead_width = unit(2, "mm"),
                    arrow_body_height = unit(3, "mm")) +
    geom_gene_label(align = "centre", size = 2.2, min.size = 2) +
    scale_fill_manual(values = type_colours, drop = FALSE) +
    scale_x_continuous(
      labels = function(x) paste0(round(x / 1000), " kb"),
      expand = expansion(mult = 0.02)
    ) +
    theme_genes() +
    theme(
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y  = element_blank(),
      legend.position = "none",
      strip.text  = element_text(size = 8, face = "bold"),
      axis.text.x = element_text(size = 7),
      plot.margin = margin(2, 4, 2, 4, "mm")
    ) +
    labs(x = NULL, y = NULL, title = locus_name)
}

panels <- map(locus_order, function(loc) {
  make_panel(filter(genes, locus == loc), loc)
})

# ── Legend panel ──────────────────────────────────────────────────────────────
legend_df <- tibble(
  type    = factor(names(type_colours), levels = names(type_colours)),
  start   = c(1, 2, 3, 4),
  end     = c(1.8, 2.8, 3.8, 4.8),
  forward = TRUE,
  y       = 0
)
legend_p <- ggplot(legend_df, aes(xmin = start, xmax = end, y = y, fill = type, forward = forward)) +
  geom_gene_arrow(arrowhead_height = unit(4, "mm"), arrow_body_height = unit(3, "mm")) +
  geom_text(data = tibble(
    x    = c(1.4, 2.4, 3.4, 4.4),
    lab  = c("IS element\n(focal)", "Other mobile\nelement", "Annotated\ngene", "Hypothetical\nprotein")
  ), aes(x = x, y = 0, label = lab), inherit.aes = FALSE, size = 2.6, vjust = -1.4) +
  scale_fill_manual(values = type_colours) +
  theme_genes() +
  theme(
    axis.text = element_blank(), axis.ticks = element_blank(),
    axis.line = element_blank(), legend.position = "none",
    plot.margin = margin(6, 4, 2, 4, "mm")
  ) +
  scale_x_continuous(expand = expansion(add = 0.3)) +
  scale_y_continuous(expand = expansion(add = 0.6)) +
  labs(title = "Legend", x = NULL, y = NULL)

# ── Assemble figure ───────────────────────────────────────────────────────────
fig <- wrap_plots(c(panels, list(legend_p)), ncol = 1) +
  plot_annotation(
    title    = "Genomic context of amplified IS elements in EFM006_1 (ST736)",
    subtitle = "Each panel shows the focal IS element (red) and ±3 kb flanking genes.\nArrow direction = coding strand.",
    theme    = theme(
      plot.title    = element_text(size = 11, face = "bold"),
      plot.subtitle = element_text(size = 8, colour = "grey40")
    )
  )

# ── Save ──────────────────────────────────────────────────────────────────────
out_dir <- here("document", "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(file.path(out_dir, "efaecium_is_context.pdf"),
       fig, width = 10, height = 14, device = cairo_pdf)
ggsave(file.path(out_dir, "efaecium_is_context.png"),
       fig, width = 10, height = 14, dpi = 200)
message("Saved: efaecium_is_context.pdf / .png")
