#!/usr/bin/env Rscript
#
# plot_plasmid_landscape.R
# Phase IX-G: Visualisation of E. faecium clinical isolate intra-ST genomic variation
#
# Produces four figures:
#   1. Plasmid landscape  — dotplot of contig sizes by isolate, coloured by group
#   2. AMR gene matrix    — presence/absence heatmap of resistance genes across isolates
#   3. Tn1546 gggenes     — linear gene diagrams: ST18 (intact) vs ST736 (IS-elaborated)
#   4. Panaroo summary    — core/shell/accessory counts for ST18 and ST736
#
# Run locally:
#   conda run -n r-4.4.2 Rscript code/scripts/enterococcus_diversity_III/plot_plasmid_landscape.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(gggenes)
  library(ggtext)
  library(patchwork)
  library(stringr)
  library(scales)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
ANA    <- "analyses/enterococcus_diversity_III"
OUT    <- file.path(ANA, "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

PLASMID_GROUPS <- file.path(ANA, "plasmid_clustering", "plasmid_groups.tsv")
PLASMID_PA     <- file.path(ANA, "plasmid_clustering", "plasmid_presence_absence.tsv")
CARD_TSV       <- file.path(ANA, "abricate", "all_card.tsv")
TN1546_TSV     <- file.path(ANA, "tn1546", "tn1546_summary.tsv")

# Optional (produced after mob_suite / amrfinderplus complete)
AMRFINDER_TSV  <- file.path(ANA, "amrfinderplus", "all_amrfinder.tsv")
MOBTYPER_TSV   <- file.path(ANA, "mob_recon", "all_mobtyper.tsv")
PANAROO_ST18   <- file.path(ANA, "panaroo_ST18", "summary_statistics.txt")
PANAROO_ST736  <- file.path(ANA, "panaroo_ST736", "summary_statistics.txt")

# ── Isolate ordering ──────────────────────────────────────────────────────────
ISOLATE_ORDER <- c("cp18", "cp19", "cp20", "cp21", "cp23",
                   "cp30", "cp31", "cp32", "cp33")
ST_MAP <- c(
  cp18 = "ST18", cp19 = "ST18", cp20 = "ST18", cp21 = "ST18", cp23 = "ST18",
  cp30 = "ST736", cp31 = "ST736", cp32 = "ST736", cp33 = "ST736"
)
GROUP_COLORS <- c(
  G01 = "#4e79a7",   # large megaplasmid backbone
  G02 = "#f28e2b",   # medium replicon (Tn1546)
  G03 = "#59a14f",   # small ST736 accessory 1
  G04 = "#edc948",   # small ST18 accessory
  G05 = "#76b7b2"    # small ST736 accessory 2
)

# ── Figure 1: Plasmid landscape ───────────────────────────────────────────────
pg <- read.delim(PLASMID_GROUPS, sep = "\t", stringsAsFactors = FALSE)
pg$isolate   <- factor(pg$isolate, levels = ISOLATE_ORDER)
pg$ST        <- ST_MAP[pg$isolate]
pg$group     <- factor(pg$group, levels = names(GROUP_COLORS))
pg$shape     <- case_when(
  pg$topology == "circular"          ~ "Circular",
  pg$topology == "linear-open-open"  ~ "Linear (incomplete)",
  TRUE                               ~ "Fragment (unknown)"
)

group_labels <- c(
  G01 = "G01: megaplasmid\nfamily (G01-L & G01-S)",
  G02 = "G02: Tn1546\nplasmid",
  G03 = "G03: small\n(ST736)",
  G04 = "G04: small\n(ST18)",
  G05 = "G05: small\n(ST736)"
)

# Sub-element label for G01-L vs G01-S
pg$g01_sublabel <- case_when(
  pg$group == "G01" & pg$size_bp > 100000 ~ "G01-L (backbone)",
  pg$group == "G01" & pg$size_bp <= 100000 ~ "G01-S (mini)",
  TRUE ~ as.character(pg$group)
)

# Representative (non-fragment) contigs for size reference lines
rep_contigs <- pg %>% filter(topology == "circular" | topology == "linear-open-open") %>%
  group_by(group) %>% slice_max(size_bp, n = 1)

p_landscape <- ggplot(pg, aes(x = isolate, y = size_bp, colour = group,
                               shape = shape)) +
  geom_jitter(width = 0.15, height = 0, size = 3.5, alpha = 0.85) +
  scale_y_log10(
    labels = function(x) ifelse(x >= 1e6, paste0(x/1e6, " Mb"),
                          ifelse(x >= 1e3, paste0(x/1e3, " kb"), x)),
    breaks = c(1e3, 5e3, 1e4, 5e4, 1e5, 2.5e5, 5e5)
  ) +
  scale_colour_manual(
    values = GROUP_COLORS,
    labels = group_labels,
    name   = "Plasmid group"
  ) +
  scale_shape_manual(
    values = c("Circular" = 16, "Linear (incomplete)" = 1, "Fragment (unknown)" = 2),
    name   = "Contig topology"
  ) +
  geom_vline(xintercept = 5.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  annotate("text", x = 3, y = 4e5, label = "ST18",  size = 3.5, colour = "grey40") +
  annotate("text", x = 7.5, y = 4e5, label = "ST736", size = 3.5, colour = "grey40") +
  labs(
    x = "Isolate",
    y = "Contig size (bp, log scale)",
    title = "Plasmid landscape: non-chromosomal contigs by group"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_line(colour = "grey92"),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

ggsave(file.path(OUT, "fig_plasmid_landscape.pdf"), p_landscape,
       width = 10, height = 6)
ggsave(file.path(OUT, "fig_plasmid_landscape.png"), p_landscape,
       width = 10, height = 6, dpi = 200)
message("[OK] Figure 1: plasmid landscape")

# ── Figure 2: AMR gene presence/absence heatmap ───────────────────────────────
card_raw <- read.delim(CARD_TSV, sep = "\t", comment.char = "", stringsAsFactors = FALSE)
# Strip path from #FILE column to get isolate name
card_raw$isolate <- sub(".*/prokka_isolates/([^/]+)/.*", "\\1", card_raw$X.FILE)
card_raw$RESISTANCE <- gsub(";", "\n", card_raw$RESISTANCE)

# Deduplicate (multiple copies / slight coverage variation)
card_uniq <- card_raw %>%
  select(isolate, GENE, RESISTANCE, X.IDENTITY) %>%
  group_by(isolate, GENE) %>%
  summarise(max_id = max(X.IDENTITY), .groups = "drop")

# Simplify van gene names
card_uniq <- card_uniq %>%
  mutate(GENE_SHORT = case_when(
    str_detect(GENE, "vanA$")  ~ "vanA",
    str_detect(GENE, "vanH_")  ~ "vanH",
    str_detect(GENE, "vanR_")  ~ "vanR",
    str_detect(GENE, "vanS_")  ~ "vanS",
    str_detect(GENE, "vanX_")  ~ "vanX",
    str_detect(GENE, "vanY_")  ~ "vanY",
    str_detect(GENE, "vanZ_")  ~ "vanZ",
    TRUE ~ GENE
  ))

# Build full presence/absence matrix
all_genes <- unique(card_uniq$GENE_SHORT)
all_isolates <- ISOLATE_ORDER

pa_matrix <- expand.grid(
  isolate = all_isolates,
  GENE_SHORT = all_genes,
  stringsAsFactors = FALSE
) %>%
  left_join(
    card_uniq %>% select(isolate, GENE_SHORT, max_id),
    by = c("isolate", "GENE_SHORT")
  ) %>%
  mutate(present = !is.na(max_id),
         max_id = ifelse(is.na(max_id), 0, max_id))

pa_matrix$isolate <- factor(pa_matrix$isolate, levels = ISOLATE_ORDER)
pa_matrix$ST      <- ST_MAP[pa_matrix$isolate]

# Gene class annotation for y-axis ordering
gene_class <- card_raw %>%
  select(GENE, RESISTANCE) %>%
  distinct() %>%
  mutate(GENE_SHORT = case_when(
    str_detect(GENE, "vanA$")  ~ "vanA",
    str_detect(GENE, "vanH_")  ~ "vanH",
    str_detect(GENE, "vanR_")  ~ "vanR",
    str_detect(GENE, "vanS_")  ~ "vanS",
    str_detect(GENE, "vanX_")  ~ "vanX",
    str_detect(GENE, "vanY_")  ~ "vanY",
    str_detect(GENE, "vanZ_")  ~ "vanZ",
    TRUE ~ GENE
  )) %>%
  mutate(class = case_when(
    str_detect(RESISTANCE, "glycopeptide")         ~ "Glycopeptide (VanA)",
    str_detect(RESISTANCE, "aminoglycoside")        ~ "Aminoglycoside",
    str_detect(RESISTANCE, "macrolide")             ~ "Macrolide/MLSB",
    str_detect(RESISTANCE, "tetracycline")          ~ "Tetracycline",
    str_detect(RESISTANCE, "fluoroquinolone")       ~ "Fluoroquinolone",
    str_detect(RESISTANCE, "diaminopyrimidine")     ~ "Diaminopyrimidine",
    TRUE ~ "Other"
  )) %>%
  select(GENE_SHORT, class) %>%
  distinct()

class_order <- c("Glycopeptide (VanA)", "Aminoglycoside", "Macrolide/MLSB",
                 "Tetracycline", "Fluoroquinolone", "Diaminopyrimidine", "Other")
gene_order <- gene_class %>%
  mutate(class = factor(class, levels = class_order)) %>%
  arrange(class, GENE_SHORT) %>%
  pull(GENE_SHORT) %>%
  unique()

pa_matrix$GENE_SHORT <- factor(pa_matrix$GENE_SHORT, levels = rev(gene_order))

# Colour by ST and gene class for tiles; grey absent
class_colors <- c(
  "Glycopeptide (VanA)" = "#e15759",
  "Aminoglycoside"      = "#f28e2b",
  "Macrolide/MLSB"      = "#59a14f",
  "Tetracycline"        = "#4e79a7",
  "Fluoroquinolone"     = "#b07aa1",
  "Diaminopyrimidine"   = "#76b7b2",
  "Other"               = "#bab0ac"
)

pa_matrix_annotated <- pa_matrix %>%
  left_join(gene_class, by = "GENE_SHORT") %>%
  mutate(fill_col = ifelse(present, class, "absent"))

p_amr <- ggplot(pa_matrix_annotated,
                aes(x = isolate, y = GENE_SHORT, fill = fill_col)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(data = pa_matrix_annotated %>% filter(present & max_id < 100),
            aes(label = sprintf("%.0f%%", max_id)),
            size = 2.2, colour = "white") +
  scale_fill_manual(
    values = c(class_colors, absent = "grey90"),
    breaks = names(class_colors),
    name = "Resistance class"
  ) +
  geom_vline(xintercept = 5.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  labs(
    x = "Isolate", y = NULL,
    title = "AMR gene content (ABRicate / CARD database)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    axis.text.y = element_text(size = 9),
    legend.position = "right"
  )

ggsave(file.path(OUT, "fig_amr_heatmap.pdf"), p_amr, width = 10, height = 8)
ggsave(file.path(OUT, "fig_amr_heatmap.png"), p_amr, width = 10, height = 8, dpi = 200)
message("[OK] Figure 2: AMR heatmap")

# ── Figure 3: Tn1546 gggenes diagram ─────────────────────────────────────────
# Van gene coordinates extracted from Prokka GFF (extract_van_coords.py)
# cp18 (ST18 representative): EFMCP18_3 (48,218 bp)
# cp30 (ST736 representative): EFMCP30_4 (35,338 bp)

van_coords <- tribble(
  ~isolate, ~contig, ~start, ~end, ~strand, ~gene, ~gene_type,
  # ST18 cp18 — clean operon, all + strand
  "cp18", "EFMCP18_3", 27553, 28248, "+", "vanR", "van_gene",
  "cp18", "EFMCP18_3", 28286, 29380, "+", "vanS", "van_gene",
  "cp18", "EFMCP18_3", 29595, 30563, "+", "vanH", "van_gene",
  "cp18", "EFMCP18_3", 30556, 31587, "+", "vanA", "van_gene",
  "cp18", "EFMCP18_3", 31593, 32201, "+", "vanX", "van_gene",
  "cp18", "EFMCP18_3", 32629, 33540, "+", "vanY", "van_gene",
  "cp18", "EFMCP18_3", 33693, 34178, "+", "vanZ", "van_gene",
  # ST736 cp30 — IS-interrupted operon
  "cp30", "EFMCP30_4", 13949, 14644, "+", "vanR",  "van_gene",
  "cp30", "EFMCP30_4", 14682, 15776, "+", "vanS",  "van_gene",
  "cp30", "EFMCP30_4", 15874, 17166, "-", "ISL3",  "IS_element",   # ISL3 between vanS and vanH
  "cp30", "EFMCP30_4", 17498, 18466, "+", "vanH",  "van_gene",
  "cp30", "EFMCP30_4", 18459, 19490, "+", "vanA",  "van_gene",
  "cp30", "EFMCP30_4", 19496, 20104, "+", "vanX",  "van_gene",
  "cp30", "EFMCP30_4", 20193, 20873, "-", "IS1216","IS_element",   # IS6/IS1216 between vanX and vanY
  "cp30", "EFMCP30_4", 21274, 22185, "+", "vanY",  "van_gene",
  "cp30", "EFMCP30_4", 22446, 23126, "+", "IS1216","IS_element",   # IS6/IS1216 between vanY and vanZ
  "cp30", "EFMCP30_4", 23721, 24284, "+", "TnpR",  "IS_element",   # Tn1546 resolvase
  "cp30", "EFMCP30_4", 26090, 26533, "-", "vanZ",  "van_gene"
)

# Normalise coordinates so each molecule starts at 1
van_coords <- van_coords %>%
  group_by(isolate) %>%
  mutate(
    offset   = min(start) - 1,
    start_n  = start - offset,
    end_n    = end   - offset,
    orientation = ifelse(strand == "+", 1, -1),
    molecule = paste0(isolate, " (", contig, ")")
  ) %>%
  ungroup()

# Add ST and span annotations
van_coords <- van_coords %>%
  mutate(
    ST    = ifelse(isolate == "cp18", "ST18 (cp18, intact)", "ST736 (cp30, IS-elaborated)"),
    label = case_when(
      gene_type == "van_gene" ~ gene,
      gene == "TnpR"          ~ "TnpR",
      TRUE                    ~ gene
    )
  )

gene_fill <- c(
  vanR = "#4e79a7", vanS = "#4e79a7",              # regulatory (blue)
  vanH = "#f28e2b", vanA = "#e15759",              # biosynthetic (orange/red)
  vanX = "#76b7b2", vanY = "#59a14f", vanZ = "#b07aa1",  # accessory
  ISL3 = "#bab0ac", IS1216 = "#bab0ac", TnpR = "#d3d3d3" # IS elements (grey)
)

p_tn1546 <- ggplot(van_coords,
                    aes(xmin = start_n, xmax = end_n, y = ST,
                        fill = gene, forward = orientation,
                        label = label)) +
  geom_gene_arrow(arrowhead_height = unit(8, "mm"), arrowhead_width = unit(3, "mm"),
                  arrow_body_height = unit(5, "mm"), colour = "grey30", linewidth = 0.3) +
  geom_gene_label(align = "centre", size = 2.8) +
  scale_fill_manual(values = gene_fill, guide = "none") +
  scale_x_continuous(labels = label_comma(scale = 1e-3, suffix = " kb")) +
  facet_wrap(~ST, ncol = 1, scales = "free") +
  labs(
    x = "Position (kb, relative to operon start)",
    y = NULL,
    title = "Tn1546 / VanA operon structure",
    subtitle = "ST18: intact 6.6 kb operon on 48 kb G02 plasmid | ST736: IS-elaborated 12.6 kb on 35 kb G02 plasmid"
  ) +
  theme_genes() +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 9, colour = "grey40")
  )

ggsave(file.path(OUT, "fig_tn1546_gggenes.pdf"), p_tn1546, width = 12, height = 5)
ggsave(file.path(OUT, "fig_tn1546_gggenes.png"), p_tn1546, width = 12, height = 5, dpi = 200)
message("[OK] Figure 3: Tn1546 gggenes")

# ── Figure 4: Panaroo summary bar chart ──────────────────────────────────────
parse_panaroo_summary <- function(f, st) {
  if (!file.exists(f)) return(NULL)
  lines <- readLines(f)
  vals <- sapply(lines, function(l) as.integer(str_extract(l, "[0-9]+")))
  tibble(
    ST       = st,
    category = c("Core\n(≥99%)", "Soft core\n(95–99%)", "Shell\n(15–95%)", "Cloud\n(<15%)"),
    count    = vals[1:4]
  )
}

pan_data <- bind_rows(
  parse_panaroo_summary(PANAROO_ST18,  "ST18"),
  parse_panaroo_summary(PANAROO_ST736, "ST736")
)

if (nrow(pan_data) > 0) {
  cat_colors <- c(
    "Core\n(≥99%)"      = "#4e79a7",
    "Soft core\n(95–99%)" = "#76b7b2",
    "Shell\n(15–95%)"   = "#f28e2b",
    "Cloud\n(<15%)"     = "#bab0ac"
  )
  pan_data$category <- factor(pan_data$category, levels = rev(names(cat_colors)))

  p_panaroo <- ggplot(pan_data, aes(x = ST, y = count, fill = category)) +
    geom_col(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = count), position = position_stack(vjust = 0.5),
              colour = "white", size = 3.5) +
    scale_fill_manual(values = cat_colors, name = "Gene category") +
    labs(
      x = NULL, y = "Number of gene clusters",
      title = "Pan-genome composition (Panaroo)"
    ) +
    theme_bw(base_size = 11)

  ggsave(file.path(OUT, "fig_panaroo_summary.pdf"), p_panaroo, width = 6, height = 5)
  ggsave(file.path(OUT, "fig_panaroo_summary.png"), p_panaroo, width = 6, height = 5, dpi = 200)
  message("[OK] Figure 4: Panaroo summary")
} else {
  message("[SKIP] Panaroo summary files not yet available")
}

# ── Figure 5: Plasmid group presence/absence heatmap ─────────────────────────
pa <- read.delim(PLASMID_PA, sep = "\t", stringsAsFactors = FALSE)

pa_long <- pa %>%
  select(-group_size_bp, -n_contigs) %>%
  pivot_longer(cols = all_of(ISOLATE_ORDER),
               names_to = "isolate", values_to = "status")

pa_long$isolate <- factor(pa_long$isolate, levels = ISOLATE_ORDER)
pa_long$ST      <- ST_MAP[pa_long$isolate]

group_desc <- c(
  "G01-L" = "G01-L\nMegaplasmid backbone\n(155–269 kb)",
  "G01-S" = "G01-S\nMini-plasmid\n(55–65 kb)",
  "G02"   = "G02\nTn1546 plasmid\n(31–48 kb)",
  "G03"   = "G03\nSmall ST736\n(7 kb)",
  "G04"   = "G04\nSmall ST18\n(2 kb)",
  "G05"   = "G05\nSmall ST736\n(2 kb)"
)
pa_long$group_label <- group_desc[pa_long$group]
pa_long$group_label <- factor(pa_long$group_label, levels = rev(group_desc))

p_pa <- ggplot(pa_long, aes(x = isolate, y = group_label, fill = status)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  scale_fill_manual(
    values = c("present" = "#4e79a7", "fragment" = "#a8c4e0", "absent" = "grey90"),
    name = ""
  ) +
  geom_vline(xintercept = 5.5, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  # Separator between G01-L/G01-S and the rest
  geom_hline(yintercept = 4.5, linetype = "solid", colour = "grey60", linewidth = 0.3) +
  labs(
    x = "Isolate", y = NULL,
    title = "Plasmid group presence/absence"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    axis.text.y = element_text(size = 9.5)
  )

ggsave(file.path(OUT, "fig_plasmid_PA.pdf"), p_pa, width = 8, height = 4.5)
ggsave(file.path(OUT, "fig_plasmid_PA.png"), p_pa, width = 8, height = 4.5, dpi = 200)
message("[OK] Figure 5: Plasmid PA heatmap")

# ── Composite figure ──────────────────────────────────────────────────────────
if (nrow(pan_data) > 0) {
  composite <- (p_landscape | p_pa) /
               p_tn1546 /
               (p_amr | p_panaroo) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 13))

  ggsave(file.path(OUT, "fig_composite_IX.pdf"), composite,
         width = 18, height = 20)
  ggsave(file.path(OUT, "fig_composite_IX.png"), composite,
         width = 18, height = 20, dpi = 150)
  message("[OK] Composite figure saved")
} else {
  message("[SKIP] Composite figure deferred until Panaroo ST736 results available")
}

message("[DONE] All figures saved to: ", OUT)
