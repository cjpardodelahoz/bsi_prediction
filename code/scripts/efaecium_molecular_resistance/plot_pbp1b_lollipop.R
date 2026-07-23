#!/usr/bin/env Rscript
# plot_pbp1b_lollipop.R
#
# Mirrored lollipop plot of the 23-position pbp1B / PbpF mismatch table
# (Phase I of efaecium_molecular_resistance.qmd). A single reference
# backbone is drawn (1179C_ST18 / novelST numbering — these two "fast"
# strains are colinear with zero indels, so they share one coordinate
# system). Mutations in patient 1179's slow strain (ST736) are drawn as
# upward lollipops; mutations in patient 1044's slow strain (ST789) are
# drawn as downward lollipops. Shared positions (present in both patient
# comparisons) appear as a matched up+down pair at the same x position;
# the two patient-private positions (189, 218) appear on only one side
# and are coloured grey to flag them as private.
#
# Domain shading uses HMM-validated Pfam boundaries from a single-protein
# hmmscan of the 1179C_ST18 reference against Pfam-A (see
# hmmscan_pbp1b_domains.sh): Transglycosylase (PF00912) 88-273,
# Transpeptidase (PF00905) 394-637 (both highly significant; other weak
# hits in the same scan were not).
#
# Output: document/plots/pbp1b_lollipop.{pdf,png}

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
})

PROTEIN_LEN <- 781

# 23-position mismatch table (same values as call_pbp1b_genotypes.py POSITIONS
# and the Phase I table in efaecium_molecular_resistance.qmd).
# ref = ST18/novelST ("fast") allele; st736 = patient 1179 slow-strain allele;
# st789 = patient 1044 slow-strain allele; shared = present in both patients.
#
# NOTE: st736 values corrected (18 of 21 shared positions) from an earlier
# stale, non-gap-aware readout -- see the qmd's Phase I "Correction" note for
# details. Re-derived via proper global BLOSUM62 alignment, matching
# pbp1b_mismatch_detail.tsv.
#
# NOTE 2: `ref1044` is normally identical to `ref` (ST18), since ST18 and
# novel-ST are colinear and agree everywhere except position 218, the ONE
# site where they themselves differ (ST18="R", novel-ST="K"). At that
# position the true patient-1044 private divergence is novel-ST (K) -> ST789
# (R), not a divergence in ST789 away from the shared "R" -- ST18, ST736 AND
# ST789 all carry "R" there. `ref1044` lets the down-side (patient 1044)
# comparison use novel-ST's own residue at that one exceptional position
# while every other position still uses the shared ST18/novel-ST reference.
positions <- tribble(
  ~pos, ~ref, ~ref1044, ~st736, ~st789, ~shared,
  41,  "M", "M", "L", "L", TRUE,
  68,  "A", "A", "E", "E", TRUE,
  177, "I", "I", "V", "V", TRUE,
  185, "Y", "Y", "H", "H", TRUE,
  189, "D", "D", "N", "D", FALSE,
  193, "A", "A", "T", "T", TRUE,
  218, "R", "K", "R", "R", FALSE,
  341, "D", "D", "E", "E", TRUE,
  366, "V", "V", "I", "I", TRUE,
  372, "N", "N", "T", "T", TRUE,
  446, "I", "I", "V", "V", TRUE,
  463, "E", "E", "K", "K", TRUE,
  604, "A", "A", "E", "E", TRUE,
  613, "A", "A", "V", "V", TRUE,
  623, "K", "K", "N", "N", TRUE,
  665, "K", "K", "Q", "Q", TRUE,
  685, "K", "K", "N", "N", TRUE,
  687, "D", "D", "E", "E", TRUE,
  696, "E", "E", "D", "D", TRUE,
  714, "P", "P", "A", "A", TRUE,
  771, "Q", "Q", "P", "P", TRUE,
  772, "A", "A", "E", "E", TRUE,
  778, "E", "E", "D", "D", TRUE
)

# Domain boundaries (HMM-validated; see hmmscan_pbp1b_domains.sh)
domains <- tribble(
  ~domain,            ~start, ~end,
  "Transglycosylase", 88,     273,
  "Transpeptidase",   394,    637
)

# ---------------------------------------------------------------------------
# Build up (patient 1179 / ST736) and down (patient 1044 / ST789) lollipop
# tables, only where the slow strain differs from the shared fast reference.
# ---------------------------------------------------------------------------
cat_up   <- "Patient 1179 (ST736)"
cat_down <- "Patient 1044 (ST789)"
cat_priv <- "Patient-private position"

up_df <- positions %>%
  filter(st736 != ref) %>%
  transmute(
    pos, y = 1,
    label = paste0(ref, pos, st736),
    private = !shared,
    category = ifelse(private, cat_priv, cat_up)
  )

down_df <- positions %>%
  filter(st789 != ref1044) %>%
  transmute(
    pos, y = -1,
    label = paste0(ref1044, pos, st789),
    private = !shared,
    category = ifelse(private, cat_priv, cat_down)
  )

stems <- bind_rows(
  up_df   %>% transmute(pos, yend = 1,  category),
  down_df %>% transmute(pos, yend = -1, category)
)

heads <- bind_rows(
  up_df   %>% transmute(pos, y = 1,  category),
  down_df %>% transmute(pos, y = -1, category)
)

labels <- bind_rows(up_df, down_df)

category_colours <- c(
  "Patient 1179 (ST736)"      = "#1A5276",
  "Patient 1044 (ST789)"      = "#B03A2E",
  "Patient-private position"  = "grey50"
)

custom_theme <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y  = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "top",
    text = element_text(colour = "black"),
    axis.text = element_text(colour = "black")
  )

p <- ggplot() +
  # Full-length backbone
  annotate("rect", xmin = 1, xmax = PROTEIN_LEN, ymin = -0.12, ymax = 0.12,
            fill = "grey85", colour = "grey40", linewidth = 0.3) +
  # Domain shading
  geom_rect(data = domains,
            aes(xmin = start, xmax = end, ymin = -0.12, ymax = 0.12, fill = domain),
            colour = "grey30", linewidth = 0.3) +
  scale_fill_manual(
    name = NULL,
    values = c("Transglycosylase" = "#AED6F1", "Transpeptidase" = "#F5CBA7")
  ) +
  # Lollipop stems
  geom_segment(data = stems, aes(x = pos, xend = pos, y = 0, yend = yend,
                                  colour = category),
               linewidth = 0.5, show.legend = FALSE) +
  # Lollipop heads
  geom_point(data = heads, aes(x = pos, y = y, colour = category),
             size = 3.2) +
  scale_colour_manual(
    name = NULL,
    values = category_colours,
    breaks = c(cat_up, cat_down, cat_priv)
  ) +
  # Labels with repel + curved pointer segments. Anchored at the TRUE
  # lollipop-head position (y = +-1, same as `heads`) so the leader always
  # connects back to the actual dot. Curved segments (segment.curvature)
  # keep the leader lines visually distinct from the dead-straight, coloured
  # lollipop stems, and each side is repelled independently (direction =
  # "both", constrained to its own half via ylim/xlim) so labels fan out
  # instead of overlapping each other's leader lines.
  geom_text_repel(
    data = up_df, aes(x = pos, y = y, label = label),
    nudge_y = 0.9, ylim = c(1, 3.4), xlim = c(0, PROTEIN_LEN),
    size = 3, colour = "black", segment.color = "grey40", segment.size = 0.3,
    segment.curvature = -0.3, segment.angle = 20, segment.ncp = 3,
    min.segment.length = 0, max.overlaps = Inf,
    direction = "both", box.padding = 0.45, point.padding = 0.3,
    force = 6, force_pull = 0.5, max.iter = 50000, max.time = 3,
    seed = 1
  ) +
  geom_text_repel(
    data = down_df, aes(x = pos, y = y, label = label),
    nudge_y = -0.9, ylim = c(-3.4, -1), xlim = c(0, PROTEIN_LEN),
    size = 3, colour = "black", segment.color = "grey40", segment.size = 0.3,
    segment.curvature = 0.3, segment.angle = 20, segment.ncp = 3,
    min.segment.length = 0, max.overlaps = Inf,
    direction = "both", box.padding = 0.45, point.padding = 0.3,
    force = 6, force_pull = 0.5, max.iter = 50000, max.time = 3,
    seed = 1
  ) +
  annotate("text", x = -15, y = 1, label = "Patient 1179\n(ST736)", size = 3.2,
           colour = "#1A5276", hjust = 1, fontface = "bold") +
  annotate("text", x = -15, y = -1, label = "Patient 1044\n(ST789)", size = 3.2,
           colour = "#B03A2E", hjust = 1, fontface = "bold") +
  coord_cartesian(xlim = c(1, PROTEIN_LEN), ylim = c(-3.4, 3.4), clip = "off") +
  scale_x_continuous(name = "pbp1B residue position (1179C_ST18 / novelST numbering)",
                      breaks = seq(0, 800, 100), expand = expansion(mult = c(0.12, 0.03))) +
  custom_theme +
  guides(fill = guide_legend(order = 1), colour = guide_legend(order = 2))

dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave("document/plots/pbp1b_lollipop.pdf", p, width = 12, height = 7.5)
ggsave("document/plots/pbp1b_lollipop.png", p, width = 12, height = 7.5, dpi = 300)
message("[OK] pbp1b_lollipop")
