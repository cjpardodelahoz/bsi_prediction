## IS element copy number comparison: ST736 vs other E. faecium STs
## Input:  analyses/enterococcus_diversity_III/isescan_comparison/is_copies_per_genome.csv
## Output: document/plots/efaecium_is_elements.{pdf,png}

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scales)
library(here)

set.seed(42)

# ── Load data ────────────────────────────────────────────────────────────────
dat <- read.csv(here("analyses/enterococcus_diversity_III/isescan_comparison/is_copies_per_genome.csv"),
                stringsAsFactors = FALSE) |>
  rename(accession = accession, st = st, family = is_family, n = n_insertions)

# All unique genomes × families
genomes <- dat |> distinct(accession, st)
cat("Genomes per ST:\n")
print(genomes |> count(st) |> arrange(desc(n)))

# Fill zeros for families not detected in a genome
all_families <- sort(unique(dat$family))
dat_wide <- genomes |>
  crossing(family = all_families) |>
  left_join(dat, by = c("accession", "st", "family")) |>
  replace_na(list(n = 0))

# ── ST labels ────────────────────────────────────────────────────────────────
st_labels <- c(
  "736"  = "ST736\n(n=52)",
  "80"   = "ST80\n(n=357)",
  "78"   = "ST78\n(n=115)",
  "17"   = "ST17\n(n=89)",
  "18"   = "ST18\n(n=71)",
  "117"  = "ST117\n(n=79)",
  "412"  = "ST412\n(n=35)",
  "203"  = "ST203\n(n=36)"
)

# Recount after adding our genome
genome_counts <- dat_wide |> distinct(accession, st) |> count(st)
st_labels_actual <- setNames(
  paste0("ST", genome_counts$st, "\n(n=", genome_counts$n, ")"),
  as.character(genome_counts$st)
)

dat_wide <- dat_wide |>
  mutate(st_label = factor(st_labels_actual[as.character(st)],
                           levels = st_labels_actual[c("736","80","78","17","18","117","412","203")]))

# ── Key IS families to compare ────────────────────────────────────────────────
# ISL3 (includes IS1216, IS204 group), IS30, IS256, IS3, IS110
key_fams <- c("ISL3", "IS30", "IS256", "IS3", "IS110", "IS1380", "IS66")

fam_labels <- c(
  ISL3   = "ISL3\n(IS1216/IS204 group)",
  IS30   = "IS30",
  IS256  = "IS256",
  IS3    = "IS3/IS911",
  IS110  = "IS110/IS116/IS902",
  IS1380 = "IS1380",
  IS66   = "IS66"
)

dat_key <- dat_wide |>
  filter(family %in% key_fams) |>
  mutate(family_label = factor(fam_labels[family], levels = fam_labels))

# Colour: ST736 highlighted
st_colors <- c(
  "736" = "#C0392B",   # red — our strain of interest
  "80"  = "#7F8C8D",
  "78"  = "#95A5A6",
  "17"  = "#BDC3C7",
  "18"  = "#A9CCE3",
  "117" = "#7FB3D3",
  "412" = "#5499C7",
  "203" = "#2E86C1"
)
point_colors <- st_colors[as.character(dat_key$st)]

# ── Plot A: boxplot per ST per IS family ─────────────────────────────────────
pA <- ggplot(dat_key, aes(x = st_label, y = n, fill = as.character(st))) +
  geom_boxplot(outlier.size = 0.8, outlier.alpha = 0.5, linewidth = 0.4) +
  facet_wrap(~family_label, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = st_colors, guide = "none") +
  labs(x = NULL, y = "IS insertion sites (ISEScan loci)",
       title = "IS element copy numbers by sequence type") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(size = 7, angle = 0, hjust = 0.5),
        strip.text = element_text(size = 8, face = "bold"),
        panel.grid.major.x = element_blank())

# ── Plot B: IS30 and ISL3 specifically, ST736 vs all others combined ─────────
dat_compare <- dat_wide |>
  filter(family %in% c("ISL3", "IS30")) |>
  mutate(group = ifelse(as.character(st) == "736", "ST736", "Other STs"),
         family_label = fam_labels[family])

# Wilcoxon test p-values
pvals <- dat_compare |>
  group_by(family_label) |>
  summarise(
    p = wilcox.test(n[group == "ST736"], n[group == "Other STs"])$p.value,
    y_pos = max(n) * 1.05,
    .groups = "drop"
  ) |>
  mutate(label = paste0("p=", signif(p, 2)))

pB <- ggplot(dat_compare, aes(x = group, y = n, fill = group)) +
  geom_boxplot(outlier.size = 0.8, outlier.alpha = 0.5, linewidth = 0.4, width = 0.5) +
  geom_text(data = pvals, aes(x = 1.5, y = y_pos, label = label),
            inherit.aes = FALSE, size = 2.8) +
  facet_wrap(~family_label, scales = "free_y") +
  scale_fill_manual(values = c("ST736" = "#C0392B", "Other STs" = "#95A5A6"),
                    guide = "none") +
  labs(x = NULL, y = "IS insertion sites",
       title = "IS30 and ISL3: ST736 vs all other STs") +
  theme_bw(base_size = 9) +
  theme(panel.grid.major.x = element_blank())

# ── Plot C: total IS burden per genome ────────────────────────────────────────
total_is <- dat_wide |>
  group_by(accession, st, st_label) |>
  summarise(total_is = sum(n), .groups = "drop")

pC <- ggplot(total_is, aes(x = st_label, y = total_is, fill = as.character(st))) +
  geom_boxplot(outlier.size = 0.8, outlier.alpha = 0.5, linewidth = 0.4) +
  scale_fill_manual(values = st_colors, guide = "none") +
  labs(x = NULL, y = "Total IS insertion sites",
       title = "Total IS element burden") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(size = 8),
        panel.grid.major.x = element_blank())

# ── Compose ───────────────────────────────────────────────────────────────────
layout <- "
AAAA
AAAA
BCCC
BCCC
"
p_final <- pA / (pB | pC) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(
    title = "Insertion sequence element content across E. faecium sequence types",
    subtitle = paste0(
      "Public NCBI genomes (n=",
      sum(genome_counts$n),
      "); ISEScan annotation; ST736 = patient 1179 dominant lineage"
    ),
    theme = theme(plot.title = element_text(size = 11, face = "bold"),
                  plot.subtitle = element_text(size = 8))
  )

# ── Save ─────────────────────────────────────────────────────────────────────
out_dir <- here("document/plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(file.path(out_dir, "efaecium_is_elements.pdf"), p_final,
       width = 13, height = 10)
ggsave(file.path(out_dir, "efaecium_is_elements.png"), p_final,
       width = 13, height = 10, dpi = 200)

cat("Saved:", file.path(out_dir, "efaecium_is_elements.{pdf,png}"), "\n")

# ── Summary statistics table ──────────────────────────────────────────────────
cat("\n=== Median IS copy numbers per family by ST ===\n")
dat_wide |>
  filter(family %in% key_fams) |>
  group_by(st, family) |>
  summarise(median = median(n), iqr = IQR(n), .groups = "drop") |>
  pivot_wider(names_from = family, values_from = c(median, iqr),
              names_glue = "{family}_{.value}") |>
  arrange(st) |>
  as.data.frame() |>
  print()

# ── Wilcoxon comparisons for all key families ─────────────────────────────────
cat("\n=== Wilcoxon tests: ST736 vs all others per IS family ===\n")
for (fam in key_fams) {
  st736_n <- dat_wide |> filter(family == fam, as.character(st) == "736") |> pull(n)
  other_n <- dat_wide |> filter(family == fam, as.character(st) != "736") |> pull(n)
  if (length(st736_n) < 3 || length(other_n) < 3) next
  wt <- wilcox.test(st736_n, other_n)
  cat(sprintf("%-12s  ST736 median=%4.1f  Others median=%4.1f  p=%.3e\n",
              fam, median(st736_n), median(other_n), wt$p.value))
}
