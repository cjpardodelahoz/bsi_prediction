#!/usr/bin/env Rscript
# Sample-level correlation of PICRUSt2 whole-community CWM features with the
# per-sample metagenome features (TPM sums and raw aligned read counts) from
# metagenome_sample_features.sh, with scatter plots.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

REF <- "analyses/picrust_custom_traits/reference"
F1E <- file.path(REF, "figure1E_minimal/data")
PRED_SECRETED <- "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
PRED_ALL <- "analyses/picrust_custom_traits/liao_rerun_all_digestive/cazy_custom_predicted_all_digestive.tsv.gz"
MARK <- file.path(REF, "predictions/marker_predicted_and_nsti.tsv.gz")
DBCAN <- file.path(REF, "mappings/reference/dbcan_fam-substrate-mapping-08012023.tsv")
XWALK <- "misc_files/picrust_custom_traits/dbcan_substrate_to_glycan_module.csv"
OUTDIR <- "analyses/picrust_custom_traits/metagenome_validation"
META <- file.path(OUTDIR, "metagenome_sample_features.tsv")
NSTI_MAX <- 2

required <- c(file.path(F1E, "asv_counts.csv"), PRED_SECRETED, PRED_ALL, MARK, DBCAN, XWALK, META)
missing <- required[!file.exists(required)]
if (length(missing)) stop("Missing required input(s): ", paste(missing, collapse = ", "))

split_substrates <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("\\s*,\\s*", ";", x)
  x <- gsub("\\s+and\\s+", ";", x)
  tokens <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  tokens[nzchar(tokens)]
}

normalize_weights <- function(dt, by_cols) {
  dt[, raw_weight := fifelse(is.na(weight), 0, weight)]
  dt <- dt[raw_weight > 0]
  dt[, weight_norm := raw_weight / sum(raw_weight), by = by_cols]
  dt[]
}

# Same resolved Family_EC -> substrate weighting as the Fig 1E substrate scripts.
make_substrate_colmap <- function(pred_cols) {
  xwalk <- fread(XWALK)
  xwalk[, dbcan_substrate := tolower(trimws(dbcan_substrate))]
  xwalk <- xwalk[include_in_primary_score == 1 & weight > 0]
  dbcan <- fread(DBCAN)
  cols <- data.table(col = pred_cols)
  cols[, family := sub("_.*$", "", col)]
  cols[, ec := sub("^[^_]*_", "", col)]
  cols <- cols[ec != "unresolved"]
  db_sub <- dbcan[, .(family = trimws(Family), ec = trimws(EC_Number),
                      substrate_raw = Substrate_high_level)]
  db_sub <- db_sub[!is.na(substrate_raw) & nzchar(trimws(substrate_raw))]
  db_sub <- db_sub[, .(dbcan_substrate = unique(split_substrates(substrate_raw))),
                   by = .(family, ec)]
  db_sub <- merge(db_sub, xwalk[, .(dbcan_substrate, weight)],
                  by = "dbcan_substrate", allow.cartesian = TRUE)
  mapped <- merge(cols, db_sub, by = c("family", "ec"), allow.cartesian = TRUE)
  mapped <- normalize_weights(mapped[, .(col, family, ec, dbcan_substrate, weight)], "col")
  colmap <- mapped[, .(weight = sum(weight_norm)), by = .(col, dbcan_substrate)]
  normalize_weights(colmap, "col")
}

# --- Step 1: PICRUSt2 per-ASV features ---
counts <- fread(file.path(F1E, "asv_counts.csv"),
                colClasses = c(SampleID = "character", ASV = "character"))
secreted <- fread(PRED_SECRETED)
all_digestive <- fread(PRED_ALL)
marker <- fread(MARK)
setnames(marker, c("sequence", "16S_rRNA_Count", "metadata_NSTI"),
         c("ASV", "copy16S", "NSTI"), skip_absent = TRUE)
marker <- marker[, .(ASV = as.character(ASV), copy16S, NSTI)]

trait_columns <- setdiff(names(secreted), "sequence")
stopifnot(setequal(trait_columns, setdiff(names(all_digestive), "sequence")))
substrate_colmap <- make_substrate_colmap(trait_columns)

asv_features <- secreted[, .(ASV = as.character(sequence), picrust_secreted = rowSums(.SD)),
                         .SDcols = trait_columns]
for (substrate in c("host glycan", "pectin")) {
  m <- substrate_colmap[dbcan_substrate == substrate]
  stopifnot(nrow(m) > 0)
  mat <- as.matrix(secreted[, m$col, with = FALSE])
  storage.mode(mat) <- "numeric"
  asv_features[[paste0("picrust_", sub(" ", "_", substrate))]] <- as.numeric(mat %*% m$weight_norm)
}
asv_features <- merge(asv_features,
                      all_digestive[, .(ASV = as.character(sequence), picrust_digestive = rowSums(.SD)),
                                    .SDcols = trait_columns],
                      by = "ASV")
asv_features <- merge(asv_features, marker, by = "ASV", all.x = TRUE)

# --- Step 2: PICRUSt2 per-sample CWM over all assessable ASVs ---
x <- merge(counts[Count > 0], asv_features, by = "ASV")
x <- x[!is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]
x[, w := Count / copy16S]
picrust_cols <- c("picrust_digestive", "picrust_secreted", "picrust_host_glycan", "picrust_pectin")
picrust <- x[, lapply(.SD, function(v) sum(w * v) / sum(w)), by = SampleID, .SDcols = picrust_cols]

# Inventory analog of a metagenomic gene count: predicted copies summed over detected ASVs, unweighted by abundance.
sum_cols <- sub("^picrust_", "picrust_sum_", picrust_cols)
sum01_cols <- sub("^picrust_", "picrust_sum01_", picrust_cols)
x <- merge(x, counts[, .(total_reads = sum(Count)), by = SampleID], by = "SampleID")
x[, rel := Count / total_reads]
picrust_sum <- x[, setNames(lapply(.SD, sum), sum_cols), by = SampleID, .SDcols = picrust_cols]
picrust_sum01 <- x[rel >= 0.001, setNames(lapply(.SD, sum), sum01_cols), by = SampleID, .SDcols = picrust_cols]
picrust <- Reduce(function(a, b) merge(a, b, by = "SampleID", all.x = TRUE),
                  list(picrust, picrust_sum, picrust_sum01))
for (col in sum01_cols) picrust[is.na(get(col)), (col) := 0]

# --- Step 3: Pair by SampleID ---
meta <- fread(META, colClasses = c(SampleID = "character"))
paired <- merge(picrust, meta, by = "SampleID")
cat(sprintf("PICRUSt samples: %d | metagenome samples: %d | paired: %d\n",
            nrow(picrust), nrow(meta), nrow(paired)))

feature_map <- data.table(
  feature = c("Total digestive CAZymes", "Total digestive secreted CAZymes",
              "Secreted CAZymes targeting host glycan", "Secreted CAZymes targeting pectin"),
  picrust = picrust_cols,
  tpm = c("metagenome_digestive_tpm", "metagenome_secreted_tpm",
          "metagenome_host_glycan_tpm", "metagenome_pectin_tpm"),
  reads = c("metagenome_digestive_reads", "metagenome_secreted_reads",
            "metagenome_host_glycan_reads", "metagenome_pectin_reads"),
  counts = c("n_digestive_genes", "n_secreted_genes", "n_host_glycan_genes", "n_pectin_genes")
)
feature_map[, perk := paste0(counts, "_per_kgene")]
feature_map[, `:=`(psum = sum_cols, psum01 = sum01_cols)]

# Zeros sit just below the smallest positive value on the log scale.
lg <- function(v) log10(v + min(v[v > 0], na.rm = TRUE) / 2)
paired[, log_depth := log10(total_aligned_reads)]
for (cnt in feature_map$counts) paired[, (paste0(cnt, "_per_kgene")) := get(cnt) / n_depth_genes * 1000]

# Rank correlation after removing the sequencing-depth trend from both variables.
partial_spearman <- function(a, b, depth) {
  ra <- resid(lm(rank(a) ~ depth))
  rb <- resid(lm(rank(b) ~ depth))
  cor(ra, rb)
}

cor_one <- function(feature, picrust_col, meta_col, measure, picrust_measure = "CWM", offset = NULL) {
  xv <- paired[[picrust_col]]
  yv <- paired[[meta_col]]
  ok <- is.finite(xv) & is.finite(yv)
  xv <- xv[ok]; yv <- yv[ok]; depth <- paired$log_depth[ok]
  tf <- if (is.null(offset)) lg else function(v) log10(v + offset)
  pe <- cor.test(tf(xv), tf(yv), method = "pearson")
  sp <- cor.test(xv, yv, method = "spearman", exact = FALSE)
  data.table(feature = feature, measure = measure, picrust_measure = picrust_measure, n_samples = length(xv),
             pearson_r_log = unname(pe$estimate),
             pearson_ci_low = pe$conf.int[1], pearson_ci_high = pe$conf.int[2],
             spearman_rho = unname(sp$estimate), spearman_p = sp$p.value,
             spearman_rho_depth_adjusted = partial_spearman(xv, yv, depth),
             spearman_metagenome_vs_depth = cor(yv, depth, method = "spearman"),
             pct_metagenome_zero = 100 * mean(yv == 0))
}

results <- rbindlist(lapply(seq_len(nrow(feature_map)), function(i) {
  rbind(cor_one(feature_map$feature[i], feature_map$picrust[i], feature_map$tpm[i], "TPM"),
        cor_one(feature_map$feature[i], feature_map$picrust[i], feature_map$reads[i], "raw reads"),
        cor_one(feature_map$feature[i], feature_map$picrust[i], feature_map$counts[i], "gene count"),
        cor_one(feature_map$feature[i], feature_map$picrust[i], feature_map$perk[i], "genes per 1,000 genes"),
        cor_one(feature_map$feature[i], feature_map$psum[i], feature_map$counts[i], "gene count", "summed copies", offset = 0.5),
        cor_one(feature_map$feature[i], feature_map$psum01[i], feature_map$counts[i], "gene count", "summed copies, ASVs >= 0.1%", offset = 0.5))
}))
print(results, digits = 3)

primary <- results[measure == "gene count" & picrust_measure == "summed copies, ASVs >= 0.1%",
                   .(feature, n_samples, spearman_rho, p_value = spearman_p)]
primary[, p_holm := p.adjust(p_value, method = "holm")]
dir.create("document/tables", showWarnings = FALSE, recursive = TRUE)
fwrite(primary, "document/tables/picrust_custom_traits_metagenome_validation_spearman.csv")

# --- Step 4: Scatter plots ---
make_scatter <- function(col_name, measure_label, meta_lab, stem, p_key = "picrust", p_label = "CWM",
                         picrust_lab = "PICRUSt2 sample CWM (log10)", offset = NULL) {
  tf <- if (is.null(offset)) lg else function(v) log10(v + offset)
  d <- rbindlist(lapply(seq_len(nrow(feature_map)), function(i) {
    data.table(SampleID = paired$SampleID, feature = feature_map$feature[i],
               picrust = tf(paired[[feature_map[[p_key]][i]]]),
               metagenome = tf(paired[[feature_map[[col_name]][i]]]))
  }))
  d[, feature := factor(feature, levels = feature_map$feature)]
  lims <- d[, .(lo = min(picrust, metagenome), hi = max(picrust, metagenome)), by = feature]
  corners <- rbind(lims[, .(feature, metagenome = lo, picrust = lo)],
                   lims[, .(feature, metagenome = hi, picrust = hi)])
  ann <- results[measure == measure_label & picrust_measure == p_label,
                 .(feature = factor(feature, levels = feature_map$feature),
                   label = sprintf("Spearman rho = %.2f\nn = %d", spearman_rho, n_samples))]
  p <- ggplot(d, aes(metagenome, picrust)) +
    geom_point(alpha = 0.35, size = 0.8, color = "#2F6B7C") +
    geom_smooth(method = "lm", formula = y ~ x, color = "#C25B3C", linewidth = 0.6) +
    geom_text(data = ann, aes(label = label), x = -Inf, y = Inf, hjust = -0.1, vjust = 1.2,
              size = 3, inherit.aes = FALSE) +
    geom_blank(data = corners, inherit.aes = TRUE) +
    facet_wrap(~feature, scales = "free", ncol = 2) +
    labs(x = meta_lab, y = picrust_lab) +
    theme_bw(base_size = 10) +
    theme(aspect.ratio = 1)
  ggsave(file.path(OUTDIR, paste0(stem, ".pdf")), p, width = 8, height = 7.5)
  ggsave(file.path(OUTDIR, paste0(stem, ".png")), p, width = 8, height = 7.5, dpi = 200)
  invisible(p)
}
make_scatter("tpm", "TPM", "Metagenome TPM sum (log10)", "picrust_metagenome_scatter_tpm")
make_scatter("reads", "raw reads", "Metagenome aligned read count (log10)", "picrust_metagenome_scatter_raw_reads")
make_scatter("counts", "gene count", "Metagenome gene copies (log10)", "picrust_metagenome_scatter_gene_count")
make_scatter("perk", "genes per 1,000 genes", "Gene copies per 1,000 assembled genes (log10)", "picrust_metagenome_scatter_gene_count_per_kgene")
make_scatter("counts", "gene count", "Metagenome gene copies, log10(copies + 0.5)", "picrust_metagenome_scatter_gene_count_vs_summed_copies",
             "psum", "summed copies", "PICRUSt2 predicted copies summed over detected ASVs, log10(copies + 0.5)", offset = 0.5)
p_01pct <- make_scatter("counts", "gene count", "Metagenome gene copies, log10(copies + 0.5)", "picrust_metagenome_scatter_gene_count_vs_summed_copies_01pct",
                        "psum01", "summed copies, ASVs >= 0.1%", "PICRUSt2 predicted copies summed over ASVs >= 0.1%, log10(copies + 0.5)",
                        offset = 0.5)
dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave("document/plots/picrust_custom_traits_metagenome_validation_scatter.pdf", p_01pct, width = 8, height = 7.5)
ggsave("document/plots/picrust_custom_traits_metagenome_validation_scatter.png", p_01pct, width = 8, height = 7.5, dpi = 200)

# --- Step 5: Abundance-threshold sweep of the summed-copy inventory ---
thresholds <- c(0, 0.001, 0.0025, 0.005, 0.01, 0.02, 0.05, 0.10)
sweep <- rbindlist(lapply(thresholds, function(th) {
  kept <- x[rel >= th]
  s <- kept[, setNames(lapply(.SD, sum), picrust_cols), by = SampleID, .SDcols = picrust_cols]
  n_asv <- kept[, .(n_asv = .N), by = SampleID]
  d <- merge(paired[, c("SampleID", feature_map$counts), with = FALSE], s, by = "SampleID", all.x = TRUE)
  d <- merge(d, n_asv, by = "SampleID", all.x = TRUE)
  for (col in c(picrust_cols, "n_asv")) d[is.na(get(col)), (col) := 0]
  rbindlist(lapply(seq_len(nrow(feature_map)), function(i) {
    data.table(threshold = th, feature = feature_map$feature[i], n_samples = nrow(d),
               spearman_rho = cor(d[[feature_map$picrust[i]]], d[[feature_map$counts[i]]], method = "spearman"),
               median_asvs_retained = median(d$n_asv),
               pct_samples_zero_picrust = 100 * mean(d[[feature_map$picrust[i]]] == 0))
  }))
}))
print(dcast(sweep, threshold ~ feature, value.var = "spearman_rho"), digits = 3)
sweep[, threshold_label := factor(ifelse(threshold == 0, "all", paste0(threshold * 100, "%")),
                                  levels = ifelse(thresholds == 0, "all", paste0(thresholds * 100, "%")))]
sweep[, feature := factor(feature, levels = feature_map$feature)]
sweep_plot <- ggplot(sweep, aes(threshold_label, spearman_rho, color = feature, group = feature)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2) +
  labs(x = "Minimum 16S relative abundance of ASVs included in the PICRUSt sum",
       y = "Spearman rho vs metagenomic gene count", color = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.direction = "vertical")
ggsave(file.path(OUTDIR, "picrust_summed_copies_threshold_sweep.pdf"), sweep_plot, width = 5.5, height = 5)
ggsave(file.path(OUTDIR, "picrust_summed_copies_threshold_sweep.png"), sweep_plot, width = 5.5, height = 5, dpi = 200)
fwrite(sweep[, !"threshold_label"], file.path(OUTDIR, "picrust_summed_copies_threshold_sweep.csv"))

depth_plot <- ggplot(paired, aes(log_depth, lg(metagenome_digestive_reads))) +
  geom_point(alpha = 0.35, size = 0.8, color = "#2F6B7C") +
  labs(x = "Total aligned reads (log10)", y = "Digestive CAZyme reads (log10)") +
  theme_bw(base_size = 10)
ggsave(file.path(OUTDIR, "metagenome_reads_vs_depth.png"), depth_plot, width = 4, height = 4, dpi = 200)

fwrite(paired, file.path(OUTDIR, "picrust_metagenome_sample_paired_values.csv"))
fwrite(results, file.path(OUTDIR, "picrust_metagenome_sample_correlations.csv"))
