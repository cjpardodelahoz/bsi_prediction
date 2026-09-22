#!/usr/bin/env Rscript
# Taxonomic partition of the community CAZyme pool, and the decisive test:
# is non-Bacteroides CAZyme capacity protective ON ITS OWN, or does the
# protective signal only appear after adjusting for Bacteroides?

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

OUTDIR <- "analyses/picrust_custom_traits/fig1e_functional"
REF    <- "analyses/picrust_custom_traits/reference"
F1E    <- file.path(REF, "figure1E_minimal/data")

contrib <- as.data.table(readRDS(file.path(OUTDIR, "cwm_contributions_by_taxon.rds")))
contrib[, genus  := tolower(sub("^[a-z]__", "", trimws(Genus)))]
contrib[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
contrib[, is_bact := !is.na(genus) & genus == "bacteroides"]

# ---------------------------------------------------------------------------
# 1. Who actually contributes the community CAZyme pool?
# ---------------------------------------------------------------------------
per_sample <- contrib[, .(numerator = sum(contribution), weight = sum(weight)), by = SampleID]
per_sample[, cwm := numerator / weight]

bshare <- contrib[, .(bact_num = sum(contribution[is_bact])), by = SampleID]
per_sample <- merge(per_sample, bshare, by = "SampleID", all.x = TRUE)
per_sample[, bact_share := fifelse(numerator > 0, bact_num / numerator, NA_real_)]

cat("=== Bacteroides share of the community CAZyme pool (per stool) ===\n")
print(summary(per_sample$bact_share))
cat(sprintf("mean share = %.3f\n", mean(per_sample$bact_share, na.rm = TRUE)))
cat(sprintf("stools where Bacteroides supplies >50%% of the pool: %.1f%%\n",
            100 * mean(per_sample$bact_share > 0.5, na.rm = TRUE)))
cat(sprintf("stools where Bacteroides supplies <10%% of the pool: %.1f%%\n",
            100 * mean(per_sample$bact_share < 0.1, na.rm = TRUE)))

cat("\n=== Top genera by share of the total CAZyme pool (summed over stools) ===\n")
top <- contrib[, .(total = sum(contribution)), by = genus][order(-total)]
top[, pct := round(100 * total / sum(total), 2)]
print(head(top, 20))

cat("\n=== Top phyla ===\n")
topp <- contrib[, .(total = sum(contribution)), by = phylum][order(-total)]
topp[, pct := round(100 * total / sum(total), 2)]
print(head(topp, 8))

# ---------------------------------------------------------------------------
# 2. Bacteroides-excluded feature
# ---------------------------------------------------------------------------
nb <- contrib[is_bact == FALSE, .(num_nb = sum(contribution), w_nb = sum(weight)), by = SampleID]
nb[, cwm_nobact := fifelse(w_nb > 0, num_nb / w_nb, NA_real_)]
samples <- merge(per_sample[, .(SampleID, cwm, bact_share)],
                 nb[, .(SampleID, cwm_nobact)], by = "SampleID", all.x = TRUE)

# benchmark Bacteroides feature, recomputed exactly as in the frozen script
counts   <- fread(file.path(F1E, "asv_counts.csv"), colClasses = c(SampleID = "character", ASV = "character"))
taxonomy <- fread(file.path(F1E, "taxonomy.csv"),  colClasses = c(ASV = "character"))
x <- merge(counts[Count > 0], taxonomy, by = "ASV", all = FALSE, sort = FALSE)
x[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
x[, genus  := tolower(sub("^[a-z]__", "", trimws(Genus)))]
x[, is_pseudo := grepl("proteobacteria|pseudomonadota", phylum)]
x[, is_bacteroides := !is.na(genus) & genus == "bacteroides"]
sb <- x[, .(bacteroides_reads = sum(Count[is_bacteroides]),
            residual_reads    = sum(Count) - sum(Count[is_pseudo])), by = SampleID]
sb[, residual_bacteroides := fifelse(residual_reads > 0, bacteroides_reads / residual_reads, 0)]
sb[, log_residual_bacteroides := log10(residual_bacteroides + 1e-6)]
samples <- merge(samples, sb[, .(SampleID, log_residual_bacteroides)], by = "SampleID", all.x = TRUE)

# ---------------------------------------------------------------------------
# 3. Frozen design: cumulative max per history, then clogit
# ---------------------------------------------------------------------------
matched    <- fread(file.path(F1E, "matched_sets.csv"),
                    colClasses = c(PatientID = "character", EpisodeID = "character"))
membership <- fread(file.path(F1E, "history_samples.csv"),
                    colClasses = c(SampleID = "character", EpisodeID = "character"))

hv <- merge(membership, samples, by = "SampleID", all.x = TRUE,
            allow.cartesian = TRUE, sort = FALSE)
cat(sprintf("\nstools with an undefined non-Bacteroides CWM (assessable community is entirely Bacteroides): %d\n",
            sum(is.na(samples$cwm_nobact))))

histories <- hv[, .(
  bacteroides = max(log_residual_bacteroides),
  cwm         = max(cwm),
  cwm_nobact  = suppressWarnings(max(cwm_nobact, na.rm = TRUE)),
  bact_share  = max(bact_share, na.rm = TRUE),
  observed_samples = uniqueN(SampleID)
), by = history_id]
histories[!is.finite(cwm_nobact), cwm_nobact := NA_real_]
cat(sprintf("histories with an undefined non-Bacteroides CWM: %d / %d\n",
            sum(is.na(histories$cwm_nobact)), nrow(histories)))

md <- merge(matched, histories, by = "history_id", all.x = TRUE, sort = FALSE)
stopifnot(nrow(md) == nrow(matched))
md <- md[is.finite(cwm_nobact)]
cat(sprintf("model rows retained for the partition test: %d / %d\n", nrow(md), nrow(matched)))
md[, cwm_log10        := log10(cwm + 1e-6)]
md[, cwm_nobact_log10 := log10(cwm_nobact + 1e-6)]

fit_one <- function(feature, data, label, extra = NULL) {
  rhs <- paste(c(feature, extra, "n_samples_interval", "strata(set_id)"), collapse = " + ")
  fit <- clogit(as.formula(paste("outcome ~", rhs)), data = data,
                method = "efron", control = coxph.control(iter.max = 50))
  b <- coef(fit)[feature]; s <- sqrt(vcov(fit)[feature, feature]); sdv <- sd(data[[feature]])
  data.table(model = label,
             OR_SD = exp(b * sdv),
             lo    = exp((b - 1.96 * s) * sdv),
             hi    = exp((b + 1.96 * s) * sdv),
             P     = 2 * pnorm(-abs(b / s)))
}

cat("\n=== THE DECISIVE TEST ===\n")
# matched sets that lost their case or all controls can no longer contribute
sets_ok <- md[, .(cases = sum(outcome == 1), controls = sum(outcome == 0)), by = set_id][
  cases == 1 & controls >= 1, set_id]
md <- md[set_id %in% sets_ok]
cat(sprintf("usable matched sets: %d | model rows: %d\n", uniqueN(md$set_id), nrow(md)))

res <- rbindlist(list(
  fit_one("bacteroides",      md, "Bacteroides alone (benchmark)"),
  fit_one("cwm_log10",        md, "CWM all taxa, alone"),
  fit_one("cwm_nobact_log10", md, "CWM excl. Bacteroides, ALONE"),
  fit_one("cwm_log10",        md, "CWM all taxa, adj. Bacteroides",          extra = "bacteroides"),
  fit_one("cwm_nobact_log10", md, "CWM excl. Bacteroides, adj. Bacteroides", extra = "bacteroides")
))
print(res, digits = 4)

cat("\n=== correlations among history-level features ===\n")
print(round(cor(md[, .(bacteroides, cwm_log10, cwm_nobact_log10, bact_share)]), 3))

fwrite(res, file.path(OUTDIR, "fig1e_partition_results.csv"))
fwrite(top, file.path(OUTDIR, "cazyme_pool_by_genus.csv"))
cat(sprintf("\nWrote %s\n", file.path(OUTDIR, "fig1e_partition_results.csv")))
