#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

OUTDIR <- "analyses/picrust_custom_traits/fig1e_functional"
REF <- "analyses/picrust_custom_traits/reference"
F1E <- file.path(REF, "figure1E_minimal/data")

contrib <- as.data.table(readRDS(file.path(OUTDIR, "cwm_contributions_by_taxon.rds")))
contrib[, genus := tolower(sub("^[a-z]__", "", trimws(Genus)))]
contrib[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
contrib[, is_bact := !is.na(genus) & genus == "bacteroides"]

per_sample <- contrib[, .(numerator = sum(contribution), weight = sum(weight)), by = SampleID]
per_sample[, cwm := numerator / weight]
nb <- contrib[is_bact == FALSE, .(num_nb = sum(contribution), w_nb = sum(weight)), by = SampleID]
nb[, cwm_nobact := fifelse(w_nb > 0, num_nb / w_nb, NA_real_)]
samples <- merge(per_sample[, .(SampleID, cwm)], nb[, .(SampleID, cwm_nobact)], by = "SampleID", all.x = TRUE)

counts <- fread(file.path(F1E, "asv_counts.csv"), colClasses = c(SampleID = "character", ASV = "character"))
taxonomy <- fread(file.path(F1E, "taxonomy.csv"), colClasses = c(ASV = "character"))
x <- merge(counts[Count > 0], taxonomy, by = "ASV", all = FALSE, sort = FALSE)
x[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
x[, genus := tolower(sub("^[a-z]__", "", trimws(Genus)))]
x[, is_pseudo := grepl("proteobacteria|pseudomonadota", phylum)]
relative_abundance <- x[, .(
  bacteroides_reads = sum(Count[!is.na(genus) & genus == "bacteroides"]),
  akkermansia_reads = sum(Count[!is.na(genus) & genus == "akkermansia"]),
  residual_reads = sum(Count) - sum(Count[is_pseudo])
), by = SampleID]
relative_abundance[, `:=`(
  bacteroides = log10(fifelse(residual_reads > 0, bacteroides_reads / residual_reads, 0) + 1e-6),
  akkermansia = log10(fifelse(residual_reads > 0, akkermansia_reads / residual_reads, 0) + 1e-6)
)]
samples <- merge(samples, relative_abundance[, .(SampleID, bacteroides, akkermansia)], by = "SampleID", all.x = TRUE)

matched <- fread(file.path(F1E, "matched_sets.csv"), colClasses = c(PatientID = "character", EpisodeID = "character"))
membership <- fread(file.path(F1E, "history_samples.csv"), colClasses = c(SampleID = "character", EpisodeID = "character"))
hv <- merge(membership, samples, by = "SampleID", all.x = TRUE, allow.cartesian = TRUE, sort = FALSE)
histories <- hv[, .(
  bacteroides = max(bacteroides),
  akkermansia = max(akkermansia),
  cwm = max(cwm),
  cwm_nobact = suppressWarnings(max(cwm_nobact, na.rm = TRUE)),
  observed_samples = uniqueN(SampleID)
), by = history_id]
histories[!is.finite(cwm_nobact), cwm_nobact := NA_real_]
md <- merge(matched, histories, by = "history_id", all.x = TRUE, sort = FALSE)
stopifnot(nrow(md) == nrow(matched))
md <- md[is.finite(cwm_nobact)]
sets_ok <- md[, .(cases = sum(outcome == 1), controls = sum(outcome == 0)), by = set_id][cases == 1 & controls >= 1, set_id]
md <- md[set_id %in% sets_ok]

fit_one <- function(feature, label) {
  fit <- clogit(as.formula(paste("outcome ~", feature, "+ n_samples_interval + strata(set_id)")),
                data = md, method = "efron", control = coxph.control(iter.max = 50))
  beta <- unname(coef(fit)[feature])
  se <- sqrt(vcov(fit)[feature, feature])
  sdv <- sd(md[[feature]])
  data.table(
    model = label,
    feature = feature,
    OR_SD = exp(beta * sdv),
    lo = exp((beta - 1.96 * se) * sdv),
    hi = exp((beta + 1.96 * se) * sdv),
    P = 2 * pnorm(-abs(beta / se)),
    N = nrow(md),
    sets = uniqueN(md$set_id)
  )
}

results <- rbindlist(list(
  fit_one("bacteroides", "Bacteroides relative abundance (Figure 1E benchmark)"),
  fit_one("akkermansia", "Akkermansia relative abundance")
))
print(results, digits = 6)
stopifnot(abs(results[feature == "bacteroides", OR_SD] - 1.353) < 0.01)

fwrite(results, file.path(OUTDIR, "fig1e_bacteroides_akkermansia_association_results.csv"))
cat(sprintf("Usable matched sets: %d | model rows: %d\n", uniqueN(md$set_id), nrow(md)))
cat(sprintf("Wrote %s\n", file.path(OUTDIR, "fig1e_bacteroides_akkermansia_association_results.csv")))
