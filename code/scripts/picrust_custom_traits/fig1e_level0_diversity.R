#!/usr/bin/env Rscript
# LEVEL 0 TEST: is the protective non-Bacteroides CAZyme signal simply a proxy
# for community diversity? Adjust cwm_nobact for Shannon diversity of the
# residual community. No new assumptions, no new annotation.

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

OUTDIR <- "analyses/picrust_custom_traits/fig1e_functional"
REF    <- "analyses/picrust_custom_traits/reference"
F1E    <- file.path(REF, "figure1E_minimal/data")
PRED   <- "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
MARK   <- file.path(REF, "predictions/marker_predicted_and_nsti.tsv.gz")
NSTI_MAX <- 2

counts   <- fread(file.path(F1E, "asv_counts.csv"), colClasses = c(SampleID = "character", ASV = "character"))
taxonomy <- fread(file.path(F1E, "taxonomy.csv"),  colClasses = c(ASV = "character"))

pred <- fread(PRED)
pred[, cazy_total := rowSums(.SD), .SDcols = setdiff(names(pred), "sequence")]
traits <- pred[, .(ASV = as.character(sequence), cazy_total)]

marker <- fread(MARK)
setnames(marker, c("sequence", "16S_rRNA_Count", "metadata_NSTI"),
         c("ASV", "copy16S", "NSTI"), skip_absent = TRUE)
marker[, ASV := as.character(ASV)]

x <- merge(counts[Count > 0], taxonomy, by = "ASV", all = FALSE, sort = FALSE)
x[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
x[, genus  := tolower(sub("^[a-z]__", "", trimws(Genus)))]
x[, is_pseudo := grepl("proteobacteria|pseudomonadota", phylum)]
x[, is_bacteroides := !is.na(genus) & genus == "bacteroides"]

# benchmark feature
sb <- x[, .(bacteroides_reads = sum(Count[is_bacteroides]),
            residual_reads    = sum(Count) - sum(Count[is_pseudo])), by = SampleID]
sb[, residual_bacteroides := fifelse(residual_reads > 0, bacteroides_reads / residual_reads, 0)]
sb[, log_residual_bacteroides := log10(residual_bacteroides + 1e-6)]

# assessable residual community
resid <- x[is_pseudo == FALSE]
y <- merge(resid, traits, by = "ASV", all.x = TRUE, sort = FALSE)
y <- merge(y, marker[, .(ASV, copy16S, NSTI)], by = "ASV", all.x = TRUE, sort = FALSE)
y <- y[!is.na(cazy_total) & !is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]
y[, a := Count / copy16S]

# Shannon diversity of the residual community, on raw read proportions
# (conventional ecological definition) and on copy-corrected proportions.
shan <- y[, {
  p_raw <- Count / sum(Count)
  p_cc  <- a / sum(a)
  .(shannon_raw = -sum(p_raw * log(p_raw)),
    shannon_cc  = -sum(p_cc * log(p_cc)),
    richness    = .N)
}, by = SampleID]

cwm_all <- y[, .(cwm = sum(a * cazy_total) / sum(a)), by = SampleID]
cwm_nb  <- y[is_bacteroides == FALSE, .(cwm_nobact = sum(a * cazy_total) / sum(a)), by = SampleID]

samples <- Reduce(function(p, q) merge(p, q, by = "SampleID", all.x = TRUE),
                  list(sb[, .(SampleID, log_residual_bacteroides)], cwm_all, cwm_nb, shan))

matched    <- fread(file.path(F1E, "matched_sets.csv"),
                    colClasses = c(PatientID = "character", EpisodeID = "character"))
membership <- fread(file.path(F1E, "history_samples.csv"),
                    colClasses = c(SampleID = "character", EpisodeID = "character"))

hv <- merge(membership, samples, by = "SampleID", all.x = TRUE, allow.cartesian = TRUE, sort = FALSE)
histories <- hv[, .(
  bacteroides = max(log_residual_bacteroides),
  cwm         = max(cwm),
  cwm_nobact  = suppressWarnings(max(cwm_nobact, na.rm = TRUE)),
  shannon_raw = max(shannon_raw),
  shannon_cc  = max(shannon_cc),
  richness    = max(richness),
  observed_samples = uniqueN(SampleID)
), by = history_id]
histories[!is.finite(cwm_nobact), cwm_nobact := NA_real_]

md <- merge(matched, histories, by = "history_id", all.x = TRUE, sort = FALSE)
md <- md[is.finite(cwm_nobact)]
sets_ok <- md[, .(cases = sum(outcome == 1), controls = sum(outcome == 0)), by = set_id][
  cases == 1 & controls >= 1, set_id]
md <- md[set_id %in% sets_ok]
md[, cwm_log10        := log10(cwm + 1e-6)]
md[, cwm_nobact_log10 := log10(cwm_nobact + 1e-6)]

cat(sprintf("matched sets: %d | model rows: %d\n", uniqueN(md$set_id), nrow(md)))

cat("\n=== Correlation of the feature with diversity ===\n")
print(round(cor(md[, .(cwm_nobact_log10, cwm_log10, bacteroides, shannon_raw, shannon_cc, richness)]), 3))

fit_one <- function(feature, data, label, extra = NULL) {
  rhs <- paste(c(feature, extra, "n_samples_interval", "strata(set_id)"), collapse = " + ")
  fit <- clogit(as.formula(paste("outcome ~", rhs)), data = data,
                method = "efron", control = coxph.control(iter.max = 50))
  b <- coef(fit)[feature]; s <- sqrt(vcov(fit)[feature, feature]); sdv <- sd(data[[feature]])
  data.table(model = label, OR_SD = exp(b * sdv),
             lo = exp((b - 1.96 * s) * sdv), hi = exp((b + 1.96 * s) * sdv),
             P = 2 * pnorm(-abs(b / s)))
}

cat("\n=== LEVEL 0: does the CAZyme signal survive adjustment for Shannon diversity? ===\n")
res <- rbindlist(list(
  fit_one("shannon_raw",      md, "Shannon (residual community) ALONE"),
  fit_one("cwm_nobact_log10", md, "CWM excl. Bacteroides ALONE"),
  fit_one("cwm_nobact_log10", md, "CWM excl. Bacteroides + Shannon", extra = "shannon_raw"),
  fit_one("shannon_raw",      md, "Shannon + CWM excl. Bacteroides", extra = "cwm_nobact_log10"),
  fit_one("cwm_nobact_log10", md, "CWM excl. Bact + Shannon + Bacteroides",
          extra = c("shannon_raw", "bacteroides"))
))
print(res, digits = 4)

cat("\n(sensitivity: copy-corrected Shannon)\n")
print(rbindlist(list(
  fit_one("shannon_cc",       md, "Shannon-cc ALONE"),
  fit_one("cwm_nobact_log10", md, "CWM excl. Bacteroides + Shannon-cc", extra = "shannon_cc")
)), digits = 4)

fwrite(res, file.path(OUTDIR, "fig1e_level0_shannon.csv"))
cat(sprintf("\nWrote %s\n", file.path(OUTDIR, "fig1e_level0_shannon.csv")))
