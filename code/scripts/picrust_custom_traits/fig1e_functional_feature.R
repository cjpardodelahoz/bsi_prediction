#!/usr/bin/env Rscript
# Figure 1E with a functional feature: community-weighted mean (CWM) of
# PICRUSt2-predicted secreted digestive CAZymes over the assessable residual
# (non-Pseudomonadota) community, substituted into the frozen figure1E_minimal
# design. Only the per-stool quantity changes; the frozen histories, matched
# sets, cumulative-max summary and conditional-logistic model are preserved.
#
# Usage: Rscript fig1e_functional_feature.R

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

REF   <- "analyses/picrust_custom_traits/reference"
F1E   <- file.path(REF, "figure1E_minimal/data")
PRED  <- "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
MARK  <- file.path(REF, "predictions/marker_predicted_and_nsti.tsv.gz")
OUTDIR <- "analyses/picrust_custom_traits/fig1e_functional"
NSTI_MAX <- 2

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. Frozen design + original 16S inputs (identical to reproduce_bacteroides.R)
# ---------------------------------------------------------------------------
matched <- fread(file.path(F1E, "matched_sets.csv"),
                 colClasses = c(PatientID = "character", EpisodeID = "character"))
membership <- fread(file.path(F1E, "history_samples.csv"),
                    colClasses = c(SampleID = "character", EpisodeID = "character"))
counts <- fread(file.path(F1E, "asv_counts.csv"),
                colClasses = c(SampleID = "character", ASV = "character"))
taxonomy <- fread(file.path(F1E, "taxonomy.csv"), colClasses = c(ASV = "character"))

stopifnot(
  !anyDuplicated(matched[, .(set_id, EpisodeID)]),
  !anyDuplicated(membership[, .(history_id, SampleID)]),
  all(membership$DayRelInt >= membership$PrimaryPostStartDay),
  all(membership$DayRelInt >= -15 & membership$DayRelInt <= 30),
  all(membership$DayRelInt < membership$risk_day)
)

# ---------------------------------------------------------------------------
# 2. Per-ASV predicted traits and marker-gene copy numbers
# ---------------------------------------------------------------------------
pred <- fread(PRED)
trait_cols <- setdiff(names(pred), "sequence")
pred[, cazy_total := rowSums(.SD), .SDcols = trait_cols]
traits <- pred[, .(ASV = as.character(sequence), cazy_total)]

marker <- fread(MARK)
setnames(marker, c("sequence", "16S_rRNA_Count", "metadata_NSTI"),
         c("ASV", "copy16S", "NSTI"), skip_absent = TRUE)
marker[, ASV := as.character(ASV)]
marker <- marker[, .(ASV, copy16S, NSTI)]

cat(sprintf("ASVs with predictions: %d | with marker data: %d\n",
            nrow(traits), nrow(marker)))

# ---------------------------------------------------------------------------
# 3. Per-stool features
# ---------------------------------------------------------------------------
x <- merge(counts[Count > 0], taxonomy, by = "ASV", all = FALSE, sort = FALSE)
x[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
x[, genus  := tolower(sub("^[a-z]__", "", trimws(Genus)))]
x[, is_pseudo := grepl("proteobacteria|pseudomonadota", phylum)]
x[, is_bacteroides := !is.na(genus) & genus == "bacteroides"]

# 3a. Benchmark feature, recomputed here so both live on identical rows
samples_bench <- x[, .(
  bacteroides_reads = sum(Count[is_bacteroides]),
  residual_reads    = sum(Count) - sum(Count[is_pseudo])
), by = SampleID]
samples_bench[, residual_bacteroides := fifelse(residual_reads > 0,
                                                bacteroides_reads / residual_reads, 0)]
samples_bench[, log_residual_bacteroides := log10(residual_bacteroides + 1e-6)]

# 3b. Functional feature over the assessable residual community.
#     "Assessable" = placed (has a prediction) and NSTI <= NSTI_MAX.
resid <- x[is_pseudo == FALSE]
y <- merge(resid, traits, by = "ASV", all.x = TRUE, sort = FALSE)
y <- merge(y, marker, by = "ASV", all.x = TRUE, sort = FALSE)
y[, assessable := !is.na(cazy_total) & !is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]

# copy-number-corrected abundance
y[assessable == TRUE, a := Count / copy16S]

samples_cwm <- y[assessable == TRUE, .(
  cwm_cazy      = sum(a * cazy_total) / sum(a),
  assessable_reads = sum(Count)
), by = SampleID]

coverage <- y[, .(residual_reads_all = sum(Count),
                  residual_reads_assessable = sum(Count[assessable])), by = SampleID]
coverage[, assessable_frac := residual_reads_assessable / residual_reads_all]

cat(sprintf("Stools with a CWM value: %d\n", nrow(samples_cwm)))
cat(sprintf("Read-weighted assessable coverage of the residual community: min=%.4f median=%.4f\n",
            min(coverage$assessable_frac), median(coverage$assessable_frac)))

# Retain per-ASV numerator contributions for later taxonomic partitioning
contrib <- y[assessable == TRUE, .(
  contribution = sum(a * cazy_total),
  weight       = sum(a)
), by = .(SampleID, Phylum, Genus)]
saveRDS(contrib, file.path(OUTDIR, "cwm_contributions_by_taxon.rds"))

samples <- merge(samples_bench, samples_cwm, by = "SampleID", all.x = TRUE)
samples <- merge(samples, coverage[, .(SampleID, assessable_frac)], by = "SampleID", all.x = TRUE)

# ---------------------------------------------------------------------------
# 4. Cumulative maximum within each frozen history (as in the benchmark)
# ---------------------------------------------------------------------------
stopifnot(all(membership$SampleID %chin% samples$SampleID))
history_values <- merge(membership, samples, by = "SampleID", all.x = TRUE,
                        allow.cartesian = TRUE, sort = FALSE)

histories <- history_values[, .(
  bacteroides      = max(log_residual_bacteroides),
  cwm_cazy         = max(cwm_cazy, na.rm = TRUE),
  min_assessable   = min(assessable_frac, na.rm = TRUE),
  observed_samples = uniqueN(SampleID)
), by = history_id]

model_data <- merge(matched, histories, by = "history_id", all.x = TRUE, sort = FALSE)
stopifnot(nrow(model_data) == nrow(matched),
          all(is.finite(model_data$bacteroides)),
          all(is.finite(model_data$cwm_cazy)),
          all(model_data$observed_samples == model_data$n_samples_interval))
sets <- model_data[, .(cases = sum(outcome == 1), controls = sum(outcome == 0)), by = set_id]
stopifnot(all(sets$cases == 1), all(sets$controls >= 1))

cat(sprintf("\nmatched sets: %d | model rows: %d | patients: %d\n",
            uniqueN(model_data$set_id), nrow(model_data), uniqueN(model_data$PatientID)))

# ---------------------------------------------------------------------------
# 5. Models
# ---------------------------------------------------------------------------
fit_one <- function(feature, data, label) {
  form <- as.formula(sprintf("outcome ~ %s + n_samples_interval + strata(set_id)", feature))
  fit <- clogit(form, data = data, method = "efron", control = coxph.control(iter.max = 50))
  beta <- unname(coef(fit)[feature])
  se   <- sqrt(vcov(fit)[feature, feature])
  sdv  <- sd(data[[feature]])
  data.table(
    feature   = label,
    OR_unit   = exp(beta),
    OR_unit_lo = exp(beta - 1.96 * se),
    OR_unit_hi = exp(beta + 1.96 * se),
    OR_SD     = exp(beta * sdv),
    OR_SD_lo  = exp((beta - 1.96 * se) * sdv),
    OR_SD_hi  = exp((beta + 1.96 * se) * sdv),
    SD        = sdv,
    P         = 2 * pnorm(-abs(beta / se)),
    logLik    = as.numeric(logLik(fit)),
    AIC       = AIC(fit)
  )
}

model_data[, cwm_cazy_log10 := log10(cwm_cazy + 1e-6)]

res <- rbindlist(list(
  fit_one("bacteroides",     model_data, "residual Bacteroides (log10)"),
  fit_one("cwm_cazy",        model_data, "CWM secreted digestive CAZymes (raw)"),
  fit_one("cwm_cazy_log10",  model_data, "CWM secreted digestive CAZymes (log10)")
))
cat("\n=== Primary models (one feature at a time) ===\n")
print(res, digits = 6)

# ---------------------------------------------------------------------------
# 6. Diagnostics
# ---------------------------------------------------------------------------
cat("\n=== (a) Collinearity with the benchmark feature ===\n")
cat(sprintf("Pearson  r(CWM raw,   residual Bacteroides log10) = %.3f\n",
            cor(model_data$cwm_cazy, model_data$bacteroides)))
cat(sprintf("Spearman r(CWM raw,   residual Bacteroides log10) = %.3f\n",
            cor(model_data$cwm_cazy, model_data$bacteroides, method = "spearman")))

cat("\n=== (b) Joint model: does CWM add beyond residual Bacteroides? ===\n")
for (feat in c("cwm_cazy", "cwm_cazy_log10")) {
  cat(sprintf("\n-- joint model using %s --\n", feat))
  joint <- clogit(as.formula(sprintf(
    "outcome ~ %s + bacteroides + n_samples_interval + strata(set_id)", feat)),
    data = model_data, method = "efron", control = coxph.control(iter.max = 50))
  print(summary(joint)$coefficients, digits = 5)
  only_bact <- clogit(outcome ~ bacteroides + n_samples_interval + strata(set_id),
                      data = model_data, method = "efron", control = coxph.control(iter.max = 50))
  lrt <- 2 * (as.numeric(logLik(joint)) - as.numeric(logLik(only_bact)))
  cat(sprintf("LRT vs Bacteroides-only: chi2=%.3f df=1 p=%.5f\n",
              lrt, pchisq(lrt, df = 1, lower.tail = FALSE)))
  sdv <- sd(model_data[[feat]])
  b <- summary(joint)$coefficients[feat, "coef"]
  s <- summary(joint)$coefficients[feat, "se(coef)"]
  cat(sprintf("adjusted OR per SD of %s: %.3f (%.3f-%.3f)\n", feat,
              exp(b * sdv), exp((b - 1.96 * s) * sdv), exp((b + 1.96 * s) * sdv)))
}

cat("\n=== (c) Linearity check: CWM in quintiles (decides raw vs log10) ===\n")
model_data[, cwm_q := cut(cwm_cazy, breaks = quantile(cwm_cazy, probs = seq(0, 1, 0.2)),
                          include.lowest = TRUE, labels = FALSE)]
model_data[, cwm_q := factor(cwm_q)]
qfit <- clogit(outcome ~ cwm_q + n_samples_interval + strata(set_id),
               data = model_data, method = "efron", control = coxph.control(iter.max = 50))
qcoef <- summary(qfit)$coefficients
print(qcoef[grep("^cwm_q", rownames(qcoef)), , drop = FALSE], digits = 5)
cat("\nquintile medians of CWM:\n")
print(model_data[, .(median_cwm = median(cwm_cazy), n = .N), by = cwm_q][order(cwm_q)])

cat("\n=== feature distribution ===\n")
print(summary(model_data$cwm_cazy))
cat(sprintf("skewness (raw)   = %.3f\n",
            mean((model_data$cwm_cazy - mean(model_data$cwm_cazy))^3) / sd(model_data$cwm_cazy)^3))
cat(sprintf("skewness (log10) = %.3f\n",
            mean((model_data$cwm_cazy_log10 - mean(model_data$cwm_cazy_log10))^3) /
              sd(model_data$cwm_cazy_log10)^3))

fwrite(res, file.path(OUTDIR, "fig1e_functional_results.csv"))
saveRDS(model_data, file.path(OUTDIR, "fig1e_model_data.rds"))
cat(sprintf("\nWrote %s\n", file.path(OUTDIR, "fig1e_functional_results.csv")))
