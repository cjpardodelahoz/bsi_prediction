#!/usr/bin/env Rscript
# Step 9 (raw-count CWM), partitioned by full-taxonomy Bacteroidaceae vs. the
# rest of the residual community. The per-ASV trait score is the row sum of
# the selected prediction table, with no substrate/module mapping involved.

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

args <- commandArgs(trailingOnly = TRUE)
REF      <- "analyses/picrust_custom_traits/reference"
F1E      <- file.path(REF, "figure1E_minimal/data")
PRED     <- if (length(args) >= 1) args[[1]] else "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
MARK     <- file.path(REF, "predictions/marker_predicted_and_nsti.tsv.gz")
FULL_TAX <- "data/tblASVtaxonomy_silva132_v4v5_filter.csv"
OUTDIR   <- if (length(args) >= 2) args[[2]] else "analyses/picrust_custom_traits/level3_metabolic_contrast"
RESULT_STEM <- if (length(args) >= 3) args[[3]] else "fig1e_level3_raw_cwm_bacteroidaceae_partition"
NSTI_MAX <- 2
EPS <- 1e-6

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

cat("Reading inputs...\n")
matched <- fread(file.path(F1E, "matched_sets.csv"),
                 colClasses = c(PatientID = "character", EpisodeID = "character"))
membership <- fread(file.path(F1E, "history_samples.csv"),
                    colClasses = c(SampleID = "character", EpisodeID = "character"))
counts <- fread(file.path(F1E, "asv_counts.csv"),
                colClasses = c(SampleID = "character", ASV = "character"))
taxonomy <- fread(file.path(F1E, "taxonomy.csv"), colClasses = c(ASV = "character"))
full_tax <- fread(FULL_TAX, colClasses = c(ASV = "character"))
pred <- fread(PRED)
marker <- fread(MARK)
setnames(marker, c("sequence", "16S_rRNA_Count", "metadata_NSTI"),
         c("ASV", "copy16S", "NSTI"), skip_absent = TRUE)
marker[, ASV := as.character(ASV)]
marker <- marker[, .(ASV, copy16S, NSTI)]

taxonomy[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
taxonomy[, is_pseudo := grepl("proteobacteria|pseudomonadota", phylum)]
full_tax[, family_full := tolower(sub("^[a-z]__", "", trimws(Family)))]
taxonomy <- merge(taxonomy, full_tax[, .(ASV, family_full)], by = "ASV", all.x = TRUE)
taxonomy[, is_bacteroidaceae := family_full == "bacteroidaceae"]
cat(sprintf("Full taxonomy matches: %d / %d | Bacteroidaceae ASVs: %d\n",
            taxonomy[!is.na(family_full), uniqueN(ASV)], uniqueN(taxonomy$ASV),
            taxonomy[is_bacteroidaceae == TRUE, uniqueN(ASV)]))

cat("Computing raw per-ASV total predicted digestive CAZyme count...\n")
trait_cols <- setdiff(names(pred), "sequence")
asv_features <- pred[, .(ASV = as.character(sequence),
                         u = rowSums(.SD)), .SDcols = trait_cols]
asv_features <- merge(asv_features, marker, by = "ASV", all.x = TRUE, sort = FALSE)

cat("Building per-stool CWM (all / Bacteroidaceae / other)...\n")
x <- merge(counts[Count > 0], taxonomy[, .(ASV, is_pseudo, is_bacteroidaceae)], by = "ASV",
           all = FALSE, sort = FALSE)
x <- merge(x[is_pseudo == FALSE], asv_features, by = "ASV", all.x = TRUE, sort = FALSE)
x[, assessable := !is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]
x[assessable == TRUE, a := Count / copy16S]
x[is.na(u), u := 0]

sample_features <- x[assessable == TRUE, .(
  cwm_all   = sum(a * u) / sum(a),
  cwm_bact  = sum(a[is_bacteroidaceae] * u[is_bacteroidaceae]) / sum(a),
  cwm_other = sum(a[!is_bacteroidaceae] * u[!is_bacteroidaceae]) / sum(a)
), by = SampleID]
sample_features[, cwm_all_log10   := log10(cwm_all + EPS)]
sample_features[, cwm_bact_log10  := log10(cwm_bact + EPS)]
sample_features[, cwm_other_log10 := log10(cwm_other + EPS)]

feature_cols <- c("cwm_all_log10", "cwm_bact_log10", "cwm_other_log10")
hv <- merge(membership, sample_features, by = "SampleID", all.x = TRUE,
            allow.cartesian = TRUE, sort = FALSE)
histories <- hv[, c(lapply(.SD, function(z) suppressWarnings(max(z, na.rm = TRUE))),
                    .(observed_samples = uniqueN(SampleID))),
                by = history_id, .SDcols = feature_cols]
for (col in feature_cols) histories[!is.finite(get(col)), (col) := NA_real_]
md <- merge(matched, histories, by = "history_id", all.x = TRUE, sort = FALSE)
md <- md[complete.cases(md[, ..feature_cols])]
sets_ok <- md[, .(cases = sum(outcome == 1), controls = sum(outcome == 0)), by = set_id][
  cases == 1 & controls >= 1, set_id]
md <- md[set_id %in% sets_ok]
cat(sprintf("Model rows retained: %d | matched sets: %d\n", nrow(md), uniqueN(md$set_id)))

fit_terms <- function(features, data, label) {
  rhs <- paste(c(features, "n_samples_interval", "strata(set_id)"), collapse = " + ")
  fit <- clogit(as.formula(paste("outcome ~", rhs)), data = data,
                method = "efron", control = coxph.control(iter.max = 50))
  rbindlist(lapply(features, function(feature) {
    beta <- unname(coef(fit)[feature])
    se <- sqrt(vcov(fit)[feature, feature])
    sdv <- sd(data[[feature]])
    data.table(model = label, feature = feature,
               beta = beta, se = se,
               OR_1unit = exp(beta),
               OR_SD = exp(beta * sdv),
               lo_SD = exp((beta - 1.96 * se) * sdv),
               hi_SD = exp((beta + 1.96 * se) * sdv),
               P = 2 * pnorm(-abs(beta / se)),
               N = nrow(data), sets = uniqueN(data$set_id))
  }))
}

res <- rbindlist(list(
  fit_terms("cwm_all_log10",   md, "CWM, all taxa"),
  fit_terms("cwm_bact_log10",  md, "CWM, Bacteroidaceae-supplied"),
  fit_terms("cwm_other_log10", md, "CWM, other-residual-supplied"),
  fit_terms(c("cwm_bact_log10", "cwm_other_log10"), md, "joint: Bacteroidaceae + other")
))
print(res, digits = 4)

cat("\ncorrelation between cwm_bact_log10 and cwm_other_log10:",
    round(cor(md$cwm_bact_log10, md$cwm_other_log10), 3), "\n")

fwrite(res, file.path(OUTDIR, paste0(RESULT_STEM, "_results.csv")))
fwrite(md, file.path(OUTDIR, paste0(RESULT_STEM, "_model_data.csv")))
cat(sprintf("\nWrote %s\n", file.path(OUTDIR, paste0(RESULT_STEM, "_results.csv"))))
