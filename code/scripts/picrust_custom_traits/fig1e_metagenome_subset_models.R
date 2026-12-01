#!/usr/bin/env Rscript
# Fig 1E conditional-logistic models restricted to the stools that have a matched metagenome,
# with the per-stool feature replaced by metagenomic gene copy counts (and, for reference,
# the PICRUSt2 residual-community CWM on the same stools). Same design as the Fig 1E scripts:
# frozen matched sets, history-wise maximum of the log10 per-stool feature,
# outcome ~ feature + n_samples + strata(set_id), effect reported per SD.

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

# Provides paired (stools with both 16S and metagenome), feature_map, asv_features, counts, F1E, NSTI_MAX, marker.
source("code/scripts/picrust_custom_traits/correlate_sample_cwm_vs_metagenome.R", local = TRUE)

EPS_PICRUST <- 1e-6
EPS_COUNT <- 0.5
OUT <- file.path(OUTDIR, "fig1e_metagenome_subset_models.csv")

matched <- fread(file.path(F1E, "matched_sets.csv"),
                 colClasses = c(PatientID = "character", EpisodeID = "character"))
membership <- fread(file.path(F1E, "history_samples.csv"),
                    colClasses = c(SampleID = "character", EpisodeID = "character"))
taxonomy <- fread(file.path(F1E, "taxonomy.csv"), colClasses = c(ASV = "character"))
taxonomy[, is_pseudo := grepl("proteobacteria|pseudomonadota", tolower(sub("^[a-z]__", "", trimws(Phylum))))]

# --- Per-stool features on the metagenome-matched stools ---
mg_feat <- paste0("mg_", c("digestive", "secreted", "host_glycan", "pectin"))
pc_feat <- paste0("pc_", c("digestive", "secreted", "host_glycan", "pectin"))
sf <- paired[, c("SampleID", feature_map$counts), with = FALSE]
setnames(sf, feature_map$counts, mg_feat)
for (col in mg_feat) sf[, (col) := log10(get(col) + EPS_COUNT)]

# PICRUSt2 residual (non-Pseudomonadota) CWM, as in the Fig 1E models.
xr <- merge(counts[Count > 0], taxonomy[, .(ASV, is_pseudo)], by = "ASV")
xr <- merge(xr[is_pseudo == FALSE], asv_features, by = "ASV")
xr <- xr[!is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]
xr[, w := Count / copy16S]
pc <- xr[, lapply(.SD, function(v) log10(sum(w * v) / sum(w) + EPS_PICRUST)), by = SampleID, .SDcols = picrust_cols]
setnames(pc, picrust_cols, pc_feat)
sf <- merge(sf, pc, by = "SampleID")
cat(sprintf("Stools with metagenome and 16S features: %d\n", nrow(sf)))

# --- History-wise maximum over the available stools ---
hv <- merge(membership, sf, by = "SampleID")
all_feat <- c(mg_feat, pc_feat)
histories <- hv[, c(lapply(.SD, max), .(n_samples_mg = uniqueN(SampleID))), by = history_id, .SDcols = all_feat]
md <- merge(matched, histories, by = "history_id")
ok_sets <- md[, .(cases = sum(outcome == 1), controls = sum(outcome == 0)), by = set_id][cases == 1 & controls >= 1, set_id]
md <- md[set_id %in% ok_sets]
cat(sprintf("Model rows: %d | matched sets: %d | cases: %d | patients: %d (full Fig 1E: 73,558 rows, 920 patients)\n",
            nrow(md), uniqueN(md$set_id), sum(md$outcome), uniqueN(md$PatientID)))

fit_one <- function(feature, covariate, label, set_label) {
  fit <- clogit(as.formula(sprintf("outcome ~ %s + %s + strata(set_id)", feature, covariate)),
                data = md, method = "efron", control = coxph.control(iter.max = 50))
  beta <- unname(coef(fit)[feature])
  se <- sqrt(vcov(fit)[feature, feature])
  sdv <- sd(md[[feature]])
  data.table(feature_set = set_label, covariate = covariate, model = label,
             beta_per_SD = beta * sdv, se_per_SD = se * sdv,
             OR_SD = exp(beta * sdv), OR_lo = exp((beta - 1.96 * se) * sdv), OR_hi = exp((beta + 1.96 * se) * sdv),
             P = 2 * pnorm(-abs(beta / se)))
}

labels <- c("Total digestive CAZymes", "Total digestive secreted CAZymes",
            "Secreted CAZymes targeting host glycan", "Secreted CAZymes targeting pectin")
fit_set <- function(features, set_label, covariate) {
  r <- rbindlist(Map(fit_one, features, covariate, labels, set_label))
  r[, q_BH := p.adjust(P, "BH")]
  r
}

res <- rbindlist(list(
  fit_set(mg_feat, "metagenome gene copies", "n_samples_mg"),
  fit_set(pc_feat, "PICRUSt2 residual CWM (same stools)", "n_samples_mg"),
  fit_set(mg_feat, "metagenome gene copies", "n_samples_interval"),
  fit_set(pc_feat, "PICRUSt2 residual CWM (same stools)", "n_samples_interval")
))
res[, `:=`(n_rows = nrow(md), n_sets = uniqueN(md$set_id))]
print(res, digits = 3)
fwrite(res, OUT)
dir.create("document/tables", showWarnings = FALSE, recursive = TRUE)
TABLE_OUT <- "document/tables/picrust_custom_traits_fig1e_metagenome_subset_models.csv"
fwrite(res, TABLE_OUT)
cat("Wrote", OUT, "and", TABLE_OUT, "\n")
