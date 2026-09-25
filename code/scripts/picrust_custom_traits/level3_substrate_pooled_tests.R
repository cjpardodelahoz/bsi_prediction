#!/usr/bin/env Rscript
# Step 11 (revised): does substrate degradation potential predict expansion
# risk on its own, pooled across ALL producers (source-blind), regardless of
# whether Bacteroidaceae or someone else supplies it?
#
# Two versions:
#   (A) every substrate significant in the Step 10 raw Wilcoxon test (q<0.10),
#       tested individually, BH-FDR corrected across all of them.
#   (B) host glycan and pectin specifically (highest per-ASV content in the
#       Step 10 scatter plot), each tested alone and again adjusted for
#       Bacteroides relative abundance (the Figure 1E benchmark feature).

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

REF      <- "analyses/picrust_custom_traits/reference"
F1E      <- file.path(REF, "figure1E_minimal/data")
PRED     <- "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
MARK     <- file.path(REF, "predictions/marker_predicted_and_nsti.tsv.gz")
DBCAN    <- file.path(REF, "mappings/reference/dbcan_fam-substrate-mapping-08012023.tsv")
XWALK    <- "misc_files/picrust_custom_traits/dbcan_substrate_to_glycan_module.csv"
ENRICH   <- "analyses/picrust_custom_traits/level3_metabolic_contrast/fig1e_level3_bacteroidaceae_vs_other_enrichment.csv"
OUTDIR   <- "analyses/picrust_custom_traits/level3_metabolic_contrast"
NSTI_MAX <- 2
EPS <- 1e-6
FOCUS_SUBSTRATES <- c("pectin", "host glycan")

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

cat("Reading inputs...\n")
matched <- fread(file.path(F1E, "matched_sets.csv"),
                 colClasses = c(PatientID = "character", EpisodeID = "character"))
membership <- fread(file.path(F1E, "history_samples.csv"),
                    colClasses = c(SampleID = "character", EpisodeID = "character"))
counts <- fread(file.path(F1E, "asv_counts.csv"),
                colClasses = c(SampleID = "character", ASV = "character"))
taxonomy <- fread(file.path(F1E, "taxonomy.csv"), colClasses = c(ASV = "character"))
pred <- fread(PRED)
marker <- fread(MARK)
dbcan <- fread(DBCAN)
xwalk <- fread(XWALK)
enrichment <- fread(ENRICH)
setnames(dbcan, c("Substrate_high_level", "Substrate_curated", "Family", "Name", "EC_Number"))
setnames(marker, c("sequence", "16S_rRNA_Count", "metadata_NSTI"),
         c("ASV", "copy16S", "NSTI"), skip_absent = TRUE)
marker[, ASV := as.character(ASV)]
marker <- marker[, .(ASV, copy16S, NSTI)]

taxonomy[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
taxonomy[, genus  := tolower(sub("^[a-z]__", "", trimws(Genus)))]
taxonomy[, is_pseudo := grepl("proteobacteria|pseudomonadota", phylum)]
taxonomy[, is_bacteroides := !is.na(genus) & genus == "bacteroides"]

# Substrates significant in the Step 10 raw Wilcoxon test (q<0.10) drive
# version (A)'s test set.
sig_substrates <- enrichment[level == "dbcan_substrate" & q_enrichment < 0.10, id]
stopifnot(all(FOCUS_SUBSTRATES %chin% sig_substrates))
cat(sprintf("Substrates significant in the raw Wilcoxon test (q<0.10): %d\n", length(sig_substrates)))

xwalk[, dbcan_substrate := tolower(trimws(dbcan_substrate))]
xwalk <- xwalk[include_in_primary_score == 1 & weight > 0]
trait_cols <- setdiff(names(pred), "sequence")
cols <- data.table(col = trait_cols)
cols[, family := sub("_.*$", "", col)]
cols[, ec := sub("^[^_]*_", "", col)]
cols[, resolved := ec != "unresolved"]

db_sub <- dbcan[, .(family = trimws(Family), ec = trimws(EC_Number), substrate_raw = Substrate_high_level)]
db_sub <- db_sub[!is.na(substrate_raw) & nzchar(trimws(substrate_raw))]
db_sub <- db_sub[, .(dbcan_substrate = unique(split_substrates(substrate_raw))), by = .(family, ec)]
db_sub <- merge(db_sub, xwalk[, .(dbcan_substrate, primary_module, weight)],
                by = "dbcan_substrate", all.x = FALSE, allow.cartesian = TRUE)
resolved_map <- merge(cols[resolved == TRUE], db_sub, by = c("family", "ec"),
                      all.x = FALSE, allow.cartesian = TRUE)
resolved_map <- normalize_weights(resolved_map[, .(col, family, ec, dbcan_substrate, weight)], "col")
substrate_colmap <- resolved_map[, .(weight = sum(weight_norm)), by = .(col, dbcan_substrate)]
substrate_colmap <- normalize_weights(substrate_colmap, "col")
stopifnot(all(sig_substrates %chin% substrate_colmap$dbcan_substrate))

cat("Building per-ASV substrate scores (resolved columns only)...\n")
asv_features <- pred[, .(ASV = as.character(sequence))]
for (substrate in sig_substrates) {
  m <- substrate_colmap[dbcan_substrate == substrate]
  substrate_cols <- m$col
  mat <- as.matrix(pred[, ..substrate_cols])
  storage.mode(mat) <- "numeric"
  asv_features[[paste0("substrate_", make.names(substrate))]] <- as.numeric(mat %*% m$weight_norm)
}
asv_features <- merge(asv_features, marker, by = "ASV", all.x = TRUE, sort = FALSE)

cat("Building pooled (source-blind) per-stool CWM for each substrate...\n")
x <- merge(counts[Count > 0], taxonomy[, .(ASV, is_pseudo, is_bacteroides)], by = "ASV", all = FALSE, sort = FALSE)
x <- merge(x[is_pseudo == FALSE], asv_features, by = "ASV", all.x = TRUE, sort = FALSE)
x[, assessable := !is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]
x[assessable == TRUE, a := Count / copy16S]
feature_cols_raw <- paste0("substrate_", make.names(sig_substrates))
for (col in feature_cols_raw) x[is.na(get(col)), (col) := 0]

sample_features <- x[assessable == TRUE, .(residual_weight = sum(a)), by = SampleID]
for (col in feature_cols_raw) {
  tmp <- x[assessable == TRUE, .(pooled = sum(a * get(col)) / sum(a)), by = SampleID]
  tmp[[paste0(col, "_log10")]] <- log10(tmp$pooled + EPS)
  sample_features <- merge(sample_features, tmp[, c("SampleID", paste0(col, "_log10")), with = FALSE],
                           by = "SampleID", all.x = TRUE)
}

# Bacteroides relative abundance covariate, identical construction to the
# frozen Figure 1E benchmark feature (fig1e_taxonomic_partition.R): reads
# from Bacteroides / reads from the residual (non-Pseudomonadota) community.
bact <- x[assessable == TRUE, .(bact_reads = sum(Count[is_bacteroides]), residual_reads = sum(Count)), by = SampleID]
bact[, residual_bacteroides := fifelse(residual_reads > 0, bact_reads / residual_reads, 0)]
bact[, bacteroides_log10 := log10(residual_bacteroides + EPS)]
sample_features <- merge(sample_features, bact[, .(SampleID, bacteroides_log10)], by = "SampleID", all.x = TRUE)

feature_cols <- c(paste0(feature_cols_raw, "_log10"), "bacteroides_log10")
hv <- merge(membership, sample_features, by = "SampleID", all.x = TRUE, allow.cartesian = TRUE, sort = FALSE)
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

fit_one <- function(feature, data, label, extra = NULL) {
  rhs <- paste(c(feature, extra, "n_samples_interval", "strata(set_id)"), collapse = " + ")
  fit <- clogit(as.formula(paste("outcome ~", rhs)), data = data,
                method = "efron", control = coxph.control(iter.max = 50))
  b <- unname(coef(fit)[feature]); s <- sqrt(vcov(fit)[feature, feature]); sdv <- sd(data[[feature]])
  data.table(model = label, feature = feature,
             OR_SD = exp(b * sdv), lo = exp((b - 1.96 * s) * sdv), hi = exp((b + 1.96 * s) * sdv),
             P = 2 * pnorm(-abs(b / s)), N = nrow(data), sets = uniqueN(data$set_id))
}

cat("\n=== (A) Every raw-Wilcoxon-significant substrate, pooled/source-blind, individually tested ===\n")
res_all <- rbindlist(mapply(function(substrate, feature) fit_one(feature, md, substrate),
                            sig_substrates, paste0(feature_cols_raw, "_log10"), SIMPLIFY = FALSE))
res_all[, q := p.adjust(P, method = "BH")]
setorder(res_all, P)
print(res_all, digits = 4)
fwrite(res_all, file.path(OUTDIR, "fig1e_level3_all_substrates_pooled_results.csv"))

cat("\n=== (B) Host glycan and pectin, alone vs. adjusted for Bacteroides relative abundance ===\n")
focus_features <- paste0("substrate_", make.names(FOCUS_SUBSTRATES), "_log10")
res_focus <- rbindlist(c(
  mapply(function(substrate, feature) fit_one(feature, md, paste(substrate, "- alone"), extra = NULL),
         FOCUS_SUBSTRATES, focus_features, SIMPLIFY = FALSE),
  mapply(function(substrate, feature) fit_one(feature, md, paste(substrate, "- adj. Bacteroides"), extra = "bacteroides_log10"),
         FOCUS_SUBSTRATES, focus_features, SIMPLIFY = FALSE),
  list(fit_one("bacteroides_log10", md, "Bacteroides relative abundance (benchmark)", extra = NULL))
))
print(res_focus, digits = 4)
fwrite(res_focus, file.path(OUTDIR, "fig1e_level3_pectin_hostglycan_bacteroides_adjusted_results.csv"))

cat(sprintf("\nWrote %s and %s\n",
            file.path(OUTDIR, "fig1e_level3_all_substrates_pooled_results.csv"),
            file.path(OUTDIR, "fig1e_level3_pectin_hostglycan_bacteroides_adjusted_results.csv")))
