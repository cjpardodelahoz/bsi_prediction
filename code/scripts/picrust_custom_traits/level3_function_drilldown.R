#!/usr/bin/env Rscript
# Drill down Level 3 producer-source signals by dbCAN substrate and Family_EC
# function. The frozen taxonomy table lacks Family, so the producer-source
# bucket is configurable by genus. Default = Bacteroides only; add additional
# Bacteroidaceae genera if a family-level taxonomy becomes available.

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

REF    <- "analyses/picrust_custom_traits/reference"
F1E    <- file.path(REF, "figure1E_minimal/data")
PRED   <- "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
MARK   <- file.path(REF, "predictions/marker_predicted_and_nsti.tsv.gz")
DBCAN  <- file.path(REF, "mappings/reference/dbcan_fam-substrate-mapping-08012023.tsv")
XWALK  <- "misc_files/picrust_custom_traits/dbcan_substrate_to_glycan_module.csv"
FULL_TAX <- "data/tblASVtaxonomy_silva132_v4v5_filter.csv"
OUTDIR <- "analyses/picrust_custom_traits/level3_metabolic_contrast"
NSTI_MAX <- 2
EPS <- 1e-6

SOURCE_FAMILY <- "bacteroidaceae"
SOURCE_GENERA_FALLBACK <- c("bacteroides")
MIN_NONZERO_HISTORIES <- 50

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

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

fit_terms <- function(features, data, label) {
  keep <- features[features %chin% names(data) & sapply(features, function(z) sd(data[[z]], na.rm = TRUE) > 0)]
  if (length(keep) == 0) return(NULL)
  fit <- tryCatch(
    clogit(as.formula(paste("outcome ~", paste(c(keep, "n_samples_interval", "strata(set_id)"), collapse = " + "))),
           data = data, method = "efron", control = coxph.control(iter.max = 50)),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  rbindlist(lapply(keep, function(feature) {
    beta <- unname(coef(fit)[feature])
    se <- sqrt(vcov(fit)[feature, feature])
    sdv <- sd(data[[feature]])
    data.table(model = label, feature = feature,
               OR_SD = exp(beta * sdv),
               lo = exp((beta - 1.96 * se) * sdv),
               hi = exp((beta + 1.96 * se) * sdv),
               P = 2 * pnorm(-abs(beta / se)),
               N = nrow(data), sets = uniqueN(data$set_id),
               logLik = as.numeric(logLik(fit)), AIC = AIC(fit))
  }))
}

summarize_history <- function(samples, membership, matched, feature_cols) {
  hv <- merge(membership, samples, by = "SampleID", all.x = TRUE,
              allow.cartesian = TRUE, sort = FALSE)
  histories <- hv[, c(lapply(.SD, function(z) suppressWarnings(max(z, na.rm = TRUE))),
                      .(observed_samples = uniqueN(SampleID))),
                  by = history_id, .SDcols = feature_cols]
  for (col in feature_cols) histories[!is.finite(get(col)), (col) := NA_real_]
  md <- merge(matched, histories, by = "history_id", all.x = TRUE, sort = FALSE)
  md <- md[complete.cases(md[, ..feature_cols])]
  sets_ok <- md[, .(cases = sum(outcome == 1), controls = sum(outcome == 0)), by = set_id][
    cases == 1 & controls >= 1, set_id]
  md[set_id %in% sets_ok]
}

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
dbcan <- fread(DBCAN)
xwalk <- fread(XWALK)
setnames(dbcan, c("Substrate_high_level", "Substrate_curated", "Family", "Name", "EC_Number"))
setnames(marker, c("sequence", "16S_rRNA_Count", "metadata_NSTI"),
         c("ASV", "copy16S", "NSTI"), skip_absent = TRUE)
marker[, ASV := as.character(ASV)]
marker <- marker[, .(ASV, copy16S, NSTI)]

taxonomy[, genus := tolower(sub("^[a-z]__", "", trimws(Genus)))]
taxonomy[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
full_tax[, family_full := tolower(sub("^[a-z]__", "", trimws(Family)))]
full_tax[, genus_full := tolower(sub("^[a-z]__", "", trimws(Genus)))]
taxonomy <- merge(taxonomy, full_tax[, .(ASV, family_full, genus_full)], by = "ASV", all.x = TRUE)
taxonomy[, is_source_bucket := fifelse(!is.na(family_full),
                                       family_full == SOURCE_FAMILY,
                                       genus %chin% SOURCE_GENERA_FALLBACK)]
cat(sprintf("ASVs matched to full taxonomy: %d / %d\n",
            taxonomy[!is.na(family_full), uniqueN(ASV)], uniqueN(taxonomy$ASV)))
cat(sprintf("ASVs in %s source bucket: %d | Bacteroides ASVs: %d | non-Bacteroides source-bucket ASVs: %d\n",
            SOURCE_FAMILY,
            taxonomy[is_source_bucket == TRUE, uniqueN(ASV)],
            taxonomy[genus == "bacteroides", uniqueN(ASV)],
            taxonomy[is_source_bucket == TRUE & genus != "bacteroides", uniqueN(ASV)]))

xwalk[, dbcan_substrate := tolower(trimws(dbcan_substrate))]
xwalk <- xwalk[include_in_primary_score == 1 & weight > 0]
trait_cols <- setdiff(names(pred), "sequence")
cols <- data.table(col = trait_cols)
cols[, family := sub("_.*$", "", col)]
cols[, ec := sub("^[^_]*_", "", col)]
cols[, resolved := ec != "unresolved"]

# Exact resolved Family_EC -> parsed dbCAN substrates -> crosswalk inclusion.
db_sub <- dbcan[, .(family = trimws(Family), ec = trimws(EC_Number),
                    substrate_raw = Substrate_high_level, substrate_curated = Substrate_curated,
                    enzyme_name = Name)]
db_sub <- db_sub[!is.na(substrate_raw) & nzchar(trimws(substrate_raw))]
db_sub <- db_sub[, .(dbcan_substrate = unique(split_substrates(substrate_raw)),
                     substrate_curated = paste(sort(unique(substrate_curated)), collapse = "; "),
                     enzyme_name = paste(sort(unique(enzyme_name)), collapse = "; ")),
                 by = .(family, ec)]
db_sub <- merge(db_sub, xwalk[, .(dbcan_substrate, primary_module, weight)],
                by = "dbcan_substrate", all.x = FALSE, allow.cartesian = TRUE)
resolved_map <- merge(cols[resolved == TRUE], db_sub, by = c("family", "ec"),
                      all.x = FALSE, allow.cartesian = TRUE)
resolved_map <- normalize_weights(resolved_map[, .(col, family, ec, dbcan_substrate,
                                                   primary_module, substrate_curated,
                                                   enzyme_name, weight)], "col")

# Higher-level substrate map: distribute each column across dbCAN substrate tokens.
substrate_colmap <- resolved_map[, .(weight = sum(weight_norm)), by = .(col, dbcan_substrate)]
substrate_colmap <- normalize_weights(substrate_colmap, "col")
substrates <- sort(unique(substrate_colmap$dbcan_substrate))

# Family_EC function map: exact resolved columns only.
function_map <- unique(resolved_map[, .(col, family, ec, primary_module, dbcan_substrate,
                                       substrate_curated, enzyme_name)])
functions <- sort(unique(function_map$col))

cat(sprintf("Resolved substrate drilldown columns: %d | substrates: %d | Family_EC functions: %d\n",
            uniqueN(substrate_colmap$col), length(substrates), length(functions)))

# Per-ASV feature table.
asv_features <- pred[, .(ASV = as.character(sequence))]
for (substrate in substrates) {
  m <- substrate_colmap[dbcan_substrate == substrate]
  substrate_cols <- m$col
  mat <- as.matrix(pred[, ..substrate_cols])
  storage.mode(mat) <- "numeric"
  asv_features[[paste0("substrate_", make.names(substrate))]] <- as.numeric(mat %*% m$weight_norm)
}
for (func in functions) {
  asv_features[[paste0("function_", make.names(func))]] <- pred[[func]]
}
asv_features <- merge(asv_features, marker, by = "ASV", all.x = TRUE, sort = FALSE)

# Per-stool source-bucket and other-residual supply features.
x <- merge(counts[Count > 0], taxonomy[, .(ASV, phylum, genus, is_source_bucket)], by = "ASV",
           all = FALSE, sort = FALSE)
x[, is_pseudo := grepl("proteobacteria|pseudomonadota", phylum)]
x <- merge(x[is_pseudo == FALSE], asv_features, by = "ASV", all.x = TRUE, sort = FALSE)
x[, assessable := !is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]
x[assessable == TRUE, a := Count / copy16S]
feature_base_cols <- grep("^(substrate_|function_)", names(x), value = TRUE)
for (col in feature_base_cols) x[is.na(get(col)), (col) := 0]

sample_features <- x[assessable == TRUE, .(residual_weight = sum(a)), by = SampleID]
for (feature in feature_base_cols) {
  tmp <- x[assessable == TRUE, .(
    source = sum(a[is_source_bucket] * get(feature)[is_source_bucket]) / sum(a),
    other = sum(a[!is_source_bucket] * get(feature)[!is_source_bucket]) / sum(a)
  ), by = SampleID]
  setnames(tmp, c("source", "other"), paste0(c("source_", "other_"), feature))
  tmp[[paste0("source_log10_", feature)]] <- log10(tmp[[paste0("source_", feature)]] + EPS)
  tmp[[paste0("other_log10_", feature)]] <- log10(tmp[[paste0("other_", feature)]] + EPS)
  sample_features <- merge(sample_features, tmp[, c("SampleID", paste0("source_log10_", feature), paste0("other_log10_", feature)), with = FALSE],
                           by = "SampleID", all.x = TRUE)
}

feature_cols <- grep("^(source_log10_|other_log10_)", names(sample_features), value = TRUE)
md <- summarize_history(sample_features, membership, matched, feature_cols)
cat(sprintf("Model rows retained: %d / %d | matched sets: %d\n", nrow(md), nrow(matched), uniqueN(md$set_id)))

run_pair_models <- function(ids, prefix, metadata) {
  rbindlist(lapply(ids, function(one_id) {
    safe <- make.names(one_id)
    source_feature <- paste0("source_log10_", prefix, safe)
    other_feature <- paste0("other_log10_", prefix, safe)
    if (!all(c(source_feature, other_feature) %chin% names(md))) return(NULL)
    nonzero_source <- sum(md[[source_feature]] > log10(EPS))
    nonzero_other <- sum(md[[other_feature]] > log10(EPS))
    if (nonzero_source < MIN_NONZERO_HISTORIES && nonzero_other < MIN_NONZERO_HISTORIES) return(NULL)
    out <- fit_terms(c(source_feature, other_feature), md, "joint source-vs-other model")
    if (is.null(out)) return(NULL)
    out[, id := one_id]
    out[, source_nonzero_histories := nonzero_source]
    out[, other_nonzero_histories := nonzero_other]
    out <- merge(out, metadata[id == one_id], by = "id", all.x = TRUE, sort = FALSE)
    out
  }), fill = TRUE)
}

substrate_meta <- data.table(id = substrates, level = "dbcan_substrate")
substrate_results <- run_pair_models(substrates, "substrate_", substrate_meta)

function_meta <- function_map[, .(
  level = "Family_EC",
  family = first(family),
  ec = first(ec),
  primary_modules = paste(sort(unique(primary_module)), collapse = ";"),
  dbcan_substrates = paste(sort(unique(dbcan_substrate)), collapse = ";"),
  substrate_curated = paste(sort(unique(substrate_curated)), collapse = "; "),
  enzyme_name = paste(sort(unique(enzyme_name)), collapse = "; ")
), by = .(id = col)]
function_results <- run_pair_models(functions, "function_", function_meta)

fwrite(substrate_results, file.path(OUTDIR, "fig1e_level3_dbcan_substrate_source_results.csv"))
fwrite(function_results, file.path(OUTDIR, "fig1e_level3_family_ec_source_results.csv"))

cat("\nTop substrate source-bucket risk signals:\n")
print(substrate_results[grepl("^source_", feature)][order(P)][1:min(.N, 15)], digits = 4)
cat("\nTop other-producer protective substrate signals:\n")
print(substrate_results[grepl("^other_", feature) & OR_SD < 1][order(P)][1:min(.N, 15)], digits = 4)
cat("\nTop Family_EC source-bucket risk signals:\n")
print(function_results[grepl("^source_", feature)][order(P)][1:min(.N, 20)], digits = 4)
cat("\nTop Family_EC other-producer protective signals:\n")
print(function_results[grepl("^other_", feature) & OR_SD < 1][order(P)][1:min(.N, 20)], digits = 4)

cat(sprintf("\nWrote %s and %s\n",
            file.path(OUTDIR, "fig1e_level3_dbcan_substrate_source_results.csv"),
            file.path(OUTDIR, "fig1e_level3_family_ec_source_results.csv")))
