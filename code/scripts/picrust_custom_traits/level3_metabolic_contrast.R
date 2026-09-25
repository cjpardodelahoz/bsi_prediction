#!/usr/bin/env Rscript
# Level 3 producer-consumer metabolic contrast using dbCAN (Family, EC)
# substrate annotations for the producer side and PICRUSt2 KO predictions for
# the consumer side.
#
# The contrast is evaluated in the frozen Figure 1E matched-set design.

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

REF    <- "analyses/picrust_custom_traits/reference"
F1E    <- file.path(REF, "figure1E_minimal/data")
PRED   <- "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
KO     <- file.path(REF, "predictions/ko_predicted.tsv.gz")
MARK   <- file.path(REF, "predictions/marker_predicted_and_nsti.tsv.gz")
DBCAN  <- file.path(REF, "mappings/reference/dbcan_fam-substrate-mapping-08012023.tsv")
XWALK  <- "misc_files/picrust_custom_traits/dbcan_substrate_to_glycan_module.csv"
G2P    <- file.path(REF, "mappings/glycan_to_product_module.csv")
UTIL   <- file.path(REF, "mappings/sugar_utilization_features.csv")
OUTDIR <- "analyses/picrust_custom_traits/level3_metabolic_contrast"
NSTI_MAX <- 2
EPS <- 1e-6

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

module_scores_from_columns <- function(pred, colmap, prefix) {
  modules <- sort(unique(colmap$primary_module))
  out <- pred[, .(ASV = as.character(sequence))]
  for (module in modules) {
    m <- colmap[primary_module == module]
    cols <- m$col
    weights <- m$weight_norm
    mat <- as.matrix(pred[, ..cols])
    out[[paste0(prefix, module)]] <- as.numeric(mat %*% weights)
  }
  out
}

product_supply_from_modules <- function(primary_scores, g2p, prefix_in, prefix_out) {
  products <- sort(unique(g2p$expected_secondary_module))
  out <- primary_scores[, .(ASV)]
  for (product in products) {
    modules <- unique(g2p[expected_secondary_module == product, primary_module])
    cols <- paste0(prefix_in, modules)
    cols <- cols[cols %chin% names(primary_scores)]
    out[[paste0(prefix_out, product)]] <- if (length(cols) == 0) 0 else rowSums(primary_scores[, ..cols])
  }
  out
}

consumer_scores_from_ko <- function(ko, util) {
  products <- sort(unique(util$module_id))
  out <- ko[, .(ASV = as.character(sequence))]
  for (product in products) {
    steps <- unique(util[module_id == product, step_id])
    step_scores <- list()
    for (step in steps) {
      feats <- util[module_id == product & step_id == step, feature_id]
      candidates <- unique(c(feats, paste0("ko:", feats), sub("^ko:", "", feats)))
      feats <- candidates[candidates %chin% names(ko)]
      if (length(feats) == 0) {
        step_scores[[step]] <- rep(0, nrow(ko))
      } else {
        vals <- pmin(as.matrix(ko[, ..feats]), 1)
        step_scores[[step]] <- if (length(feats) == 1) vals[, 1] else apply(vals, 1, max)
      }
    }
    score_mat <- do.call(cbind, step_scores)
    out[[paste0("consumer_", product)]] <- if (length(steps) == 1) score_mat[, 1] else apply(score_mat, 1, min)
  }
  out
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

fit_one <- function(feature, data, label, extra = NULL) {
  rhs <- paste(c(feature, extra, "n_samples_interval", "strata(set_id)"), collapse = " + ")
  fit <- clogit(as.formula(paste("outcome ~", rhs)), data = data,
                method = "efron", control = coxph.control(iter.max = 50))
  beta <- unname(coef(fit)[feature])
  se <- sqrt(vcov(fit)[feature, feature])
  sdv <- sd(data[[feature]])
  data.table(model = label,
             feature = feature,
             OR_SD = exp(beta * sdv),
             lo = exp((beta - 1.96 * se) * sdv),
             hi = exp((beta + 1.96 * se) * sdv),
             P = 2 * pnorm(-abs(beta / se)),
             N = nrow(data),
             sets = uniqueN(data$set_id),
             logLik = as.numeric(logLik(fit)),
             AIC = AIC(fit))
}

fit_terms <- function(features, data, label, extra = NULL) {
  rhs <- paste(c(features, extra, "n_samples_interval", "strata(set_id)"), collapse = " + ")
  fit <- clogit(as.formula(paste("outcome ~", rhs)), data = data,
                method = "efron", control = coxph.control(iter.max = 50))
  rbindlist(lapply(features, function(feature) {
    beta <- unname(coef(fit)[feature])
    se <- sqrt(vcov(fit)[feature, feature])
    sdv <- sd(data[[feature]])
    data.table(model = label,
               feature = feature,
               OR_SD = exp(beta * sdv),
               lo = exp((beta - 1.96 * se) * sdv),
               hi = exp((beta + 1.96 * se) * sdv),
               P = 2 * pnorm(-abs(beta / se)),
               N = nrow(data),
               sets = uniqueN(data$set_id),
               logLik = as.numeric(logLik(fit)),
               AIC = AIC(fit))
  }))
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
ko <- fread(KO)
marker <- fread(MARK)
g2p <- fread(G2P)
util <- fread(UTIL)
xwalk <- fread(XWALK)
dbcan <- fread(DBCAN)
setnames(dbcan, c("Substrate_high_level", "Substrate_curated", "Family", "Name", "EC_Number"))

setnames(marker, c("sequence", "16S_rRNA_Count", "metadata_NSTI"),
         c("ASV", "copy16S", "NSTI"), skip_absent = TRUE)
marker[, ASV := as.character(ASV)]
marker <- marker[, .(ASV, copy16S, NSTI)]

xwalk[, dbcan_substrate := tolower(trimws(dbcan_substrate))]
xwalk <- xwalk[include_in_primary_score == 1 & weight > 0]
stopifnot(all(unique(xwalk$primary_module) %chin% unique(g2p$primary_module)))

cat("Building column-to-module maps...\n")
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

to_norm <- merge(cols[resolved == TRUE], db_sub, by = c("family", "ec"), all.x = FALSE,
                 allow.cartesian = TRUE)
resolved_colmap <- normalize_weights(to_norm[, .(col, family, ec, primary_module, weight)], "col")

family_modules <- db_sub[, .(weight = sum(weight)), by = .(family, primary_module)]
family_modules <- normalize_weights(family_modules, "family")
family_n_modules <- family_modules[, .(n_modules = uniqueN(primary_module)), by = family]
family_modules <- merge(family_modules, family_n_modules, by = "family")

unresolved_cols <- cols[resolved == FALSE, .(col, family)]
unambig_colmap <- merge(unresolved_cols, family_modules[n_modules == 1], by = "family",
                        all.x = FALSE, allow.cartesian = TRUE)
unambig_colmap[, weight_norm := 1]
weighted_colmap <- merge(unresolved_cols, family_modules, by = "family", all.x = FALSE,
                         allow.cartesian = TRUE)
weighted_colmap[, weight_norm := weight_norm]

colmaps <- list(
  resolved_only = resolved_colmap[, .(col, primary_module, weight_norm)],
  unresolved_unambiguous = rbindlist(list(
    resolved_colmap[, .(col, primary_module, weight_norm)],
    unambig_colmap[, .(col, primary_module, weight_norm)]
  ), use.names = TRUE),
  unresolved_weighted = rbindlist(list(
    resolved_colmap[, .(col, primary_module, weight_norm)],
    weighted_colmap[, .(col, primary_module, weight_norm)]
  ), use.names = TRUE)
)

mass <- data.table(col = trait_cols, mass = sapply(trait_cols, function(z) sum(pred[[z]])))
coverage <- rbindlist(lapply(names(colmaps), function(mode) {
  mapped_cols <- unique(colmaps[[mode]]$col)
  data.table(mode = mode,
             mapped_columns = length(mapped_cols),
             mapped_mass = sum(mass[col %chin% mapped_cols, mass]),
             total_mass = sum(mass$mass),
             mapped_mass_frac = sum(mass[col %chin% mapped_cols, mass]) / sum(mass$mass))
}))
print(coverage)
fwrite(coverage, file.path(OUTDIR, "mapping_coverage_by_mode.csv"))

cat("Computing producer-side product supplies...\n")
supply_by_mode <- list()
for (mode in names(colmaps)) {
  primary <- module_scores_from_columns(pred, colmaps[[mode]], paste0("primary_", mode, "_"))
  supply_by_mode[[mode]] <- product_supply_from_modules(primary, g2p,
                                                        paste0("primary_", mode, "_"),
                                                        paste0("supply_", mode, "_"))
}

cat("Computing consumer-side product scores...\n")
consumer <- consumer_scores_from_ko(ko, util)

features <- Reduce(function(a, b) merge(a, b, by = "ASV", all = TRUE),
                   c(supply_by_mode, list(consumer)))
features[is.na(features)] <- 0
features <- merge(features, marker, by = "ASV", all.x = TRUE, sort = FALSE)

cat("Building per-stool residual-community features...\n")
x <- merge(counts[Count > 0], taxonomy, by = "ASV", all = FALSE, sort = FALSE)
x[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
x[, genus := tolower(sub("^[a-z]__", "", trimws(Genus)))]
x[, is_pseudo := grepl("proteobacteria|pseudomonadota", phylum)]
x[, is_bacteroides := !is.na(genus) & genus == "bacteroides"]

bench <- x[, .(bacteroides_reads = sum(Count[is_bacteroides]),
               residual_reads = sum(Count) - sum(Count[is_pseudo])), by = SampleID]
bench[, residual_bacteroides := fifelse(residual_reads > 0, bacteroides_reads / residual_reads, 0)]
bench[, bacteroides := log10(residual_bacteroides + EPS)]

resid <- x[is_pseudo == FALSE]
y <- merge(resid, features, by = "ASV", all.x = TRUE, sort = FALSE)
y[, assessable := !is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]
y[assessable == TRUE, a := Count / copy16S]

value_cols <- grep("^(supply_|consumer_)", names(y), value = TRUE)
for (col in value_cols) y[is.na(get(col)), (col) := 0]

products <- unique(g2p$expected_secondary_module)
sample_features <- y[assessable == TRUE, .(
  residual_weight = sum(a),
  nobact_weight = sum(a[!is_bacteroides])
), by = SampleID]
sample_features <- merge(sample_features, bench[, .(SampleID, bacteroides)], by = "SampleID", all.x = TRUE)

for (product in products) {
  consumer_col <- paste0("consumer_", product)
  product_consumer <- y[assessable == TRUE, .(
    consumer_all = sum(a * get(consumer_col)) / sum(a),
    consumer_nobact_abundance = sum(a[!is_bacteroides] * get(consumer_col)[!is_bacteroides]) / sum(a),
    consumer_nobact_density = fifelse(sum(a[!is_bacteroides]) > 0,
                                      sum(a[!is_bacteroides] * get(consumer_col)[!is_bacteroides]) / sum(a[!is_bacteroides]),
                                      0)
  ), by = SampleID]
  setnames(product_consumer,
           c("consumer_all", "consumer_nobact_abundance", "consumer_nobact_density"),
           paste0(c("consumer_all_", "consumer_nobact_abundance_", "consumer_nobact_density_"), product))
  product_consumer[[paste0("consumer_all_log10_", product)]] <- log10(product_consumer[[paste0("consumer_all_", product)]] + EPS)
  product_consumer[[paste0("consumer_nobact_abundance_log10_", product)]] <- log10(product_consumer[[paste0("consumer_nobact_abundance_", product)]] + EPS)
  product_consumer[[paste0("consumer_nobact_density_log10_", product)]] <- log10(product_consumer[[paste0("consumer_nobact_density_", product)]] + EPS)
  sample_features <- merge(sample_features, product_consumer, by = "SampleID", all.x = TRUE)
}

for (mode in names(colmaps)) {
  for (product in products) {
    supply_col <- paste0("supply_", mode, "_", product)
    if (!supply_col %chin% names(y)) next
    product_supply <- y[assessable == TRUE, .(
      supply_all = sum(a * get(supply_col)) / sum(a),
      supply_bacteroides = sum(a[is_bacteroides] * get(supply_col)[is_bacteroides]) / sum(a),
      supply_other_nonpseudo = sum(a[!is_bacteroides] * get(supply_col)[!is_bacteroides]) / sum(a)
    ), by = SampleID]
    setnames(product_supply,
             c("supply_all", "supply_bacteroides", "supply_other_nonpseudo"),
             paste0(c(paste0("supply_", mode, "_all_"),
                      paste0("supply_", mode, "_bacteroides_"),
                      paste0("supply_", mode, "_other_nonpseudo_")), product))
    sample_features <- merge(sample_features, product_supply, by = "SampleID", all.x = TRUE)
  }

  supply_cols <- paste0("supply_", mode, "_", products)
  supply_all_cols <- paste0("supply_", mode, "_all_", products)
  supply_bact_cols <- paste0("supply_", mode, "_bacteroides_", products)
  supply_other_cols <- paste0("supply_", mode, "_other_nonpseudo_", products)
  supply_all_cols <- supply_all_cols[supply_all_cols %chin% names(sample_features)]
  supply_bact_cols <- supply_bact_cols[supply_bact_cols %chin% names(sample_features)]
  supply_other_cols <- supply_other_cols[supply_other_cols %chin% names(sample_features)]
  consumer_all_cols <- paste0("consumer_all_", products)
  consumer_nobact_cols <- paste0("consumer_nobact_abundance_", products)
  consumer_all_cols <- consumer_all_cols[consumer_all_cols %chin% names(sample_features)]
  consumer_nobact_cols <- consumer_nobact_cols[consumer_nobact_cols %chin% names(sample_features)]

  sample_features[[paste0("supply_total_", mode)]] <- rowSums(sample_features[, ..supply_all_cols])
  sample_features[[paste0("supply_bacteroides_total_", mode)]] <- rowSums(sample_features[, ..supply_bact_cols])
  sample_features[[paste0("supply_other_nonpseudo_total_", mode)]] <- rowSums(sample_features[, ..supply_other_cols])
  sample_features[[paste0("consumer_total_", mode)]] <- rowSums(sample_features[, ..consumer_all_cols])
  sample_features[[paste0("consumer_nobact_total_", mode)]] <- rowSums(sample_features[, ..consumer_nobact_cols])

  supply_all <- as.matrix(sample_features[, ..supply_all_cols])
  supply_bact <- as.matrix(sample_features[, ..supply_bact_cols])
  supply_other <- as.matrix(sample_features[, ..supply_other_cols])
  consumer_all <- as.matrix(sample_features[, ..consumer_all_cols])
  consumer_nobact <- as.matrix(sample_features[, ..consumer_nobact_cols])
  gap_all <- 1 - consumer_all
  gap_all[gap_all < 0] <- 0
  gap_nobact <- 1 - consumer_nobact
  gap_nobact[gap_nobact < 0] <- 0

  sample_features[[paste0("unconsumed_all_vs_all_", mode)]] <- rowSums(supply_all * gap_all)
  sample_features[[paste0("unconsumed_all_vs_nobact_", mode)]] <- rowSums(supply_all * gap_nobact)
  sample_features[[paste0("unconsumed_bacteroides_vs_nobact_", mode)]] <- rowSums(supply_bact * gap_nobact)
  sample_features[[paste0("unconsumed_other_vs_nobact_", mode)]] <- rowSums(supply_other * gap_nobact)
  for (j in seq_along(products)) {
    product <- products[j]
    sample_features[[paste0("unconsumed_all_vs_nobact_", mode, "_", product)]] <- supply_all[, j] * gap_nobact[, j]
    sample_features[[paste0("unconsumed_bacteroides_vs_nobact_", mode, "_", product)]] <- supply_bact[, j] * gap_nobact[, j]
    sample_features[[paste0("unconsumed_other_vs_nobact_", mode, "_", product)]] <- supply_other[, j] * gap_nobact[, j]
    sample_features[[paste0("supply_", mode, "_bacteroides_log10_", product)]] <- log10(supply_bact[, j] + EPS)
    sample_features[[paste0("supply_", mode, "_other_nonpseudo_log10_", product)]] <- log10(supply_other[, j] + EPS)
    sample_features[[paste0("unconsumed_bacteroides_vs_nobact_log10_", mode, "_", product)]] <- log10(supply_bact[, j] * gap_nobact[, j] + EPS)
    sample_features[[paste0("unconsumed_other_vs_nobact_log10_", mode, "_", product)]] <- log10(supply_other[, j] * gap_nobact[, j] + EPS)
  }
  sample_features[[paste0("supply_weighted_consumer_match_nobact_", mode)]] <- rowSums(supply_all * consumer_nobact) /
    pmax(sample_features[[paste0("supply_total_", mode)]], EPS)

  sample_features[[paste0("balance_log10_", mode)]] <- log10((sample_features[[paste0("supply_total_", mode)]] + EPS) /
                                                               (sample_features[[paste0("consumer_total_", mode)]] + EPS))
  sample_features[[paste0("balance_nobact_log10_", mode)]] <- log10((sample_features[[paste0("supply_total_", mode)]] + EPS) /
                                                                      (sample_features[[paste0("consumer_nobact_total_", mode)]] + EPS))
  sample_features[[paste0("supply_log10_", mode)]] <- log10(sample_features[[paste0("supply_total_", mode)]] + EPS)
  sample_features[[paste0("supply_bacteroides_log10_", mode)]] <- log10(sample_features[[paste0("supply_bacteroides_total_", mode)]] + EPS)
  sample_features[[paste0("supply_other_nonpseudo_log10_", mode)]] <- log10(sample_features[[paste0("supply_other_nonpseudo_total_", mode)]] + EPS)
  sample_features[[paste0("consumer_log10_", mode)]] <- log10(sample_features[[paste0("consumer_total_", mode)]] + EPS)
  sample_features[[paste0("consumer_nobact_log10_", mode)]] <- log10(sample_features[[paste0("consumer_nobact_total_", mode)]] + EPS)
  sample_features[[paste0("unconsumed_all_vs_nobact_log10_", mode)]] <- log10(sample_features[[paste0("unconsumed_all_vs_nobact_", mode)]] + EPS)
  sample_features[[paste0("unconsumed_bacteroides_vs_nobact_log10_", mode)]] <- log10(sample_features[[paste0("unconsumed_bacteroides_vs_nobact_", mode)]] + EPS)
  sample_features[[paste0("unconsumed_other_vs_nobact_log10_", mode)]] <- log10(sample_features[[paste0("unconsumed_other_vs_nobact_", mode)]] + EPS)
}

feature_cols <- c("bacteroides", unlist(lapply(names(colmaps), function(mode) {
  paste0(c("balance_log10_", "balance_nobact_log10_",
           "supply_log10_", "supply_bacteroides_log10_", "supply_other_nonpseudo_log10_",
           "consumer_log10_", "consumer_nobact_log10_",
           "unconsumed_all_vs_nobact_log10_",
           "unconsumed_bacteroides_vs_nobact_log10_",
           "unconsumed_other_vs_nobact_log10_",
           "supply_weighted_consumer_match_nobact_"), mode)
})))
product_feature_cols <- unlist(lapply(products, function(product) {
  c(paste0("supply_unresolved_weighted_bacteroides_log10_", product),
    paste0("supply_unresolved_weighted_other_nonpseudo_log10_", product),
    paste0("unconsumed_bacteroides_vs_nobact_log10_unresolved_weighted_", product),
    paste0("unconsumed_other_vs_nobact_log10_unresolved_weighted_", product),
    paste0("consumer_nobact_abundance_log10_", product))
}))
feature_cols <- c(feature_cols, product_feature_cols[product_feature_cols %chin% names(sample_features)])
md <- summarize_history(sample_features, membership, matched, feature_cols)
cat(sprintf("Model rows retained: %d / %d | matched sets: %d\n", nrow(md), nrow(matched), uniqueN(md$set_id)))

cat("Fitting Figure 1E models...\n")
results <- rbindlist(lapply(names(colmaps), function(mode) {
  balance <- paste0("balance_log10_", mode)
  balance_nobact <- paste0("balance_nobact_log10_", mode)
  supply <- paste0("supply_log10_", mode)
  supply_bact <- paste0("supply_bacteroides_log10_", mode)
  supply_other <- paste0("supply_other_nonpseudo_log10_", mode)
  consumer <- paste0("consumer_log10_", mode)
  consumer_nobact <- paste0("consumer_nobact_log10_", mode)
  unconsumed_all <- paste0("unconsumed_all_vs_nobact_log10_", mode)
  unconsumed_bact <- paste0("unconsumed_bacteroides_vs_nobact_log10_", mode)
  unconsumed_other <- paste0("unconsumed_other_vs_nobact_log10_", mode)
  match_nobact <- paste0("supply_weighted_consumer_match_nobact_", mode)
  rbindlist(list(
    fit_one(balance, md, paste0(mode, ": supply/consumer balance")),
    fit_one(balance_nobact, md, paste0(mode, ": supply/non-Bacteroides-consumer balance")),
    fit_one(supply, md, paste0(mode, ": producer supply")),
    fit_one(supply_bact, md, paste0(mode, ": Bacteroides producer supply")),
    fit_one(supply_other, md, paste0(mode, ": other-residual producer supply")),
    fit_one(consumer, md, paste0(mode, ": consumer capacity")),
    fit_one(consumer_nobact, md, paste0(mode, ": non-Bacteroides consumer capacity")),
    fit_one(unconsumed_all, md, paste0(mode, ": product-matched unconsumed supply vs non-Bacteroides consumers")),
    fit_one(match_nobact, md, paste0(mode, ": supply-weighted non-Bacteroides consumer match")),
    fit_one(balance, md, paste0(mode, ": balance adj. Bacteroides"), extra = "bacteroides")
    ,fit_one(unconsumed_all, md, paste0(mode, ": product-matched unconsumed supply adj. Bacteroides"), extra = "bacteroides")
    ,fit_terms(c(unconsumed_bact, unconsumed_other, consumer_nobact), md,
               paste0(mode, ": taxonomy-partitioned product-matched model"))
    ,fit_terms(c(unconsumed_bact, unconsumed_other, consumer_nobact), md,
               paste0(mode, ": taxonomy-partitioned product-matched model adj. Bacteroides"),
               extra = "bacteroides")
  ))
}))
print(results, digits = 4)

fit_one_safe <- function(feature, data, label, product, extra = NULL) {
  if (!feature %chin% names(data) || sd(data[[feature]], na.rm = TRUE) == 0) {
    return(data.table(product = product, model = label, feature = feature,
                      OR_SD = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_,
                      N = nrow(data), sets = uniqueN(data$set_id), logLik = NA_real_, AIC = NA_real_))
  }
  out <- tryCatch(
    fit_one(feature, data, label, extra = extra),
    error = function(e) data.table(model = label, feature = feature,
                                   OR_SD = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_,
                                   N = nrow(data), sets = uniqueN(data$set_id), logLik = NA_real_, AIC = NA_real_)
  )
  out[, product := product]
  setcolorder(out, c("product", setdiff(names(out), "product")))
  out[]
}

fit_terms_safe <- function(features, data, label, product, extra = NULL) {
  keep <- features[features %chin% names(data) & sapply(features, function(z) sd(data[[z]], na.rm = TRUE) > 0)]
  if (length(keep) == 0) {
    return(data.table(product = product, model = label, feature = features,
                      OR_SD = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_,
                      N = nrow(data), sets = uniqueN(data$set_id), logLik = NA_real_, AIC = NA_real_))
  }
  out <- tryCatch(
    fit_terms(keep, data, label, extra = extra),
    error = function(e) data.table(model = label, feature = keep,
                                   OR_SD = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_,
                                   N = nrow(data), sets = uniqueN(data$set_id), logLik = NA_real_, AIC = NA_real_)
  )
  out[, product := product]
  setcolorder(out, c("product", setdiff(names(out), "product")))
  out[]
}

cat("\nFitting product-level source-decomposition models for unresolved_weighted mode...\n")
product_results <- rbindlist(lapply(products, function(product) {
  supply_bact <- paste0("supply_unresolved_weighted_bacteroides_log10_", product)
  supply_other <- paste0("supply_unresolved_weighted_other_nonpseudo_log10_", product)
  unconsumed_bact <- paste0("unconsumed_bacteroides_vs_nobact_log10_unresolved_weighted_", product)
  unconsumed_other <- paste0("unconsumed_other_vs_nobact_log10_unresolved_weighted_", product)
  consumer_product <- paste0("consumer_nobact_abundance_log10_", product)
  rbindlist(list(
    fit_one_safe(supply_bact, md, "Bacteroides product supply", product),
    fit_one_safe(supply_other, md, "other-residual product supply", product),
    fit_one_safe(unconsumed_bact, md, "Bacteroides product-matched unconsumed supply", product),
    fit_one_safe(unconsumed_other, md, "other-residual product-matched unconsumed supply", product),
    fit_one_safe(consumer_product, md, "non-Bacteroides product consumer capacity", product),
    fit_terms_safe(c(unconsumed_bact, unconsumed_other, consumer_product), md,
                   "joint product-specific source model", product),
    fit_terms_safe(c(unconsumed_bact, unconsumed_other, consumer_product), md,
                   "joint product-specific source model adj. Bacteroides", product,
                   extra = "bacteroides")
  ), fill = TRUE)
}), fill = TRUE)
print(product_results[order(P)][1:min(.N, 20)], digits = 4)

cors <- cor(md[, ..feature_cols], use = "pairwise.complete.obs")
print(round(cors, 3))

fwrite(results, file.path(OUTDIR, "fig1e_level3_metabolic_contrast_results.csv"))
fwrite(product_results, file.path(OUTDIR, "fig1e_level3_product_source_results.csv"))
fwrite(md, file.path(OUTDIR, "fig1e_level3_model_data.csv"))
fwrite(as.data.table(cors, keep.rownames = "feature"), file.path(OUTDIR, "fig1e_level3_feature_correlations.csv"))
cat(sprintf("Wrote %s\n", file.path(OUTDIR, "fig1e_level3_metabolic_contrast_results.csv")))
