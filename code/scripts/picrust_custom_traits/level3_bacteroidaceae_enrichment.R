#!/usr/bin/env Rscript
# Outcome-independent enrichment scan comparing predicted substrate/function
# potential in Bacteroidaceae ASVs versus other residual non-Pseudomonadota ASVs,
# followed by Figure 1E tests of enriched signatures.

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
FULL_TAX <- "data/tblASVtaxonomy_silva132_v4v5_filter.csv"
OUTDIR   <- "analyses/picrust_custom_traits/level3_metabolic_contrast"
NSTI_MAX <- 2
EPS <- 1e-6
FDR_CUTOFF <- 0.10
MIN_SOURCE_PREVALENCE <- 0.05
MIN_OTHER_PREVALENCE <- 0.05
MIN_NONZERO_HISTORIES <- 50
SIG_Q <- 0.05  # cutoff for the compositional/two-part significant-hits summary table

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

fit_one <- function(feature, data, label) {
  if (!feature %chin% names(data) || sd(data[[feature]], na.rm = TRUE) == 0) {
    return(data.table(signature = label, feature = feature, OR_SD = NA_real_, lo = NA_real_, hi = NA_real_,
                      P = NA_real_, N = nrow(data), sets = uniqueN(data$set_id)))
  }
  fit <- clogit(as.formula(paste("outcome ~", feature, "+ n_samples_interval + strata(set_id)")),
                data = data, method = "efron", control = coxph.control(iter.max = 50))
  beta <- unname(coef(fit)[feature])
  se <- sqrt(vcov(fit)[feature, feature])
  sdv <- sd(data[[feature]])
  data.table(signature = label, feature = feature,
             OR_SD = exp(beta * sdv),
             lo = exp((beta - 1.96 * se) * sdv),
             hi = exp((beta + 1.96 * se) * sdv),
             P = 2 * pnorm(-abs(beta / se)),
             N = nrow(data), sets = uniqueN(data$set_id),
             logLik = as.numeric(logLik(fit)), AIC = AIC(fit))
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

taxonomy[, phylum := tolower(sub("^[a-z]__", "", trimws(Phylum)))]
taxonomy[, genus := tolower(sub("^[a-z]__", "", trimws(Genus)))]
full_tax[, family_full := tolower(sub("^[a-z]__", "", trimws(Family)))]
full_tax[, genus_full := tolower(sub("^[a-z]__", "", trimws(Genus)))]
taxonomy <- merge(taxonomy, full_tax[, .(ASV, family_full, genus_full)], by = "ASV", all.x = TRUE)
taxonomy[, is_bacteroidaceae := family_full == "bacteroidaceae"]
taxonomy[, is_pseudo := grepl("proteobacteria|pseudomonadota", phylum)]
cat(sprintf("Full taxonomy matches: %d / %d | Bacteroidaceae ASVs: %d | non-Bacteroides Bacteroidaceae ASVs: %d\n",
            taxonomy[!is.na(family_full), uniqueN(ASV)], uniqueN(taxonomy$ASV),
            taxonomy[is_bacteroidaceae == TRUE, uniqueN(ASV)],
            taxonomy[is_bacteroidaceae == TRUE & genus != "bacteroides", uniqueN(ASV)]))

xwalk[, dbcan_substrate := tolower(trimws(dbcan_substrate))]
xwalk <- xwalk[include_in_primary_score == 1 & weight > 0]
trait_cols <- setdiff(names(pred), "sequence")
cols <- data.table(col = trait_cols)
cols[, family := sub("_.*$", "", col)]
cols[, ec := sub("^[^_]*_", "", col)]
cols[, resolved := ec != "unresolved"]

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
substrate_colmap <- resolved_map[, .(weight = sum(weight_norm)), by = .(col, dbcan_substrate)]
substrate_colmap <- normalize_weights(substrate_colmap, "col")
substrates <- sort(unique(substrate_colmap$dbcan_substrate))
function_map <- unique(resolved_map[, .(col, family, ec, primary_module, dbcan_substrate,
                                       substrate_curated, enzyme_name)])
functions <- sort(unique(function_map$col))

cat(sprintf("Enrichment feature space: %d substrates | %d Family_EC functions\n", length(substrates), length(functions)))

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
asv_features <- merge(asv_features, taxonomy[, .(ASV, is_bacteroidaceae, is_pseudo)], by = "ASV", all.x = TRUE)
asv_features <- asv_features[is_pseudo == FALSE & !is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]

# Per-ASV total predicted secreted digestive CAZyme burden (all 540 raw trait
# columns), used to express each substrate/function score as a compositional
# share rather than a raw count -- removes the "bigger CAZyme genome scores
# higher on everything" confound from the enrichment comparison.
asv_total_dt <- pred[, c(list(ASV = as.character(sequence)), list(asv_total = rowSums(.SD))), .SDcols = trait_cols]
asv_features <- merge(asv_features, asv_total_dt, by = "ASV", all.x = TRUE, sort = FALSE)
raw_feature_cols <- grep("^(substrate_|function_)", names(asv_features), value = TRUE)
for (col in raw_feature_cols) {
  asv_features[[paste0("comp_", col)]] <- fifelse(asv_features$asv_total > 0, asv_features[[col]] / asv_features$asv_total, NA_real_)
}

scan_feature <- function(feature, level, id, metadata) {
  source_vals <- asv_features[is_bacteroidaceae == TRUE, get(feature)]
  other_vals <- asv_features[is_bacteroidaceae == FALSE, get(feature)]
  p <- tryCatch(wilcox.test(source_vals, other_vals, exact = FALSE)$p.value, error = function(e) NA_real_)
  out <- data.table(level = level, id = id, feature = feature,
                    n_source = length(source_vals), n_other = length(other_vals),
                    mean_source = mean(source_vals), mean_other = mean(other_vals),
                    median_source = median(source_vals), median_other = median(other_vals),
                    prevalence_source = mean(source_vals > 0), prevalence_other = mean(other_vals > 0),
                    log2_mean_ratio = log2((mean(source_vals) + EPS) / (mean(other_vals) + EPS)),
                    P_enrichment = p)
  merge(out, metadata, by = c("level", "id"), all.x = TRUE, sort = FALSE)
}

substrate_meta <- data.table(level = "dbcan_substrate", id = substrates)
substrate_enrichment <- rbindlist(lapply(substrates, function(substrate) {
  scan_feature(paste0("substrate_", make.names(substrate)), "dbcan_substrate", substrate, substrate_meta)
}), fill = TRUE)

function_meta <- function_map[, .(
  level = "Family_EC",
  family = first(family),
  ec = first(ec),
  primary_modules = paste(sort(unique(primary_module)), collapse = ";"),
  dbcan_substrates = paste(sort(unique(dbcan_substrate)), collapse = ";"),
  substrate_curated = paste(sort(unique(substrate_curated)), collapse = "; "),
  enzyme_name = paste(sort(unique(enzyme_name)), collapse = "; ")
), by = .(id = col)]
function_enrichment <- rbindlist(lapply(functions, function(func) {
  scan_feature(paste0("function_", make.names(func)), "Family_EC", func, function_meta)
}), fill = TRUE)

enrichment <- rbindlist(list(substrate_enrichment, function_enrichment), fill = TRUE)
enrichment[, q_enrichment := p.adjust(P_enrichment, method = "BH"), by = level]
enrichment[, enrichment_direction := fifelse(q_enrichment < FDR_CUTOFF & log2_mean_ratio > 0, "Bacteroidaceae_enriched",
                                             fifelse(q_enrichment < FDR_CUTOFF & log2_mean_ratio < 0, "Other_enriched", "not_FDR_significant"))]

# Test 2: compositional enrichment -- same Wilcoxon comparison, but on each
# ASV's substrate/function score expressed as a share of its own total
# predicted CAZyme burden (comp_* columns), so a difference in mean genome
# CAZyme content between the two guilds cannot by itself drive a hit.
scan_compositional <- function(feature, level, id, metadata) {
  comp_feature <- paste0("comp_", feature)
  sv <- asv_features[is_bacteroidaceae == TRUE & !is.na(get(comp_feature)), get(comp_feature)]
  ov <- asv_features[is_bacteroidaceae == FALSE & !is.na(get(comp_feature)), get(comp_feature)]
  p <- tryCatch(wilcox.test(sv, ov, exact = FALSE)$p.value, error = function(e) NA_real_)
  out <- data.table(level = level, id = id, feature = feature,
                    n_source_comp = length(sv), n_other_comp = length(ov),
                    mean_source_comp = mean(sv), mean_other_comp = mean(ov),
                    log2_mean_ratio_comp = log2((mean(sv) + EPS) / (mean(ov) + EPS)),
                    P_compositional = p)
  merge(out, metadata, by = c("level", "id"), all.x = TRUE, sort = FALSE)
}

# Test 3: two-part test -- combines a prevalence test (Fisher's exact, on
# presence/absence) with a magnitude test (Wilcoxon, on nonzero values only),
# via Fisher's method for combining independent p-values. This targets
# substrates/functions whose guild difference is mostly a presence/absence
# effect (many ASVs at exactly zero), which dilutes an all-values Wilcoxon.
combine_fisher_p <- function(pvals) {
  pvals <- pvals[!is.na(pvals)]
  if (length(pvals) == 0) return(NA_real_)
  pvals <- pmax(pvals, 1e-300)
  pchisq(-2 * sum(log(pvals)), df = 2 * length(pvals), lower.tail = FALSE)
}

scan_two_part <- function(feature, level, id, metadata) {
  sv <- asv_features[is_bacteroidaceae == TRUE, get(feature)]
  ov <- asv_features[is_bacteroidaceae == FALSE, get(feature)]
  pres_s <- sv > 0
  pres_o <- ov > 0
  tab <- matrix(c(sum(pres_s), sum(!pres_s), sum(pres_o), sum(!pres_o)), nrow = 2)
  p_prev <- tryCatch(fisher.test(tab)$p.value, error = function(e) NA_real_)
  nz_s <- sv[pres_s]; nz_o <- ov[pres_o]
  p_mag <- if (length(nz_s) >= 2 && length(nz_o) >= 2) {
    tryCatch(wilcox.test(nz_s, nz_o, exact = FALSE)$p.value, error = function(e) NA_real_)
  } else NA_real_
  out <- data.table(level = level, id = id, feature = feature,
                    prevalence_source = mean(pres_s), prevalence_other = mean(pres_o),
                    P_prevalence = p_prev,
                    n_nonzero_source = length(nz_s), n_nonzero_other = length(nz_o),
                    mean_nonzero_source = if (length(nz_s)) mean(nz_s) else NA_real_,
                    mean_nonzero_other = if (length(nz_o)) mean(nz_o) else NA_real_,
                    P_magnitude = p_mag,
                    P_two_part = combine_fisher_p(c(p_prev, p_mag)))
  merge(out, metadata, by = c("level", "id"), all.x = TRUE, sort = FALSE)
}

substrate_compositional <- rbindlist(lapply(substrates, function(s) {
  scan_compositional(paste0("substrate_", make.names(s)), "dbcan_substrate", s, substrate_meta)
}), fill = TRUE)
function_compositional <- rbindlist(lapply(functions, function(f) {
  scan_compositional(paste0("function_", make.names(f)), "Family_EC", f, function_meta)
}), fill = TRUE)
compositional <- rbindlist(list(substrate_compositional, function_compositional), fill = TRUE)
compositional[, q_compositional := p.adjust(P_compositional, method = "BH"), by = level]

substrate_two_part <- rbindlist(lapply(substrates, function(s) {
  scan_two_part(paste0("substrate_", make.names(s)), "dbcan_substrate", s, substrate_meta)
}), fill = TRUE)
function_two_part <- rbindlist(lapply(functions, function(f) {
  scan_two_part(paste0("function_", make.names(f)), "Family_EC", f, function_meta)
}), fill = TRUE)
two_part <- rbindlist(list(substrate_two_part, function_two_part), fill = TRUE)
two_part[, q_two_part := p.adjust(P_two_part, method = "BH"), by = level]

id_cols <- c("level", "id", "feature")
enrichment <- merge(enrichment, compositional[, c(id_cols, "n_source_comp", "n_other_comp", "mean_source_comp",
                                                  "mean_other_comp", "log2_mean_ratio_comp", "P_compositional", "q_compositional"), with = FALSE],
                    by = id_cols, all.x = TRUE, sort = FALSE)
enrichment <- merge(enrichment, two_part[, c(id_cols, "P_prevalence", "n_nonzero_source", "n_nonzero_other",
                                            "mean_nonzero_source", "mean_nonzero_other", "P_magnitude",
                                            "P_two_part", "q_two_part"), with = FALSE],
                    by = id_cols, all.x = TRUE, sort = FALSE)
fwrite(enrichment, file.path(OUTDIR, "fig1e_level3_bacteroidaceae_vs_other_enrichment.csv"))

# Significant substrate hits (q<0.05) for the two new tests, ranked by
# significance and by each test's own effect-size proxy (log2 mean ratio of
# compositional shares for the compositional test; log2 ratio of raw means,
# which reflects the combined prevalence+magnitude difference, for the
# two-part test).
sig_compositional <- enrichment[level == "dbcan_substrate" & q_compositional < SIG_Q,
                                .(test = "compositional", id, q = q_compositional,
                                  effect_size = log2_mean_ratio_comp, P = P_compositional)]
sig_two_part <- enrichment[level == "dbcan_substrate" & q_two_part < SIG_Q,
                           .(test = "two_part", id, q = q_two_part,
                             effect_size = log2_mean_ratio, P = P_two_part)]
sig_substrate_hits <- rbindlist(list(sig_compositional, sig_two_part))
sig_substrate_hits[, abs_effect_size := abs(effect_size)]
setorder(sig_substrate_hits, test, q, -abs_effect_size)
sig_substrate_hits[, abs_effect_size := NULL]
fwrite(sig_substrate_hits, file.path(OUTDIR, "fig1e_level3_significant_substrate_hits_q05.csv"))
cat(sprintf("\nSignificant (q<%.2f) substrate hits -- compositional: %d, two-part: %d\n",
            SIG_Q, nrow(sig_compositional), nrow(sig_two_part)))
print(sig_substrate_hits, digits = 4)

cat("\nTop Bacteroidaceae-enriched features by FDR:\n")
print(enrichment[enrichment_direction == "Bacteroidaceae_enriched"][order(q_enrichment)][1:min(.N, 20)], digits = 4)
cat("\nTop other-enriched features by FDR:\n")
print(enrichment[enrichment_direction == "Other_enriched"][order(q_enrichment)][1:min(.N, 20)], digits = 4)

# Build signatures from FDR-enriched features.
selected <- enrichment[q_enrichment < FDR_CUTOFF &
                         ((log2_mean_ratio > 0 & prevalence_source >= MIN_SOURCE_PREVALENCE) |
                            (log2_mean_ratio < 0 & prevalence_other >= MIN_OTHER_PREVALENCE))]
cat(sprintf("\nSelected FDR<%.2f features for signatures: %d\n", FDR_CUTOFF, nrow(selected)))

selected_groups <- list(
  substrate_bacteroidaceae_enriched = selected[level == "dbcan_substrate" & log2_mean_ratio > 0, feature],
  substrate_other_enriched = selected[level == "dbcan_substrate" & log2_mean_ratio < 0, feature],
  function_bacteroidaceae_enriched = selected[level == "Family_EC" & log2_mean_ratio > 0, feature],
  function_other_enriched = selected[level == "Family_EC" & log2_mean_ratio < 0, feature]
)

x <- merge(counts[Count > 0], taxonomy[, .(ASV, is_bacteroidaceae, is_pseudo)], by = "ASV", all = FALSE, sort = FALSE)
x <- merge(x[is_pseudo == FALSE], asv_features[, c("ASV", "copy16S", "NSTI", names(asv_features)[grepl("^(substrate_|function_)", names(asv_features))]), with = FALSE],
           by = "ASV", all.x = TRUE, sort = FALSE)
x[, assessable := !is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]
x[assessable == TRUE, a := Count / copy16S]
feature_base_cols <- grep("^(substrate_|function_)", names(x), value = TRUE)
for (col in feature_base_cols) x[is.na(get(col)), (col) := 0]

sample_signatures <- x[assessable == TRUE, .(residual_weight = sum(a)), by = SampleID]
for (group_name in names(selected_groups)) {
  group_cols <- selected_groups[[group_name]]
  group_cols <- group_cols[group_cols %chin% names(x)]
  if (length(group_cols) == 0) next
  tmp <- x[assessable == TRUE, {
    total_score <- rowSums(.SD)
    .(source = sum(a[is_bacteroidaceae] * total_score[is_bacteroidaceae]) / sum(a),
      other = sum(a[!is_bacteroidaceae] * total_score[!is_bacteroidaceae]) / sum(a),
      all = sum(a * total_score) / sum(a))
  }, by = SampleID, .SDcols = group_cols]
  setnames(tmp, c("source", "other", "all"), paste0(c("source_", "other_", "all_"), group_name))
  for (prefix in c("source_", "other_", "all_")) {
    raw_col <- paste0(prefix, group_name)
    tmp[[paste0(raw_col, "_log10")]] <- log10(tmp[[raw_col]] + EPS)
  }
  sample_signatures <- merge(sample_signatures, tmp[, c("SampleID", grep(paste0("^.*", group_name, "_log10$"), names(tmp), value = TRUE)), with = FALSE],
                             by = "SampleID", all.x = TRUE)
}

signature_cols <- grep("_log10$", names(sample_signatures), value = TRUE)
md <- summarize_history(sample_signatures, membership, matched, signature_cols)
cat(sprintf("Signature model rows retained: %d / %d | matched sets: %d\n", nrow(md), nrow(matched), uniqueN(md$set_id)))
signature_results <- rbindlist(lapply(signature_cols, function(feature) fit_one(feature, md, sub("_log10$", "", feature))), fill = TRUE)
signature_results[, q_signature := p.adjust(P, method = "BH")]
fwrite(signature_results, file.path(OUTDIR, "fig1e_level3_enriched_signature_results.csv"))
fwrite(md, file.path(OUTDIR, "fig1e_level3_enriched_signature_model_data.csv"))

# Add FDR to prior outcome drilldown tables if present.
for (path in c(file.path(OUTDIR, "fig1e_level3_dbcan_substrate_source_results.csv"),
              file.path(OUTDIR, "fig1e_level3_family_ec_source_results.csv"))) {
  if (file.exists(path)) {
    dt <- fread(path)
    dt[, q_outcome := p.adjust(P, method = "BH"), by = .(level, grepl("^source_", feature))]
    fwrite(dt, sub("\\.csv$", "_with_fdr.csv", path))
  }
}

cat("\nSignature outcome results:\n")
print(signature_results[order(P)], digits = 4)
cat(sprintf("\nWrote %s and %s\n",
            file.path(OUTDIR, "fig1e_level3_bacteroidaceae_vs_other_enrichment.csv"),
            file.path(OUTDIR, "fig1e_level3_enriched_signature_results.csv")))
