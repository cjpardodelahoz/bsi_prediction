#!/usr/bin/env Rscript
# Identify taxa that contribute pectin and host-glycan degradation potential
# in the Figure 1E residual-community samples. Bacteroidaceae/Bacteroides ASVs
# are collapsed into one contributor group for comparison against the other
# taxa.

suppressPackageStartupMessages({
  library(data.table)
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
FOCUS_SUBSTRATES <- c("pectin", "host glycan")

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

split_substrates <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("\\s*,\\s*", ";", x)
  x <- gsub("\\s+and\\s+", ";", x)
  tokens <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  tokens[nzchar(tokens)]
}

normalize_weights <- function(dt, by_cols) {
  dt[, "raw_weight" := fifelse(is.na(get("weight")), 0, get("weight"))]
  dt <- dt[get("raw_weight") > 0]
  dt[, "weight_norm" := get("raw_weight") / sum(get("raw_weight")), by = by_cols]
  dt[]
}

clean_taxon <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^[a-z]__", "", x)
  fifelse(is.na(x) | !nzchar(x), "Unclassified", x)
}

cat("Reading inputs...\n")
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

for (col in intersect(c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), names(taxonomy))) {
  taxonomy[, (col) := clean_taxon(get(col))]
}
for (col in intersect(c("Phylum", "Class", "Order", "Family", "Genus", "Species"), names(full_tax))) {
  full_tax[, (paste0(tolower(col), "_full")) := clean_taxon(get(col))]
}
for (col in c("phylum_full", "class_full", "order_full", "family_full", "genus_full", "species_full")) {
  if (!col %chin% names(full_tax)) full_tax[, (col) := "Unclassified"]
}
for (col in c("Phylum", "Class", "Order", "Family", "Genus", "Species")) {
  if (!col %chin% names(taxonomy)) taxonomy[, (col) := "Unclassified"]
}

taxonomy <- merge(taxonomy,
                  full_tax[, .(ASV, phylum_full, class_full, order_full, family_full, genus_full, species_full)],
                  by = "ASV", all.x = TRUE, sort = FALSE)
taxonomy[Phylum == "Unclassified" & phylum_full != "Unclassified", Phylum := phylum_full]
taxonomy[Class == "Unclassified" & class_full != "Unclassified", Class := class_full]
taxonomy[Order == "Unclassified" & order_full != "Unclassified", Order := order_full]
taxonomy[Family == "Unclassified" & family_full != "Unclassified", Family := family_full]
taxonomy[Genus == "Unclassified" & genus_full != "Unclassified", Genus := genus_full]
taxonomy[Species == "Unclassified" & species_full != "Unclassified", Species := species_full]
taxonomy[, `:=`(family_full = Family, genus_full = Genus, species_full = Species)]
taxonomy[, phylum_clean := tolower(Phylum)]
taxonomy[, family_clean := tolower(family_full)]
taxonomy[, genus_clean := tolower(genus_full)]
taxonomy[, is_bacteroidaceae := family_clean == "bacteroidaceae" | genus_clean == "bacteroides"]
taxonomy[, is_pseudomonadota := grepl("proteobacteria|pseudomonadota", phylum_clean)]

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
db_sub <- merge(db_sub, xwalk[, .(dbcan_substrate, weight)],
                by = "dbcan_substrate", all.x = FALSE, allow.cartesian = TRUE)
resolved_map <- merge(cols[resolved == TRUE], db_sub, by = c("family", "ec"),
                      all.x = FALSE, allow.cartesian = TRUE)
resolved_map <- normalize_weights(resolved_map[, .(col, family, ec, dbcan_substrate, weight)], "col")
substrate_colmap <- resolved_map[, .(weight = sum(weight_norm)), by = .(col, dbcan_substrate)]
substrate_colmap <- normalize_weights(substrate_colmap, "col")
stopifnot(all(FOCUS_SUBSTRATES %chin% substrate_colmap$dbcan_substrate))

cat("Building per-ASV substrate scores...\n")
asv_features <- pred[, .(ASV = as.character(sequence))]
for (substrate in FOCUS_SUBSTRATES) {
  m <- substrate_colmap[dbcan_substrate == substrate]
  substrate_cols <- m$col
  mat <- as.matrix(pred[, ..substrate_cols])
  storage.mode(mat) <- "numeric"
  asv_features[[paste0("substrate_", make.names(substrate))]] <- as.numeric(mat %*% m$weight_norm)
}
asv_features <- merge(asv_features, marker, by = "ASV", all.x = TRUE, sort = FALSE)
asv_features <- merge(asv_features,
                      taxonomy[, .(ASV, Phylum, Class, Order, Family = family_full,
                                    Genus = genus_full, Species = species_full,
                                    is_bacteroidaceae, is_pseudomonadota)],
                      by = "ASV", all.x = TRUE, sort = FALSE)
asv_features[, assessable := !is.na(copy16S) & !is.na(NSTI) & NSTI <= NSTI_MAX]

feature_cols <- paste0("substrate_", make.names(FOCUS_SUBSTRATES))
asv_long <- melt(asv_features[assessable == TRUE],
                 id.vars = c("ASV", "Phylum", "Class", "Order", "Family", "Genus", "Species",
                             "is_bacteroidaceae", "is_pseudomonadota", "copy16S", "NSTI"),
                 measure.vars = feature_cols,
                 variable.name = "feature", value.name = "asv_score")
asv_long[, substrate := FOCUS_SUBSTRATES[match(feature, feature_cols)]]
asv_long[is.na(asv_score), asv_score := 0]
asv_long <- asv_long[asv_score > 0]

cat("Combining ASV scores with observed stool counts...\n")
x <- merge(counts[Count > 0],
           asv_features[, c("ASV", "copy16S", "NSTI", "assessable", "is_bacteroidaceae", "is_pseudomonadota", feature_cols), with = FALSE],
           by = "ASV", all.x = FALSE, sort = FALSE)
x <- merge(x, taxonomy[, .(ASV, Phylum, Class, Order, Family = family_full,
                           Genus = genus_full, Species = species_full)],
           by = "ASV", all.x = TRUE, sort = FALSE)
x <- x[assessable == TRUE]
x[, abundance_16s_corrected := Count / copy16S]

sample_totals <- counts[Count > 0, .(sample_reads = sum(Count)), by = SampleID]
residual_totals <- merge(counts[Count > 0], taxonomy[, .(ASV, phylum_clean)], by = "ASV", all.x = TRUE)[
  !grepl("proteobacteria|pseudomonadota", phylum_clean), .(residual_reads = sum(Count)), by = SampleID]
x <- merge(x, sample_totals, by = "SampleID", all.x = TRUE, sort = FALSE)
x <- merge(x, residual_totals, by = "SampleID", all.x = TRUE, sort = FALSE)
x[, read_fraction_sample := Count / sample_reads]
x[, read_fraction_residual := fifelse(residual_reads > 0, Count / residual_reads, NA_real_)]

contrib_long <- melt(x,
                     id.vars = c("SampleID", "ASV", "Phylum", "Class", "Order", "Family", "Genus", "Species",
                                 "is_bacteroidaceae", "is_pseudomonadota", "Count", "copy16S", "NSTI",
                                 "abundance_16s_corrected", "read_fraction_sample", "read_fraction_residual"),
                     measure.vars = feature_cols,
                     variable.name = "feature", value.name = "asv_score")
contrib_long[, substrate := FOCUS_SUBSTRATES[match(feature, feature_cols)]]
contrib_long[is.na(asv_score), asv_score := 0]
contrib_long[, contribution := abundance_16s_corrected * asv_score]
contrib_long <- contrib_long[contribution > 0]
contrib_long[, contributor_group := fifelse(is_bacteroidaceae == TRUE, "Bacteroidaceae", "other")]
contrib_long[, contributor_phylum := fifelse(is_bacteroidaceae == TRUE, "Bacteroidota", Phylum)]
contrib_long[, contributor_class := fifelse(is_bacteroidaceae == TRUE, "Bacteroidia", Class)]
contrib_long[, contributor_order := fifelse(is_bacteroidaceae == TRUE, "Bacteroidales", Order)]
contrib_long[, contributor_family := fifelse(is_bacteroidaceae == TRUE, "Bacteroidaceae", Family)]
contrib_long[, contributor_genus := fifelse(is_bacteroidaceae == TRUE, "all Bacteroidaceae", Genus)]

total_contrib <- contrib_long[, .(total_contribution_all_assessable = sum(contribution)), by = substrate]
bacteroidaceae_contrib <- contrib_long[is_bacteroidaceae == TRUE,
                                       .(bacteroidaceae_contribution = sum(contribution)), by = substrate]
other_contrib <- contrib_long[is_bacteroidaceae == FALSE,
                              .(non_bacteroidaceae_contribution = sum(contribution)), by = substrate]

asv_summary <- contrib_long[, .(
  phylum = first(Phylum), class = first(Class), order = first(Order), family = first(Family),
  genus = first(Genus), species = first(Species), is_pseudomonadota = first(is_pseudomonadota),
  is_bacteroidaceae = first(is_bacteroidaceae), contributor_group = first(contributor_group),
  asv_score = first(asv_score), mean_NSTI = mean(NSTI, na.rm = TRUE),
  n_samples_detected = uniqueN(SampleID), total_reads = sum(Count),
  mean_read_fraction_sample_when_present = mean(read_fraction_sample),
  mean_read_fraction_residual_when_present = mean(read_fraction_residual, na.rm = TRUE),
  total_contribution = sum(contribution),
  mean_contribution_when_present = mean(contribution),
  max_contribution_in_one_sample = max(contribution)
), by = .(substrate, ASV)]
asv_summary <- merge(asv_summary, total_contrib, by = "substrate", all.x = TRUE, sort = FALSE)
asv_summary[, contribution_fraction_total := total_contribution / total_contribution_all_assessable]
setorder(asv_summary, substrate, -total_contribution, -asv_score)

taxon_summary <- contrib_long[, .(
  n_asvs = uniqueN(ASV), n_samples_detected = uniqueN(SampleID), total_reads = sum(Count),
  mean_read_fraction_sample_when_present = mean(read_fraction_sample),
  mean_read_fraction_residual_when_present = mean(read_fraction_residual, na.rm = TRUE),
  total_contribution = sum(contribution),
  mean_contribution_when_present = mean(contribution),
  max_contribution_in_one_sample = max(contribution)
), by = .(substrate, contributor_group, is_bacteroidaceae, is_pseudomonadota,
          Phylum = contributor_phylum, Class = contributor_class, Order = contributor_order,
          Family = contributor_family, Genus = contributor_genus)]
taxon_summary <- merge(taxon_summary, total_contrib, by = "substrate", all.x = TRUE, sort = FALSE)
taxon_summary[, contribution_fraction_total := total_contribution / total_contribution_all_assessable]
setorder(taxon_summary, substrate, -total_contribution)

sample_taxon <- contrib_long[, .(
  asv_richness = uniqueN(ASV), reads = sum(Count), contribution = sum(contribution)
), by = .(SampleID, substrate, contributor_group, is_bacteroidaceae, is_pseudomonadota,
          Phylum = contributor_phylum, Class = contributor_class, Order = contributor_order,
          Family = contributor_family, Genus = contributor_genus)]
sample_substrate_totals <- sample_taxon[, .(sample_substrate_total_contribution = sum(contribution)),
                                        by = .(SampleID, substrate)]
sample_taxon <- merge(sample_taxon, sample_substrate_totals, by = c("SampleID", "substrate"), all.x = TRUE, sort = FALSE)
sample_taxon[, contribution_fraction_in_sample := contribution / sample_substrate_total_contribution]
setorder(sample_taxon, substrate, SampleID, -contribution)

fwrite(asv_summary, file.path(OUTDIR, "fig1e_level3_pectin_hostglycan_asv_contributors_total.csv"))
fwrite(taxon_summary, file.path(OUTDIR, "fig1e_level3_pectin_hostglycan_taxon_contributors_total.csv"))
fwrite(sample_taxon, file.path(OUTDIR, "fig1e_level3_pectin_hostglycan_sample_taxon_contributions_total.csv"))

cat("\nTop taxon contributors, Bacteroidaceae included and collapsed:\n")
print(taxon_summary[, head(.SD, 10), by = substrate], digits = 4)
cat("\nContribution totals by substrate:\n")
totals <- Reduce(function(x, y) merge(x, y, by = "substrate", all.x = TRUE),
                 list(total_contrib, bacteroidaceae_contrib, other_contrib))
totals[, bacteroidaceae_fraction_total := bacteroidaceae_contribution / total_contribution_all_assessable]
totals[, non_bacteroidaceae_fraction_total := non_bacteroidaceae_contribution / total_contribution_all_assessable]
print(totals, digits = 4)
cat(sprintf("\nWrote contributor tables to %s\n", OUTDIR))