#!/usr/bin/env Rscript
# Feasibility check for a Level 3 metabolic contrast: can our (Family, EC)
# trait columns be mapped onto dbCAN's own curated substrate annotations,
# and how much of the predicted signal does that capture?

suppressPackageStartupMessages({library(data.table)})

REF  <- "analyses/picrust_custom_traits/reference"
PRED <- "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"

dbcan <- fread(file.path(REF, "mappings/reference/dbcan_fam-substrate-mapping-08012023.tsv"))
setnames(dbcan, c("Substrate_high_level", "Substrate_curated", "Family", "Name", "EC_Number"))
dbcan[, EC_Number := trimws(EC_Number)]
dbcan[, Family := trimws(Family)]

pred <- fread(PRED)
trait_cols <- setdiff(names(pred), "sequence")

cols <- data.table(col = trait_cols)
cols[, family := sub("_.*$", "", col)]
cols[, ec     := sub("^[^_]*_", "", col)]
cols[, resolved := ec != "unresolved"]

# total predicted mass per column across all ASVs
mass <- data.table(col = trait_cols,
                   mass = sapply(trait_cols, function(c) sum(pred[[c]])))
cols <- merge(cols, mass, by = "col")

cat(sprintf("trait columns: %d (%d resolved, %d unresolved)\n",
            nrow(cols), sum(cols$resolved), sum(!cols$resolved)))
cat(sprintf("total predicted mass: %.0f  (resolved %.1f%%)\n",
            sum(cols$mass), 100 * sum(cols[resolved == TRUE]$mass) / sum(cols$mass)))

# --- exact (Family, EC) join, which is dbCAN's own substrate key ---
ex <- merge(cols[resolved == TRUE], unique(dbcan[, .(Family, EC_Number, Substrate_high_level)]),
            by.x = c("family", "ec"), by.y = c("Family", "EC_Number"), all.x = TRUE)
hit <- ex[!is.na(Substrate_high_level)]
cat(sprintf("\n(Family,EC) exact join: %d/%d resolved columns map to a substrate (%.1f%% of resolved mass)\n",
            uniqueN(hit$col), uniqueN(ex$col),
            100 * sum(unique(hit[, .(col, mass)])$mass) / sum(unique(ex[, .(col, mass)])$mass)))

# --- family-level fallback: does the family have ONE unambiguous substrate? ---
famsub <- dbcan[, .(n_sub = uniqueN(Substrate_high_level),
                    sub = paste(sort(unique(Substrate_high_level)), collapse = "|")), by = Family]
cat(sprintf("families in dbCAN with a single unambiguous high-level substrate: %d / %d\n",
            sum(famsub$n_sub == 1), nrow(famsub)))

unres <- merge(cols[resolved == FALSE], famsub, by.x = "family", by.y = "Family", all.x = TRUE)
cat(sprintf("unresolved columns whose family is unambiguous: %d / %d (%.1f%% of unresolved mass)\n",
            sum(unres$n_sub == 1, na.rm = TRUE), nrow(unres),
            100 * sum(unres[n_sub == 1]$mass, na.rm = TRUE) / sum(unres$mass)))

total_mappable <- sum(unique(hit[, .(col, mass)])$mass) + sum(unres[n_sub == 1]$mass, na.rm = TRUE)
cat(sprintf("\nTOTAL mappable predicted mass: %.1f%% of all predicted CAZyme mass\n",
            100 * total_mappable / sum(cols$mass)))

cat("\n=== substrate classes reachable from our resolved columns (top 15 by mass) ===\n")
bysub <- unique(hit[, .(col, Substrate_high_level, mass)])[
  , .(mass = sum(mass), n_cols = uniqueN(col)), by = Substrate_high_level][order(-mass)]
print(head(bysub, 15))

cat("\n=== reference workspace primary modules (for comparison) ===\n")
g2p <- fread(file.path(REF, "mappings/glycan_to_product_module.csv"))
print(unique(g2p$primary_module))
cat("\n=== secondary (product) modules they can score ===\n")
print(unique(g2p$expected_secondary_module))
