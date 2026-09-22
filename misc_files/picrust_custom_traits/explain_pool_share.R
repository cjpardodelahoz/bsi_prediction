#!/usr/bin/env Rscript
# What does "share of the CAZyme pool" actually measure?
# Separates the three things that can make a genus look like a big contributor:
#   (1) its per-cell predicted CAZyme content
#   (2) its abundance
#   (3) how many stools it appears in
# and contrasts the GRAND-TOTAL share (summed over stools) with the
# WITHIN-STOOL share, which are very different quantities.

suppressPackageStartupMessages({library(data.table)})

OUTDIR <- "analyses/picrust_custom_traits/fig1e_functional"
contrib <- as.data.table(readRDS(file.path(OUTDIR, "cwm_contributions_by_taxon.rds")))
contrib[, genus := tolower(sub("^[a-z]__", "", trimws(Genus)))]

n_stools <- uniqueN(contrib$SampleID)

# per-stool totals
tot <- contrib[, .(stool_num = sum(contribution), stool_w = sum(weight)), by = SampleID]
d   <- merge(contrib, tot, by = "SampleID")
d[, within_stool_share := fifelse(stool_num > 0, contribution / stool_num, NA_real_)]
d[, rel_abund := weight / stool_w]
d[, per_cell := fifelse(weight > 0, contribution / weight, NA_real_)]

g <- d[, .(
  grand_total_share = 100 * sum(contribution) / sum(d$contribution),
  n_stools_present  = uniqueN(SampleID),
  pct_stools        = 100 * uniqueN(SampleID) / n_stools,
  mean_rel_abund    = 100 * mean(rel_abund, na.rm = TRUE),
  median_per_cell   = median(per_cell, na.rm = TRUE),
  mean_within_share = 100 * mean(within_stool_share, na.rm = TRUE),
  median_within_share = 100 * median(within_stool_share, na.rm = TRUE)
), by = genus][order(-grand_total_share)]

cat("=== Decomposing 'share of the CAZyme pool' (top 12 genera) ===\n")
cat("grand_total_share  : % of the pool summed over ALL stools\n")
cat("pct_stools         : % of stools where the genus is present\n")
cat("mean_rel_abund     : mean % of the community (copy-corrected)\n")
cat("median_per_cell    : median predicted CAZymes per genome\n")
cat("mean/median_within_share : % of the pool WITHIN a stool\n\n")
print(head(g, 12), digits = 3)

cat("\n=== Same genera, but restricted to stools where each is actually present ===\n")
gp <- d[weight > 0, .(
  pct_stools_present = 100 * uniqueN(SampleID) / n_stools,
  median_rel_abund_when_present = 100 * median(rel_abund, na.rm = TRUE),
  median_per_cell_when_present  = median(per_cell, na.rm = TRUE),
  median_within_share_when_present = 100 * median(within_stool_share, na.rm = TRUE)
), by = genus]
sel <- head(g$genus, 12)
print(gp[genus %in% sel][match(sel, genus)], digits = 3)

fwrite(g, file.path(OUTDIR, "cazyme_pool_share_decomposition.csv"))
cat(sprintf("\nWrote %s\n", file.path(OUTDIR, "cazyme_pool_share_decomposition.csv")))
