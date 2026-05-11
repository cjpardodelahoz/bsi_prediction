#!/usr/bin/env Rscript
# plot_maf_distribution.R
# Phase VI — minority strain detection via MAF analysis
#
# Three sequential tiers:
#   Tier 1 — Blind iterative cluster detection (exponential null, sigma clipping)
#   Tier 2 — Post-hoc annotation with inter-strain SNP catalog
#   Tier 3 — Power extrapolation / sensitivity curve
#
# Inputs (from analyses/enterococcus_diversity_III/minority_strains/):
#   {sample}/{sample}_maf_table.tsv              (from call_minority_variants.sh)
#   snp_catalog/1044_inter_strain.vcf.gz         (EFM001_1 coords — used for 1044E)
#   snp_catalog/1044N_inter_strain.vcf.gz        (EFM003_1 coords — used for 1044N)
#   snp_catalog/1179_inter_strain.vcf.gz         (EFM005_1 coords — used for 1179C)
#   snp_catalog/1179I_inter_strain.vcf.gz        (EFM006_1 coords — used for 1179I)
#
# Outputs (to document/plots/):
#   efaecium_maf_distribution.{pdf,png}     (Tier 1 per-sample panels)
#   efaecium_maf_sensitivity.{pdf,png}      (Tier 3 sensitivity curves)

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
PROJ  <- here::here()   # /Users/.../bsi_prediction
MS    <- file.path(PROJ, "analyses/enterococcus_diversity_III/minority_strains")
PLOTS <- file.path(PROJ, "document/plots")
dir.create(PLOTS, showWarnings = FALSE, recursive = TRUE)

SAMPLES <- c("1044E", "1044N", "1179C", "1179I")

PATIENT <- c("1044E" = "1044", "1044N" = "1044",
             "1179C" = "1179", "1179I" = "1179")

# Phase V pseudobenchmark MAF: known second-strain abundance from mapq-adjusted
EXPECTED_MAF <- c(
  "1044E" = 0.06,   # ST789 ~6%
  "1044N" = 0.16,   # novel ~16%
  "1179C" = 0.10,   # ST736 ~10%
  "1179I" = 0.03    # ST18  ~3%
)

BIN_WIDTH <- 0.005  # 0.5% bins

# ── Load MAF tables ───────────────────────────────────────────────────────────
maf_data <- map(SAMPLES, function(s) {
  f <- file.path(MS, s, paste0(s, "_maf_table.tsv"))
  if (!file.exists(f)) {
    warning("MAF table not found: ", f); return(NULL)
  }
  read_tsv(f, col_types = "ciiiid", show_col_types = FALSE) |>
    filter(MAF >= 0.005, MAF <= 0.5) |>   # cap at 0.5: high-MAF positions are dominant
                                           # assembly polymorphisms, not minority signal
    mutate(sample = s)
}) |>
  set_names(SAMPLES) |>
  compact()

if (length(maf_data) == 0) stop("No MAF tables found. Run call_minority_variants.sh first.")

# ── Tier 1: iterative null estimation and cluster detection ───────────────────

# Bin MAF values and fit an exponential null model.
# The null represents sequencing error at each position.
# Real minority strains appear as localised clusters (many positions at the
# same MAF) that stand out above the diffuse error floor.
#
# Iteration 0: fit all bins simultaneously.
# Subsequent iterations: remove bins flagged as clusters in the previous
# iteration, refit on the remaining bins, re-run detection.
# Continue until the detected set is unchanged (convergence).
#
# Each cluster is annotated with the iteration at which it FIRST appeared.
# Iteration-0 clusters are robust; later-iteration clusters are marginal.

fit_null_exponential <- function(bin_centers, counts) {
  # Fit counts ~ A * exp(-k * maf) via log-linear regression
  # Use positions where counts > 0 only
  keep <- counts > 0
  if (sum(keep) < 3) return(NULL)
  df <- data.frame(x = bin_centers[keep], y = counts[keep])
  # log(y) ~ a + b*x  =>  y = exp(a) * exp(b*x)
  fit <- tryCatch(
    lm(log(y) ~ x, data = df),
    error = function(e) NULL
  )
  fit
}

predict_null <- function(fit, bin_centers) {
  if (is.null(fit)) return(rep(NA_real_, length(bin_centers)))
  pred_log <- predict(fit, newdata = data.frame(x = bin_centers))
  exp(pred_log)
}

null_sd_robust <- function(fit, bin_centers, counts) {
  # Robust sigma using MAD — resistant to inflated SD from cluster bins.
  # SD-based sigma fails because cluster residuals (~5-8 log-units above null)
  # inflate sigma, making the threshold impossibly large.
  keep <- counts > 0
  if (sum(keep) < 3) return(0.5)  # fallback
  df       <- data.frame(x = bin_centers[keep], y = counts[keep])
  pred_log <- predict(fit, newdata = df)
  resids   <- log(df$y) - pred_log
  mad(resids, constant = 1.4826)   # scaled to match SD for Gaussian data
}

tier1_detect <- function(mafs, sample_id, max_iter = 10, sd_thresh = 3,
                         min_count = 5, min_cluster_maf = 0.02) {
  # Build histogram (MAF already capped at 0.5 at load time)
  breaks  <- seq(0, 0.505, by = BIN_WIDTH)
  centers <- breaks[-length(breaks)] + BIN_WIDTH / 2
  counts  <- hist(mafs, breaks = breaks, plot = FALSE)$counts

  # Track results per iteration
  iter_results <- list()
  cluster_first_iter <- integer(0)  # named by bin index

  excluded_bins <- logical(length(centers))  # bins removed from null fitting
  prev_clusters <- NULL

  for (iter in seq(0, max_iter - 1)) {
    fit_centers <- centers[!excluded_bins]
    fit_counts  <- counts[!excluded_bins]

    fit   <- fit_null_exponential(fit_centers, fit_counts)
    pred  <- predict_null(fit, centers)
    sigma <- null_sd_robust(fit, fit_centers, fit_counts)

    if (is.na(sigma) || sigma == 0) sigma <- 0.5  # fallback

    # Poisson-based threshold: null_pred + sd_thresh * sqrt(null_pred)
    # pmax(..., 1) prevents sqrt(0); min_count guards sparse-bin false positives.
    # min_cluster_maf excludes the sequencing error floor (MAF < 2%) from being
    # labelled as a cluster — that peak is the null, not a minority strain signal.
    threshold <- pred + sd_thresh * sqrt(pmax(pred, 1))
    cluster_flags <- counts > threshold & counts >= min_count &
                     !is.na(threshold) & centers >= min_cluster_maf

    # Record first-detection iteration for newly appearing clusters
    new_clusters <- which(cluster_flags & !(seq_along(cluster_flags) %in% names(cluster_first_iter)))
    if (length(new_clusters) > 0) {
      cluster_first_iter[as.character(new_clusters)] <- iter
    }

    iter_results[[iter + 1]] <- tibble(
      iteration   = iter,
      bin_center  = centers,
      bin_count   = counts,
      null_pred   = pred,
      null_thresh = threshold,
      is_cluster  = cluster_flags
    )

    # Check convergence
    current_clusters <- which(cluster_flags)
    if (!is.null(prev_clusters) && identical(current_clusters, prev_clusters)) {
      message(sprintf("[%s] Tier 1 converged at iteration %d", sample_id, iter))
      break
    }
    prev_clusters <- current_clusters

    # Exclude flagged bins from next fit
    excluded_bins <- cluster_flags
  }

  # Assemble final result
  final <- last(iter_results)
  first_det_df <- tibble(
    bin_index      = as.integer(names(cluster_first_iter)),
    first_iter     = cluster_first_iter
  ) |>
    mutate(bin_center = centers[bin_index])

  list(
    iter_results   = iter_results,
    final          = final,
    first_det      = first_det_df,
    all_iters      = bind_rows(iter_results),
    n_iters        = length(iter_results)
  )
}

tier1_results <- map(names(maf_data), function(s) {
  message(sprintf("[Tier 1] %s", s))
  tier1_detect(maf_data[[s]]$MAF, s)
}) |> set_names(names(maf_data))

# ── Tier 1 plot ───────────────────────────────────────────────────────────────
# Per-sample panel:
#   - MAF histogram (grey bars)
#   - Null curves from each iteration (semi-transparent, cooling color)
#   - Cluster annotations colored by first-detection iteration
#   - Vertical dashed line at expected pseudobenchmark MAF

iter_palette <- c(
  "0" = "#D62728",  # red   — robust (iteration 0)
  "1" = "#FF7F0E",  # orange
  "2" = "#2CA02C",  # green
  "3" = "#1F77B4",  # blue
  "4" = "#9467BD"   # purple
)

make_tier1_panel <- function(s, res) {
  final       <- res$final
  all_iters   <- res$all_iters
  first_det   <- res$first_det
  expected    <- EXPECTED_MAF[s]
  n_iters     <- res$n_iters

  # Null curves — one per iteration
  null_curves <- all_iters |>
    filter(!is.na(null_pred)) |>
    mutate(iter_label = factor(iteration))

  # Cluster bins with first-detection annotation
  cluster_bins <- final |>
    filter(is_cluster) |>
    left_join(first_det |> select(bin_center, first_iter),
              by = "bin_center") |>
    mutate(first_iter_label = factor(coalesce(as.character(first_iter), "0"),
                                     levels = names(iter_palette)))

  p <- ggplot(final, aes(x = bin_center, y = bin_count)) +
    # Histogram bars
    geom_bar(stat = "identity", fill = "grey75", width = BIN_WIDTH * 0.9,
             color = NA) +
    # Cluster highlight (colored by first detection iteration)
    geom_bar(data = cluster_bins,
             aes(fill = first_iter_label),
             stat = "identity", width = BIN_WIDTH * 0.9, color = NA,
             alpha = 0.85) +
    scale_fill_manual(values = iter_palette,
                      name   = "First detected\nat iteration",
                      drop   = FALSE) +
    # Null curves per iteration (semi-transparent lines)
    geom_line(data = null_curves,
              aes(x = bin_center, y = null_pred, group = iter_label,
                  color = iter_label, alpha = iter_label),
              linewidth = 0.8) +
    scale_color_manual(
      values = rev(colorRampPalette(c("#999999", "#222222"))(n_iters)),
      name   = "Null curve\n(iteration)",
      guide  = "none"
    ) +
    scale_alpha_manual(
      values = seq(0.3, 0.9, length.out = n_iters),
      guide  = "none"
    ) +
    # Threshold line (final iteration)
    geom_line(data = final |> filter(!is.na(null_thresh)),
              aes(x = bin_center, y = null_thresh),
              linetype = "dashed", color = "black", linewidth = 0.5) +
    # Expected pseudobenchmark MAF
    geom_vline(xintercept = expected, color = "#E377C2",
               linetype = "dotted", linewidth = 1) +
    annotate("text", x = expected + 0.005, y = Inf,
             label = sprintf("Expected\n%.0f%%", expected * 100),
             hjust = 0, vjust = 1.3, size = 2.8, color = "#E377C2") +
    scale_x_continuous(labels = percent_format(accuracy = 1),
                       breaks = seq(0, 0.5, 0.05)) +
    labs(
      title    = s,
      subtitle = sprintf("%d positions | null converged in %d iteration(s)",
                         nrow(maf_data[[s]]), n_iters),
      x        = "Minor allele frequency (MAF)",
      y        = "Positions (count)"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title    = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9, color = "grey40"),
      legend.position = "right",
      legend.key.size = unit(0.4, "cm")
    )
  p
}

tier1_panels <- map2(names(tier1_results), tier1_results, make_tier1_panel)

tier1_plot <- wrap_plots(tier1_panels, ncol = 2) +
  plot_annotation(
    title    = "Minor allele frequency distribution — iterative null model",
    subtitle = "Grey: all variant positions (MAF ≥ 0.5%). Colored bars: candidate clusters. Dashed line: 3 SD threshold.\nNull curves per iteration shown; pink dotted: expected 2nd-strain MAF from Phase V.",
    theme    = theme(plot.title    = element_text(face = "bold", size = 14),
                     plot.subtitle = element_text(size = 10, color = "grey40"))
  )

ggsave(file.path(PLOTS, "efaecium_maf_distribution.pdf"),
       tier1_plot, width = 14, height = 10)
ggsave(file.path(PLOTS, "efaecium_maf_distribution.png"),
       tier1_plot, width = 14, height = 10, dpi = 150)
message("Saved: efaecium_maf_distribution.{pdf,png}")

# ── Tier 2: post-hoc annotation with inter-strain SNP catalog ─────────────────
# Load catalog VCFs (requires system bcftools or vcfR).
# For each detected cluster, compute recovery fraction = cluster positions that
# appear in the inter-strain catalog / total catalog SNPs.

read_vcf_positions <- function(vcf_gz) {
  # Extract CHROM and POS from a bgzipped VCF using pure R (no bcftools needed).
  # VCF lines beginning with '#' are header/comment lines; data lines are
  # tab-delimited with CHROM in col 1 and POS in col 2.
  tryCatch({
    con   <- gzfile(vcf_gz, "rt")
    lines <- readLines(con)
    close(con)
    data_lines <- lines[!startsWith(lines, "#")]
    if (length(data_lines) == 0) return(NULL)
    mat <- do.call(rbind, strsplit(data_lines, "\t", fixed = TRUE))
    tibble(CHROM = mat[, 1], POS = as.integer(mat[, 2]))
  }, error = function(e) {
    warning("Could not read catalog VCF: ", vcf_gz, " — ", conditionMessage(e))
    NULL
  })
}

# Each sample uses the catalog built against its own dominant reference
# (coordinate-matched reverse catalogs built in build_snp_catalog.sh)
CATALOG_FILE <- c(
  "1044E" = file.path(MS, "snp_catalog/1044_inter_strain.vcf.gz"),   # EFM001_1 coords
  "1044N" = file.path(MS, "snp_catalog/1044N_inter_strain.vcf.gz"),  # EFM003_1 coords
  "1179C" = file.path(MS, "snp_catalog/1179_inter_strain.vcf.gz"),   # EFM005_1 coords
  "1179I" = file.path(MS, "snp_catalog/1179I_inter_strain.vcf.gz")   # EFM006_1 coords
)

catalogs <- map(CATALOG_FILE, read_vcf_positions)

get_catalog <- function(s) catalogs[[s]]

tier2_results <- map(names(tier1_results), function(s) {
  cat_df  <- get_catalog(s)
  res     <- tier1_results[[s]]
  maf_tbl <- maf_data[[s]]

  clusters <- res$final |> filter(is_cluster)
  if (nrow(clusters) == 0 || is.null(cat_df)) {
    return(tibble(sample = s, bin_center = numeric(0),
                  cluster_n = integer(0), recovery_frac = numeric(0),
                  total_catalog_snps = integer(0)))
  }

  # For each cluster bin, find MAF-table positions in that bin
  cluster_positions <- maf_tbl |>
    mutate(bin_center = round(floor(MAF / BIN_WIDTH) * BIN_WIDTH + BIN_WIDTH / 2, 4)) |>
    filter(bin_center %in% clusters$bin_center) |>
    select(CHROM, POS, MAF, bin_center)

  total_snps <- nrow(cat_df)

  # Recovery fraction per cluster bin
  cluster_positions |>
    inner_join(cat_df, by = c("CHROM", "POS")) |>
    group_by(bin_center) |>
    summarise(recovered = n(), .groups = "drop") |>
    right_join(
      cluster_positions |> count(bin_center, name = "cluster_n"),
      by = "bin_center"
    ) |>
    mutate(
      sample             = s,
      recovered          = coalesce(recovered, 0L),
      total_catalog_snps = total_snps,
      recovery_frac      = recovered / total_snps
    ) |>
    select(sample, bin_center, cluster_n, recovered, total_catalog_snps,
           recovery_frac)
}) |> set_names(names(tier1_results))

tier2_df <- bind_rows(tier2_results)

message("\n── Tier 2: inter-strain catalog recovery ────────────────────────────")
if (nrow(tier2_df) > 0) {
  tier2_df |>
    mutate(
      expected_maf = EXPECTED_MAF[sample],
      maf_match    = abs(bin_center - expected_maf) <= BIN_WIDTH
    ) |>
    print()
} else {
  message("No clusters detected or no catalog available.")
}

# ── Tier 3: power extrapolation and sensitivity curve ────────────────────────
# For positions in the detected cluster (known 2nd-strain SNPs recovered in
# Tier 2), compute how recovery fraction scales with MAF bin.
# Extrapolate to lower MAF values to estimate the detection limit.
#
# Strategy:
#   1. Pool all positions from the catalog that map to the dominant reference.
#   2. For each position, compute the MAF it *would* show at a given minority
#      strain abundance f: expected_MAF ≈ f (approximately, for low f).
#   3. From depth at that position, compute power to pass the AC >= 5 filter:
#      P(X >= 5) where X ~ Binomial(depth, f).
#   4. Integrate over positions: expected recovery at abundance f =
#      mean(P(X >= 5 | depth_i, f)) for catalog positions with depth >= 500.
#   5. Plot recovery(f) and mark the observed cluster recovery from Tier 2.

pbinom_at_least_k <- function(depths, f, k = 5) {
  # P(X >= k) where X ~ Binom(depth, f)
  pbinom(k - 1, size = depths, prob = f, lower.tail = FALSE)
}

tier3_sensitivity <- map(names(tier1_results), function(s) {
  cat_df  <- get_catalog(s)
  maf_tbl <- maf_data[[s]]
  t2      <- tier2_results[[s]]

  if (is.null(cat_df) || nrow(cat_df) == 0) return(NULL)

  # Get depth for catalog positions covered in this sample
  cat_with_depth <- cat_df |>
    inner_join(maf_tbl |> select(CHROM, POS, DP), by = c("CHROM", "POS")) |>
    filter(DP >= 500)

  if (nrow(cat_with_depth) == 0) return(NULL)

  # Sweep across minority abundance values
  f_vals   <- seq(0.002, 0.25, by = 0.001)
  recovery <- map_dbl(f_vals, function(f) {
    powers <- pbinom_at_least_k(cat_with_depth$DP, f, k = 5)
    mean(powers)
  })

  # Observed recovery from Tier 2 (sum across clusters for this sample)
  obs_recovery <- if (nrow(t2) > 0) sum(t2$recovery_frac) else NA_real_

  tibble(
    sample           = s,
    minority_f       = f_vals,
    expected_recovery = recovery,
    obs_recovery     = obs_recovery,
    n_catalog_pos    = nrow(cat_with_depth),
    expected_maf     = EXPECTED_MAF[s]
  )
}) |> set_names(names(tier1_results)) |> compact()

tier3_df <- bind_rows(tier3_sensitivity)

# Tier 3 plot: sensitivity curves
make_tier3_panel <- function(s) {
  df <- tier3_df |> filter(sample == s)
  if (nrow(df) == 0) return(NULL)

  obs <- unique(df$obs_recovery)
  exp_maf <- unique(df$expected_maf)

  # Find detection limit: lowest f where expected_recovery >= obs_recovery
  det_limit <- df |>
    filter(expected_recovery >= obs) |>
    slice_min(minority_f, n = 1) |>
    pull(minority_f)
  det_limit <- if (length(det_limit) > 0) det_limit[1] else NA_real_

  p <- ggplot(df, aes(x = minority_f, y = expected_recovery)) +
    geom_line(color = "#1F77B4", linewidth = 1) +
    # Observed recovery from Tier 2
    {if (!is.na(obs))
      geom_hline(yintercept = obs, linetype = "dashed",
                 color = "#D62728", linewidth = 0.8)} +
    {if (!is.na(obs))
      annotate("text", x = 0.21, y = obs + 0.02,
               label = sprintf("Observed\nrecovery\n%.1f%%", obs * 100),
               size = 2.8, color = "#D62728", hjust = 1)} +
    # Expected MAF from Phase V
    geom_vline(xintercept = exp_maf, linetype = "dotted",
               color = "#E377C2", linewidth = 1) +
    annotate("text", x = exp_maf + 0.003, y = 0.1,
             label = sprintf("Phase V\nMAF %.0f%%", exp_maf * 100),
             size = 2.8, color = "#E377C2", hjust = 0) +
    # Detection limit
    {if (!is.na(det_limit))
      geom_vline(xintercept = det_limit, linetype = "solid",
                 color = "black", linewidth = 0.7)} +
    {if (!is.na(det_limit))
      annotate("text", x = det_limit + 0.003, y = 0.5,
               label = sprintf("Detection\nlimit ~%.1f%%", det_limit * 100),
               size = 2.8, hjust = 0)} +
    scale_x_continuous(labels = percent_format(accuracy = 1),
                       breaks = seq(0, 0.25, 0.05)) +
    scale_y_continuous(labels = percent_format(accuracy = 1),
                       limits = c(0, 1)) +
    labs(
      title    = s,
      subtitle = sprintf("n = %d catalog positions with depth ≥ 500",
                         unique(df$n_catalog_pos)),
      x        = "Minority strain abundance (MAF)",
      y        = "Expected inter-strain SNP recovery"
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title    = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 9, color = "grey40"))
  p
}

tier3_panels <- map(names(tier3_sensitivity), make_tier3_panel) |> compact()

if (length(tier3_panels) > 0) {
  tier3_plot <- wrap_plots(tier3_panels, ncol = 2) +
    plot_annotation(
      title    = "Sensitivity curve — minority strain detection power",
      subtitle = "Expected catalog recovery vs minority strain abundance (Binomial model, AC≥5, DP≥500).\nDashed red: observed recovery from Tier 2. Vertical black: empirical detection limit.",
      theme    = theme(plot.title    = element_text(face = "bold", size = 14),
                       plot.subtitle = element_text(size = 10, color = "grey40"))
    )

  ggsave(file.path(PLOTS, "efaecium_maf_sensitivity.pdf"),
         tier3_plot, width = 14, height = 10)
  ggsave(file.path(PLOTS, "efaecium_maf_sensitivity.png"),
         tier3_plot, width = 14, height = 10, dpi = 150)
  message("Saved: efaecium_maf_sensitivity.{pdf,png}")
} else {
  message("Tier 3: no sensitivity data available (catalog VCFs not found yet?).")
}

message("\n── Phase VI complete ────────────────────────────────────────────────")
