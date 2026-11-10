#!/usr/bin/env Rscript
# Build the unified public genome collection manifest.
#
# Compiles metadata across all three sources feeding the E. faecium /
# Enterococcus public genome collection:
#   1. Core RefSeq E. faecium download   (analyses/efaecium_public/ncbi/)
#   2. Mills et al. (Nat Microbiol) VREfm genomes not already in (1)
#      (analyses/efaecium_public/mills/)
#   3. Grieshop/Behr et al. (Nature) Stanford BSI complete assemblies
#      (analyses/efaecium_public/grieshop_behr/)
#
# All genomes are retained regardless of QC/host/species -- this manifest is
# meant to be filtered downstream per-analysis (e.g. by checkm_completeness,
# host, species, assembly_status) rather than gating inclusion here.
#
# Output: document/tables/efaecium_public_genome_manifest.csv

suppressPackageStartupMessages(library(tidyverse))

PROJECT <- "/Users/pardodc/projects/bsi_prediction"
ANA     <- file.path(PROJECT, "analyses/efaecium_public")

na_if_missing <- function(x) {
  x <- as.character(x)
  ifelse(is.na(x) | tolower(trimws(x)) %in% c("missing", "not collected", "not applicable", "na", ""), NA, x)
}

classify_ncbi_contiguity <- function(assembly_level) {
  case_when(
    assembly_level == "Complete Genome" ~ "circular chromosome (closed, NCBI Complete Genome)",
    assembly_level == "Chromosome"      ~ "circular chromosome (closed, NCBI Chromosome level)",
    assembly_level == "Scaffold"        ~ "fragmented (scaffold-level, no closed chromosome)",
    assembly_level == "Contig"          ~ "fragmented (contig-level, no closed chromosome)",
    TRUE ~ NA_character_
  )
}
classify_ncbi_status <- function(assembly_level) {
  case_when(
    assembly_level %in% c("Complete Genome", "Chromosome") ~ "complete",
    assembly_level %in% c("Scaffold", "Contig") ~ "draft",
    TRUE ~ NA_character_
  )
}

# ── 1. Core RefSeq E. faecium collection ─────────────────────────────────────
core_meta <- read_csv(file.path(ANA, "ncbi/assembly_metadata.csv"), show_col_types = FALSE)

core_mlst_path <- file.path(ANA, "mlst/efaecium_mlst.tsv")
core_mlst <- read_tsv(
  core_mlst_path,
  col_names = c("mlst_file", "mlst_scheme", "mlst_st", paste0("allele", 1:7)),
  show_col_types = FALSE
) |>
  mutate(accession = str_remove(basename(mlst_file), "\\.fna$")) |>
  select(accession, mlst_st)

core <- core_meta |>
  left_join(core_mlst, by = "accession") |>
  transmute(
    accession,
    source_collection = "ncbi_refseq_efaecium",
    species = coalesce(species, organism_name, "Enterococcus faecium"),
    st = as.character(mlst_st),
    collection_year = str_extract(na_if_missing(collection_date), "^[0-9]{4}"),
    country = na_if_missing(country),
    sample_source = coalesce(na_if_missing(isolation_source), na_if_missing(host)),
    assembly_status = classify_ncbi_status(assembly_level),
    assembly_contiguity = classify_ncbi_contiguity(assembly_level),
    biosample, bioproject,
    checkm_completeness, checkm_contamination,
    host_taxid = as.character(host_taxid)
  )

# ── 2. Mills et al. VREfm genomes (added, i.e. not already in core) ─────────
mills_missing_path <- file.path(ANA, "mills/missing_mills_metadata.csv")
mills_dl_meta_path <- file.path(ANA, "mills/ncbi/assembly_metadata.csv")

mills <- NULL
if (file.exists(mills_missing_path)) {
  mills_missing <- read_csv(mills_missing_path, show_col_types = FALSE)

  mills_dl_meta <- NULL
  if (file.exists(mills_dl_meta_path)) {
    mills_dl_meta <- read_csv(mills_dl_meta_path, show_col_types = FALSE) |>
      select(accession, assembly_level, isolation_source, host, biosample, bioproject,
             checkm_completeness, checkm_contamination, host_taxid, country_ncbi = country,
             collection_date_ncbi = collection_date)
  } else {
    message("[NOTE] ", mills_dl_meta_path, " not found yet -- Mills genome download/parse ",
            "still running on HPC. assembly_status/assembly_contiguity for Mills genomes ",
            "will be NA until this script is re-run after the job completes.")
  }

  mills_joined <- mills_missing |>
    rename(accession = assembly_accession)
  if (!is.null(mills_dl_meta)) {
    mills_joined <- mills_joined |> left_join(mills_dl_meta, by = "accession")
  } else {
    mills_joined <- mills_joined |>
      mutate(assembly_level = NA_character_, isolation_source = NA_character_, host = NA_character_,
             checkm_completeness = NA_real_, checkm_contamination = NA_real_, host_taxid = NA_character_,
             country_ncbi = NA_character_, collection_date_ncbi = NA_character_,
             biosample = NA_character_, bioproject = NA_character_)
  }

  mills <- mills_joined |>
    transmute(
      accession,
      source_collection = "mills_et_al_natmicro",
      species = "Enterococcus faecium",
      st = as.character(st),
      collection_year = coalesce(str_extract(na_if_missing(collection_date_ncbi), "^[0-9]{4}"),
                                  as.character(collection_year)),
      country = coalesce(na_if_missing(country_ncbi), na_if_missing(country)),
      sample_source = coalesce(na_if_missing(isolation_source), na_if_missing(host), "blood"),
      assembly_status = classify_ncbi_status(assembly_level),
      assembly_contiguity = classify_ncbi_contiguity(assembly_level),
      biosample = coalesce(biosample, biosample_accession),
      bioproject = coalesce(bioproject, bioproject_accession),
      checkm_completeness, checkm_contamination,
      host_taxid = as.character(host_taxid)
    )
}

# ── 3. Grieshop/Behr et al. Stanford BSI complete assemblies ─────────────────
gb_meta_path <- file.path(ANA, "grieshop_behr/genome_metadata.csv")
gb_mlst_path <- file.path(ANA, "grieshop_behr/mlst/grieshop_behr_mlst.tsv")

gb <- NULL
if (file.exists(gb_meta_path)) {
  gb_meta <- read_csv(gb_meta_path, show_col_types = FALSE)

  gb_mlst <- NULL
  if (file.exists(gb_mlst_path)) {
    gb_mlst <- read_tsv(
      gb_mlst_path,
      col_names = c("mlst_file", "mlst_scheme", "mlst_st", paste0("allele", 1:7)),
      show_col_types = FALSE
    ) |>
      mutate(accession = str_remove(basename(mlst_file), "\\.fna$")) |>
      select(accession, mlst_scheme, mlst_st)
  } else {
    message("[NOTE] ", gb_mlst_path, " not found yet -- Grieshop/Behr MLST job ",
            "still running on HPC. species/st for genomes without a filename ",
            "species hint will be NA until this script is re-run after the job completes.")
  }

  gb_joined <- gb_meta
  if (!is.null(gb_mlst)) {
    gb_joined <- gb_joined |> left_join(gb_mlst, by = "accession")
  } else {
    gb_joined <- gb_joined |> mutate(mlst_scheme = NA_character_, mlst_st = NA_character_)
  }

  # mlst reports PubMLST scheme names (e.g. "efaecalis", "efaecium") rather
  # than binomial species names; map the common Enterococcus schemes back to
  # full species names, and "-" (no scheme match) to an explicit untyped label.
  scheme_to_species <- c(
    efaecalis = "Enterococcus faecalis",
    efaecium = "Enterococcus faecium"
  )
  gb_joined <- gb_joined |>
    mutate(mlst_species = case_when(
      mlst_scheme %in% names(scheme_to_species) ~ scheme_to_species[mlst_scheme],
      mlst_scheme == "-" ~ "Enterococcus sp. (untyped)",
      TRUE ~ mlst_scheme
    ))

  gb <- gb_joined |>
    transmute(
      accession,
      source_collection = "grieshop_behr_et_al_nature",
      species = if_else(species != "" & !is.na(species), species, mlst_species),
      st = as.character(mlst_st),
      collection_year = as.character(collection_year),
      country,
      sample_source,
      assembly_status,
      assembly_contiguity,
      biosample = NA_character_,
      bioproject = NA_character_,
      checkm_completeness = NA_real_,
      checkm_contamination = NA_real_,
      host_taxid = NA_character_
    )
}

# ── Combine ───────────────────────────────────────────────────────────────
manifest <- bind_rows(core, mills, gb)

# ── 4. Homogenize sample_source into host_origin / sample_source_std /
#      pathogenicity / hospital_associated ─────────────────────────────────
#
# sample_source is free text pooled from NCBI BioSample isolation_source/host
# attributes (core + Mills) and Grieshop/Behr's hardcoded "blood". It contains
# ~400 distinct raw strings (casing variants, synonyms, hospital facility
# codes, food/animal/environmental terms, etc.). This block collapses that
# into four auditable, rule-based columns rather than a single opaque score,
# so genomes can be filtered independently by host, specimen type, inferred
# pathogenicity, and inferred hospital association:
#
#   - host_origin:          human | animal | food | environmental |
#                           laboratory_reference | NA (missing/unrecognized)
#   - sample_source_std:    homogenized specimen/material bucket (~20 levels)
#   - pathogenicity:        pathogenic | colonizing_screening | indeterminate
#                           (NA for non-human host_origin)
#   - hospital_associated:  yes | unknown (NA for non-human host_origin) --
#                           flags human-derived genomes tied to a healthcare
#                           encounter/facility (inpatient specimen, hospital
#                           surface/device, admission screening) vs no
#                           explicit hospital signal in the source string.
#                           There is no confident "no" (community-only)
#                           signal anywhere in this metadata, so the column
#                           is deliberately yes/unknown rather than yes/no.
#
# Tier order matters (first match wins) -- e.g. "not_blood" (a Mills-specific
# code marking the paired non-bloodstream/colonizing isolate in their
# case-control design) must be checked before the generic "blood" pattern,
# since it contains the substring "blood". This is a best-effort heuristic
# over free text; rare one-off strings that don't match any rule fall back
# to "other_clinical" / "human_unspecified" with indeterminate/unknown calls
# rather than being guessed.
classify_sample_source <- function(raw) {
  s <- str_to_lower(trimws(raw))

  is_missing <- is.na(s) | s %in% c(
    "na", "n/a", "-", "unknown", "unknow", "unkown", "not known", "not_known",
    "not available", "not supplied", "not detemined", "source not given", "other"
  )

  is_lab <- !is_missing & str_detect(s,
    "laborat|lab generated|eqa test|conjugation experiment|reference strain|spacecraft|shenzhou")

  is_food <- !is_missing & !is_lab & str_detect(s,
    "cheese|yog?h?urt|kefir|kimchi|sauerkraut|meju|cheonggukjang|\\bdahi\\b|ferment|sausage|probiotic|pollen|carrot|tomato|collard green|\\bgrape\\b|chicken meat|breast meat|pet food|\\bfodder\\b|cotija|^food$")

  is_animal <- !is_missing & !is_lab & !is_food & str_detect(s,
    "\\bpig\\b|swine|sus scrofa|\\bchicken\\b|poultry|\\bduck\\b|cattle|bovine|\\bcow\\b|\\bhorse\\b|equus|alpaca|\\bdog\\b|mollusc|oreochromis|apis mellifera|\\byak\\b|piglet|\\bsteer\\b|mastitis milk|wild bird|honey bee gut|animal shelter")

  is_hosp_env <- !is_missing & !is_lab & !is_food & !is_animal & str_detect(s,
    "hospital surface|hospital sewage|intensive care unit|bedside|nursing call button|washroom sink|alcohol foam dispenser|outpatient surface|outpatient air|emergency surface|\\benvironmental\\b")

  is_nat_env <- !is_missing & !is_lab & !is_food & !is_animal & !is_hosp_env & str_detect(s,
    "\\bsoil\\b|river water|stream|water sample|wastewater|tannery|sewage")

  is_human <- !is_missing & !is_lab & !is_food & !is_animal & !is_hosp_env & !is_nat_env

  host_origin <- case_when(
    is_missing ~ NA_character_,
    is_lab ~ "laboratory_reference",
    is_food ~ "food",
    is_animal ~ "animal",
    is_hosp_env | is_nat_env ~ "environmental",
    is_human ~ "human",
    TRUE ~ NA_character_
  )

  # Sub-classification within the human tier (order matters; first match wins)
  is_not_blood <- is_human & s == "not_blood"
  is_blood   <- is_human & !is_not_blood & str_detect(s, "\\bblood\\b|bloodstream")
  is_urine   <- is_human & !is_not_blood & !is_blood & str_detect(s, "urin")
  is_device  <- is_human & !is_not_blood & !is_blood & !is_urine &
    str_detect(s, "catheter|\\bcvc\\b|central line")
  is_sterile <- is_human & !is_not_blood & !is_blood & !is_urine & !is_device &
    str_detect(s, "\\bcsf\\b|cerebrospinal|periton|ascit|pleura|\\bbile\\b|biliary|gallbladder|synovial|joint fluid|puncture fluid|\\bfluid\\b|aspirat|exudat|exsudat|\\bsecreta\\b|\\babdom")
  is_wound   <- is_human & !is_not_blood & !is_blood & !is_urine & !is_device & !is_sterile &
    str_detect(s, "wound|abscess|\\bulcer\\b|\\bpus\\b|surgical|necro|hematoma|\\bsanies\\b|fistula|prothesis|drainage|infection|intra.?abdominal|\\bbone\\b|\\bjoint\\b|osteomyelitis")
  is_resp    <- is_human & !is_not_blood & !is_blood & !is_urine & !is_device & !is_sterile & !is_wound &
    str_detect(s, "sputum|trache|bronch|bronco|expectoration|\\blung\\b|nasal fossa|pleura effusion")
  is_tissue  <- is_human & !is_not_blood & !is_blood & !is_urine & !is_device & !is_sterile & !is_wound & !is_resp &
    str_detect(s, "\\btissue\\b|biops|\\bskull\\b|\\bskin\\b|cutaneous")
  is_rectal  <- is_human & !is_not_blood & !is_blood & !is_urine & !is_device & !is_sterile & !is_wound & !is_resp & !is_tissue &
    str_detect(s, "rect|perianal|perirectal|anal swab|groin swab|inguinal|swab anus|perineum|buttock|\\banal\\b")
  is_feces   <- is_human & !is_not_blood & !is_blood & !is_urine & !is_device & !is_sterile & !is_wound & !is_resp & !is_tissue & !is_rectal &
    str_detect(s, "\\bfec|\\bfaec|\\bstool\\b|gastrointestinal|digestive system|\\bgut\\b|intestines|\\bcecal\\b|\\bcaecum\\b")
  is_screen  <- is_human & !is_not_blood & !is_blood & !is_urine & !is_device & !is_sterile & !is_wound & !is_resp & !is_tissue & !is_rectal & !is_feces &
    str_detect(s, "screen|surveillance")
  is_clin    <- is_human & !is_not_blood & !is_blood & !is_urine & !is_device & !is_sterile & !is_wound & !is_resp & !is_tissue & !is_rectal & !is_feces & !is_screen &
    str_detect(s, "facility [0-9a-z]|hospital|\\bclinical\\b|\\bpatient\\b|admitted|royal victoria|hairmyres|royal hobart")
  is_bare_human <- is_human & !is_not_blood & !is_blood & !is_urine & !is_device & !is_sterile & !is_wound & !is_resp & !is_tissue & !is_rectal & !is_feces & !is_screen & !is_clin &
    str_detect(s, "human|homo sapiens")

  sample_source_std <- case_when(
    is_missing ~ "unknown",
    is_lab ~ "laboratory_reference",
    is_food ~ "food_or_feed_product",
    is_animal ~ "animal_source",
    is_hosp_env ~ "hospital_surface",
    is_nat_env ~ "natural_environment",
    is_not_blood ~ "colonization_unspecified",
    is_blood ~ "blood",
    is_urine ~ "urine",
    is_device ~ "device_catheter",
    is_sterile ~ "sterile_fluid",
    is_wound ~ "wound_tissue_infection",
    is_resp ~ "respiratory",
    is_tissue ~ "tissue_biopsy_other",
    is_rectal ~ "rectal_perianal_swab",
    is_feces ~ "feces_stool",
    is_screen ~ "screening_unspecified",
    is_clin ~ "clinical_unspecified",
    is_bare_human ~ "human_unspecified",
    is_human ~ "other_clinical",
    TRUE ~ NA_character_
  )

  pathogenicity <- case_when(
    !is_human ~ NA_character_,
    is_not_blood ~ "colonizing_screening",
    is_blood ~ "pathogenic",
    is_urine ~ "indeterminate",
    is_device ~ "pathogenic",
    is_sterile ~ "pathogenic",
    is_wound ~ "pathogenic",
    is_resp ~ "indeterminate",
    is_tissue ~ "indeterminate",
    is_rectal ~ "colonizing_screening",
    is_feces ~ "colonizing_screening",
    is_screen ~ "colonizing_screening",
    TRUE ~ "indeterminate"
  )

  hospital_associated <- case_when(
    !is_human ~ NA_character_,
    is_not_blood ~ "yes",
    is_blood ~ "yes",
    is_urine & str_detect(s, "catheter|central line") ~ "yes",
    is_urine ~ "unknown",
    is_device ~ "yes",
    is_sterile ~ "yes",
    is_wound ~ "yes",
    is_resp ~ "yes",
    is_tissue ~ "yes",
    is_rectal ~ "yes",
    is_feces ~ "unknown",
    is_screen ~ "yes",
    is_clin ~ "yes",
    TRUE ~ "unknown"
  )

  tibble(host_origin, sample_source_std, pathogenicity, hospital_associated)
}

manifest <- bind_cols(manifest, classify_sample_source(manifest$sample_source))

qc_path <- file.path(ANA, "checkm2/qc_metrics.tsv")
if (file.exists(qc_path)) {
  qc <- read_tsv(qc_path, show_col_types = FALSE)
  if (anyDuplicated(qc$accession)) stop("Duplicate accessions in ", qc_path)
  if (any(!qc$accession %in% manifest$accession)) {
    stop("CheckM2 QC table contains accessions absent from the manifest")
  }
  manifest <- left_join(manifest, qc, by = "accession")
}

cat("Genome manifest summary:\n")
cat("  Total genomes:", nrow(manifest), "\n")
print(count(manifest, source_collection, sort = TRUE))
cat("Missing assembly_status:", sum(is.na(manifest$assembly_status)), "\n")
cat("Missing st:", sum(is.na(manifest$st)), "\n")
cat("\nhost_origin distribution:\n")
print(count(manifest, host_origin, sort = TRUE))
cat("\nsample_source_std distribution:\n")
print(count(manifest, sample_source_std, sort = TRUE), n = 30)
cat("\npathogenicity distribution:\n")
print(count(manifest, pathogenicity, sort = TRUE))
cat("\nhospital_associated distribution:\n")
print(count(manifest, hospital_associated, sort = TRUE))

out_path <- file.path(PROJECT, "document/tables/efaecium_public_genome_manifest.csv")
write_csv(manifest, out_path)
cat("Wrote manifest ->", out_path, "\n")
