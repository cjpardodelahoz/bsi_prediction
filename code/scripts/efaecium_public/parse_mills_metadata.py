#!/usr/bin/env python3
"""Parse Supplementary Dataset 7 from Mills et al. (Nat Microbiol) and
crosscheck its NCBI assembly accessions against our existing E. faecium
RefSeq collection.

Mills et al. Supplementary Dataset 7 lists 15,631 VREfm genome assemblies
compiled from NCBI (GenBank accessions), with ST, vanA/B operon presence,
bacteriocin T8 presence, collection year, country and continent.

Inputs:
  data/efaecium_public_genomes/mills_et_al_natmicro/41564_2025_1958_MOESM3_ESM.xlsx
  analyses/efaecium_public/ncbi/assembly_metadata.csv   (our existing RefSeq set)

Outputs:
  analyses/efaecium_public/mills/mills_ncbi_metadata.csv     (all 15,631 parsed rows)
  analyses/efaecium_public/mills/missing_mills_metadata.csv  (rows not yet in our collection)
  analyses/efaecium_public/mills/missing_mills_accessions.txt (GCA accessions to download)

Genomes are matched by BioSample accession, since Mills et al. report GenBank
(GCA_) assembly accessions while our existing collection was downloaded as
RefSeq (GCF_) assemblies -- BioSample is the stable identifier shared by both.

Usage:
  python3 code/scripts/efaecium_public/parse_mills_metadata.py
"""
import os
import pandas as pd

PROJECT = "/Users/pardodc/projects/bsi_prediction"
XLSX = os.path.join(PROJECT, "data/efaecium_public_genomes/mills_et_al_natmicro/41564_2025_1958_MOESM3_ESM.xlsx")
EXISTING_META = os.path.join(PROJECT, "analyses/efaecium_public/ncbi/assembly_metadata.csv")
OUT_DIR = os.path.join(PROJECT, "analyses/efaecium_public/mills")

os.makedirs(OUT_DIR, exist_ok=True)

# ── Parse Supplementary Dataset 7 (real header is the 2nd Excel row) ─────────
mills = pd.read_excel(XLSX, sheet_name="Supplementary Datasets 7", header=1)
mills = mills.rename(columns={
    "Assembly Accession": "assembly_accession",
    "Assembly BioProject Accession": "bioproject_accession",
    "Assembly BioSample Accession": "biosample_accession",
    "ST": "st",
    "Van Operon": "van_operon",
    "Bacteriocin T8": "bacteriocin_t8",
    "Collection Year": "collection_year",
    "Country": "country",
    "Continent": "continent",
})
mills = mills.dropna(subset=["assembly_accession"])
print(f"Parsed {len(mills)} genome records from Mills et al. Supplementary Dataset 7")

mills.to_csv(os.path.join(OUT_DIR, "mills_ncbi_metadata.csv"), index=False)

# ── Crosscheck against existing collection by BioSample accession ───────────
existing = pd.read_csv(EXISTING_META)
existing_biosamples = set(existing["biosample"].dropna())
print(f"Existing collection: {len(existing)} genomes, {len(existing_biosamples)} unique BioSamples")

mills_biosamples = mills["biosample_accession"].dropna()
n_dup_biosample = mills_biosamples.duplicated().sum()
if n_dup_biosample:
    print(f"Note: {n_dup_biosample} duplicate BioSample accessions within Mills table (deduplicating)")
mills_dedup = mills.drop_duplicates(subset=["biosample_accession"])

missing = mills_dedup[~mills_dedup["biosample_accession"].isin(existing_biosamples)]
print(f"Missing from our collection: {len(missing)} genomes")

missing.to_csv(os.path.join(OUT_DIR, "missing_mills_metadata.csv"), index=False)
missing["assembly_accession"].to_csv(
    os.path.join(OUT_DIR, "missing_mills_accessions.txt"), index=False, header=False
)

print(f"Wrote missing_mills_accessions.txt ({len(missing)} accessions) to {OUT_DIR}")
