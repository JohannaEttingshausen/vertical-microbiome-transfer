# ==============================================================================
# 01_preprocess_taxonomy.R
# Load phyloseq object, exclude contaminated litter, merge MGS taxonomy, clean
# ==============================================================================

source("R/00_config_and_helpers.R")
library(stringr)

# 1. Load raw phyloseq and metadata
load(file.path(DIR_RAW, "relative_abundance_phyloseq.RData")) # loads 'relative.physeq'
metadata <- read.csv(file.path(DIR_RAW, "sample_data.csv"), row.names = 1)
sample_data(relative.physeq) <- sample_data(metadata)

# 2. Exclude contaminated negative control litter (M-Q)
if (!"Mother_ID" %in% colnames(sample_data(relative.physeq))) {
  stop("[EXCLUSION] Mother_ID column not found in sample_data")
}

n_before <- nsamples(relative.physeq)
relative.physeq <- subset_samples(relative.physeq, !Mother_ID %in% EXCLUDE_LITTERS)
relative.physeq <- prune_taxa(taxa_sums(relative.physeq) > 0, relative.physeq)
message("[EXCLUSION] Removed litter(s): ", paste(EXCLUDE_LITTERS, collapse = ", "),
        " | Samples removed: ", n_before - nsamples(relative.physeq))

# 3. Integrate MGS taxonomy (fill missing ranks without overwriting binomial species)
tax_existing <- as.data.frame(tax_table(relative.physeq), stringsAsFactors = FALSE)

MGS <- read.table(
  file.path(DIR_RAW, "metagenomicspecies.tab"),
  header = FALSE, fill = TRUE, stringsAsFactors = FALSE
)
colnames(MGS) <- c("ClusterID", "TaxString")
MGS$ClusterID <- paste0("Cluster", MGS$ClusterID)

tax_mgs <- strsplit(MGS$TaxString, ";", simplify = TRUE) %>%
  as.data.frame(stringsAsFactors = FALSE)
colnames(tax_mgs) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")[seq_len(ncol(tax_mgs))]
rownames(tax_mgs) <- MGS$ClusterID
tax_mgs <- tax_mgs[rownames(tax_existing), , drop = FALSE]

tax_merged <- tax_existing
for (rank in colnames(tax_existing)) {
  missing <- is.na(tax_merged[[rank]]) | tax_merged[[rank]] == ""
  tax_merged[[rank]][missing] <- tax_mgs[[rank]][missing]
}

# Remove placeholder species strings lacking binomial whitespace
tax_merged$Species[grepl("^s__", tax_merged$Species) & !grepl(" ", tax_merged$Species)] <- NA_character_

physeq_raw <- phyloseq(
  otu_table(otu_table(relative.physeq), taxa_are_rows = taxa_are_rows(relative.physeq)),
  sample_data(sample_data(relative.physeq)),
  tax_table(as.matrix(tax_merged))
)

# 4. Strip GTDB rank prefixes (d__, p__, g__, s__)
tax_df <- as.data.frame(tax_table(physeq_raw), stringsAsFactors = FALSE)
tax_df[] <- lapply(tax_df, function(x) gsub("^[a-z]__+", "", x))
tax_table(physeq_raw) <- tax_table(as.matrix(tax_df))

# 5. Filter Mock/NA treatments and standardize metadata factors
physeq_clean <- subset_samples(physeq_raw, !is.na(Treatment) & Treatment != "Mock")
physeq_clean <- prune_taxa(taxa_sums(physeq_clean) > 0, physeq_clean)

if (!is.null(sample_data(physeq_clean)$Sample_time)) {
  sample_data(physeq_clean)$Sample_time <- trimws(as.character(sample_data(physeq_clean)$Sample_time))
}
if (!is.null(sample_data(physeq_clean)$Treatment)) {
  sample_data(physeq_clean)$Treatment <- factor(
    as.character(sample_data(physeq_clean)$Treatment),
    levels = treatment_levels
  )
}

# Subset endpoint samples (euthanise, pool, donor)
if (!is.null(sample_data(physeq_clean)$Sample_time)) {
  phy_euth <- subset_samples(physeq_clean, Sample_time %in% c("euthanise", "pool", "donor"))
  phy_euth <- prune_taxa(taxa_sums(phy_euth) > 0, phy_euth)
} else {
  phy_euth <- physeq_clean
}

saveRDS(physeq_raw,   file.path(DIR_PROCESSED, "physeq_raw.rds"))
saveRDS(physeq_clean, file.path(DIR_PROCESSED, "physeq_clean.rds"))
saveRDS(phy_euth,     file.path(DIR_PROCESSED, "phy_euth.rds"))
message("[01] Taxonomic preprocessing complete.")