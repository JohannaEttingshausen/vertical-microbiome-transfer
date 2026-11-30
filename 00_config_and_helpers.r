# ==============================================================================
# 00_config_and_helpers.R
# Global paths, exclusions, color palettes, ggplot theme, and statistical helpers
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(stringi)
  library(lme4)
  library(lmerTest)
  library(phyloseq)
})

# --- Project-relative directories ---
DIR_RAW       <- file.path("data", "raw")
DIR_PROCESSED <- file.path("data", "processed")
DIR_NORM      <- file.path("data", "normalized")
DIR_FIG       <- file.path("output", "figures")
DIR_TAB       <- file.path("output", "tables")

for (d in c(DIR_PROCESSED, DIR_NORM, DIR_FIG, DIR_TAB)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# --- Global Exclusions (Single Source of Truth) ---
EXCLUDE_LITTERS        <- c("M-Q")     # Contaminated negative control litter
EXCLUDE_SAMPLES_GLOBAL <- c("PA2312")  # Functional KM dbRDA outlier

# --- Treatment Order & Palette ---
treatment_levels <- c(
  "Donor", "Pool", "Neg",
  "Amoxicillin", "Clopidogrel", "Sertralin", "Atorvastatin",
  "PEG3350", "Metformin", "Omeprazol", "Iron"
)

treatment_colors <- c(
  "Donor"        = "#1f77b4",
  "Pool"         = "#ff7f0e",
  "Neg"          = "#000000",
  "Amoxicillin"  = "#2ca02c",
  "Clopidogrel"  = "#8e063b",
  "Sertralin"    = "#8da0cb",
  "Atorvastatin" = "#cd853f",
  "PEG3350"      = "#17becf",
  "Metformin"    = "#e377c2",
  "Omeprazol"    = "#bcbd22",
  "Iron"         = "#7b1fa2"
)

# --- Consistent ggplot Theme & Scales ---
theme_mouse <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      legend.position = "bottom",
      plot.title      = element_text(face = "bold"),
      axis.text.x     = element_text(angle = 30, hjust = 1, vjust = 1)
    )
}

scale_color_treatment <- function(...) scale_color_manual(values = treatment_colors, ...)
scale_fill_treatment  <- function(...) scale_fill_manual(values = treatment_colors, ...)

# --- Sample ID Standardization ---
clean_id <- function(x) {
  x <- as.character(x)
  x <- stri_trans_general(x, "Latin-ASCII")
  x <- gsub("^X\\.", "", x)
  x <- gsub("[^A-Za-z0-9]", "", x)
  toupper(x)
}

# --- Phyloseq Helpers ---
make_rel_abundance <- function(physeq) {
  transform_sample_counts(physeq, function(x) if (sum(x) > 0) x / sum(x) else x)
}

make_psmelt_clean <- function(physeq, rank = "Genus") {
  ps <- tax_glom(physeq, taxrank = rank)
  df <- psmelt(make_rel_abundance(ps))
  df[[rank]] <- as.character(df[[rank]])
  df[[rank]][is.na(df[[rank]]) | df[[rank]] == ""] <- "Unclassified"
  df
}

# --- Litter Shape Assignment for Ordinations ---
assign_litter_shapes <- function(df, treatment_column = "Treatment", litter_column = "Mother_ID") {
  base_shapes <- c(16, 17, 15, 18)
  df %>%
    group_by(.data[[treatment_column]]) %>%
    mutate(
      .litter_shape = base_shapes[
        (as.integer(factor(.data[[litter_column]])) - 1) %% length(base_shapes) + 1
      ]
    ) %>%
    ungroup()
}

# --- Safe LMM Wrapper (handles singular/single-level random effects) ---
fit_safe_LMM <- function(df, response_col) {
  fml_full <- as.formula(paste0(response_col, " ~ Treatment + (1 | Isolator/Mother_ID)"))
  fml_iso  <- as.formula(paste0(response_col, " ~ Treatment + (1 | Mother_ID)"))
  
  if (nlevels(droplevels(factor(df$Isolator))) > 1) {
    fit <- tryCatch(lmer(fml_full, data = df), error = function(e) NULL)
    if (!is.null(fit)) return(fit)
  }
  lmer(fml_iso, data = df)
}