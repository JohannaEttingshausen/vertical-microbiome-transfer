# ==============================================================================
# 02_preprocess_functions.R
# Import KO, KM, KP count matrices, remove contaminated litter, normalize to CPM
# ==============================================================================

source("R/00_config_and_helpers.R")
library(readr)
library(ggpubr)

# 1. Identify samples from contaminated litter
meta <- read.csv(file.path(DIR_RAW, "sample_data.csv"))
meta$CleanSample <- clean_id(meta$SampleID)

samples_to_remove <- meta %>%
  filter(Mother_ID %in% EXCLUDE_LITTERS) %>%
  pull(CleanSample) %>%
  unique()

# 2. Load raw functional matrices and drop summary header row
load_clean_matrix <- function(filename) {
  mat <- read.delim(file.path(DIR_RAW, filename), sep = "\t", row.names = 1, check.names = FALSE)
  mat <- mat[-1, ]
  colnames(mat) <- clean_id(colnames(mat))
  keep <- setdiff(colnames(mat), samples_to_remove)
  mat[, keep, drop = FALSE]
}

KM_count <- load_clean_matrix("KM_count_matrix.tsv")
KO_count <- load_clean_matrix("KO_count_matrix.tsv")
KP_count <- load_clean_matrix("KP_count_matrix.tsv")

saveRDS(KM_count, file.path(DIR_PROCESSED, "KM_count.rds"))
saveRDS(KO_count, file.path(DIR_PROCESSED, "KO_count.rds"))
saveRDS(KP_count, file.path(DIR_PROCESSED, "KP_count.rds"))

# 3. QC Histograms
plot_hist <- function(x, title, xlab) {
  ggplot(data.frame(value = log10(x + 1)), aes(x = value)) +
    geom_histogram(bins = 80, fill = "steelblue", color = "white") +
    labs(title = title, x = xlab, y = "Count") +
    theme_minimal(base_size = 12)
}

qc_grid <- ggarrange(
  plot_hist(rowSums(KP_count), "Function abundances (KP)", "log10 sum per function"),
  plot_hist(colSums(KP_count), "Sample abundances (KP)",   "log10 sum per sample"),
  plot_hist(rowSums(KM_count), "Function abundances (KM)", "log10 sum per function"),
  plot_hist(colSums(KM_count), "Sample abundances (KM)",   "log10 sum per sample"),
  plot_hist(rowSums(KO_count), "Function abundances (KO)", "log10 sum per function"),
  plot_hist(colSums(KO_count), "Sample abundances (KO)",   "log10 sum per sample"),
  ncol = 2, nrow = 3
)
ggsave(file.path(DIR_FIG, "02_functional_QC_histograms.png"), qc_grid, width = 10, height = 12, dpi = 300, bg = "white")

# 4. CPM Normalization using sequencing read depths
read_count <- read_tsv(
  file.path(DIR_RAW, "read_counts.tsv"),
  col_types = cols(.default = "d", SAMPLE_ID = "c")
)
read_count$CleanID  <- clean_id(read_count$SAMPLE_ID)
read_count$MappedID <- sub("1$", "", read_count$CleanID)

cpm_normalize <- function(mat, mat_name) {
  mat <- as.matrix(mat)
  colnames(mat) <- clean_id(colnames(mat))
  mat <- mat[, colSums(mat, na.rm = TRUE) > 0, drop = FALSE]
  
  shared <- intersect(colnames(mat), read_count$MappedID)
  if (length(shared) == 0) stop("No shared samples for ", mat_name)
  
  mat   <- mat[, shared, drop = FALSE]
  depth <- read_count$CLEAN[match(shared, read_count$MappedID)]
  if (any(is.na(depth))) stop("NA read depths detected for ", mat_name)
  
  mat_cpm <- sweep(mat, 2, depth / 1e6, FUN = "/")
  mat_cpm[!is.finite(mat_cpm)] <- 0
  
  saveRDS(mat_cpm, file.path(DIR_NORM, paste0(mat_name, "_CPM_normalized.rds")))
  write.table(mat_cpm, file.path(DIR_NORM, paste0(mat_name, "_CPM_normalized.tsv")), sep = "\t", quote = FALSE)
  invisible(mat_cpm)
}

cpm_normalize(KO_count, "KO")
cpm_normalize(KM_count, "KM")
cpm_normalize(KP_count, "KP")
message("[02] CPM normalization complete for KO, KM, and KP.")