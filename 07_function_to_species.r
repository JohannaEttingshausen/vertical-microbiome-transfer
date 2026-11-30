# ==============================================================================
# 07_function_to_species.R
# Map KEGG modules (e.g., Cationic antimicrobial peptide resistance / MprF)
# to MAG clusters and species, then plot isolator-matched log2FC vs Neg
# ==============================================================================

source("R/00_config_and_helpers.R")
library(stringr)
library(data.table)
library(tibble)
library(tidyr)
library(pheatmap)
library(grid)
library(glue)

KEYWORDS    <- c("Cationic", "antimicrobial", "peptide", "resistance", "MprF")
MODULE_NAME <- paste(KEYWORDS, collapse = " + ")
GENERATION  <- "Pup"
COMPARE_TO  <- "Neg"
PSEUDOCOUNT <- 1e-6
CLAMP_LFC   <- 4

physeq_clean         <- readRDS(file.path(DIR_PROCESSED, "physeq_clean.rds"))
df_km                <- readRDS(file.path(DIR_PROCESSED, "functional_annotations_df_km.rds"))
GENE_CLUSTER_FILE    <- file.path(DIR_RAW, "all_genes_cluster.tsv")

combined_annotations <- read.table(file.path(DIR_RAW, "combined_annotations.tab"),
                                   sep = "\t", header = TRUE, skip = 4, comment.char = "", quote = "", fill = TRUE, stringsAsFactors = FALSE)
metagenomicspecies   <- read.table(file.path(DIR_RAW, "metagenomicspecies.tab"),
                                   sep = "\t", header = TRUE, stringsAsFactors = FALSE, quote = "", comment.char = "")

# 1. Match KEGG Modules -> Representative Genes -> Clustered Genes -> MAGs -> Species
module_ids <- df_km %>%
  filter(Reduce(`&`, lapply(KEYWORDS, function(k) str_detect(tolower(Name), tolower(k))))) %>%
  pull(Module_ID) %>% unique()

rep_genes <- combined_annotations %>% filter(KEGG_Module %in% module_ids) %>% pull(X.query) %>% unique()

gene_cluster_tbl <- fread(GENE_CLUSTER_FILE, sep = "\t", header = FALSE, select = c(1, 2), col.names = c("rep_gene", "clustered_gene"))
gene_cluster_tbl <- gene_cluster_tbl[rep_gene %in% rep_genes]

cluster_ids <- gene_cluster_tbl$clustered_gene %>% str_split("_", simplify = TRUE) %>% { .[, ncol(.) - 1] } %>% unique()

species_with_function <- metagenomicspecies %>%
  transmute(cluster_id = as.character(.[[1]]), taxonomy = as.character(.[[2]])) %>%
  filter(cluster_id %in% cluster_ids) %>%
  mutate(Species = str_replace(str_extract(taxonomy, "s__[^;]+"), "s__", "")) %>%
  filter(!is.na(Species), Species != "") %>%
  distinct(Species) %>% pull(Species)

# 2. Compute isolator-matched log2FC vs Neg in pups
df_long <- physeq_clean %>%
  subset_taxa(Species %in% species_with_function) %>%
  subset_samples(Generation == GENERATION) %>%
  psmelt() %>%
  filter(!is.na(Species), Species != "")

df_iso <- df_long %>% group_by(Species, Isolator, Treatment) %>% summarise(mean_abundance = mean(Abundance, na.rm = TRUE), .groups = "drop")
df_neg <- df_iso %>% filter(Treatment == COMPARE_TO) %>% select(Species, Isolator, neg_abundance = mean_abundance)

heat_df <- df_iso %>%
  filter(Treatment != COMPARE_TO) %>%
  left_join(df_neg, by = c("Species", "Isolator")) %>%
  filter(!is.na(neg_abundance)) %>%
  mutate(log2FC = log2((mean_abundance + PSEUDOCOUNT) / (neg_abundance + PSEUDOCOUNT))) %>%
  group_by(Species, Treatment) %>%
  summarise(mean_log2FC = mean(log2FC, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Treatment, values_from = mean_log2FC, values_fill = 0)

heat_mat      <- heat_df %>% column_to_rownames("Species") %>% as.matrix()
heat_mat_plot <- pmax(pmin(heat_mat, CLAMP_LFC), -CLAMP_LFC)
heat_mat_plot <- heat_mat_plot[, sort(colnames(heat_mat_plot)), drop = FALSE]

png(file.path(DIR_FIG, "07_species_function_Cationic_MprF_log2FC.png"), width = 9, height = 7, units = "in", res = 300)
p_tax_fun_Cationic_MprF <- pheatmap(
  heat_mat_plot,
  color             = colorRampPalette(c("blue", "white", "red"))(101),
  breaks            = seq(-CLAMP_LFC, CLAMP_LFC, length.out = 102),
  cluster_rows      = TRUE,
  cluster_cols      = FALSE,
  border_color      = NA,
  fontsize_row      = 9,
  fontsize_col      = 9,
  main              = "",
  annotation_col    = data.frame(Treatment = colnames(heat_mat_plot), row.names = colnames(heat_mat_plot)),
  annotation_colors = list(Treatment = treatment_colors)
)
grid.text(MODULE_NAME, x = 0.5, y = 0.98, gp = gpar(fontsize = 9, fontface = "bold"))
dev.off()
message("[07] Function-to-species heatmap saved.")