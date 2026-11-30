# ==============================================================================
# 08_arg_analysis.R
# Antibiotic Resistance Gene (ARG) richness boxplot and ComplexHeatmap by class
# ==============================================================================

source("R/00_config_and_helpers.R")
library(readxl)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(viridisLite)
library(grid)

excel_file  <- file.path(DIR_RAW, "pups_ARG_tables.xlsx")
sheet_names <- excel_sheets(excel_file)

arg_dfs <- setNames(lapply(sheet_names, function(sheet) {
  df <- as.data.frame(read_excel(excel_file, sheet = sheet))
  df <- df[rowSums(is.na(df)) < ncol(df), , drop = FALSE]
  colnames(df) <- make.unique(colnames(df))
  df
}), sheet_names)

# 1. ARG Richness Boxplot
df_long <- arg_dfs[["ARG richness"]] %>%
  pivot_longer(everything(), names_to = "Treatment", values_to = "Richness") %>%
  filter(!is.na(Richness))

trt_ord <- unique(df_long$Treatment)
trt_ord <- if ("Controls" %in% trt_ord) c("Controls", sort(setdiff(trt_ord, "Controls"))) else sort(trt_ord)
df_long$Treatment <- factor(df_long$Treatment, levels = trt_ord)

p_arg_richness <- ggplot(df_long, aes(Treatment, Richness, color = Treatment)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(0.15), alpha = 1) +
  scale_color_manual(values = treatment_colors) +
  theme_mouse() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12), legend.position = "none")

ggsave(file.path(DIR_FIG, "08_ARG_richness_pups.png"), p_arg_richness, width = 8, height = 5, dpi = 300, bg = "white")

# 2. Main ComplexHeatmap (curated resistance classes & italicized gene names)
fix_gene_case <- function(x) {
  x <- as.character(x)
  for (pat in c("^CblA" = "cblA", "^CfxA" = "cfxA", "^CepA" = "cepA", "^TEM" = "tem",
                "^EC" = "ec", "^MUN" = "mun", "^AAC" = "aac", "^ANT" = "ant", "^APH" = "aph", "^Pmr" = "pmr")) {
    x <- gsub(names(pat), pat, x)
  }
  x
}

arg_groups <- list(
  "Beta-lactam"    = c("cblA-1", "cfxA6", "cepA-44", "tem-1", "ec-5", "ec-13", "mun-1"),
  "Aminoglycoside" = c("aadS", "aadA", "aac(6)-Im", "aph(2)-IIa", "ant(6)-Ia", "aph(3)-Ib", "aph(3)-IIIa", "aph(6)-Id"),
  "Tetracycline"   = c("tet(M)", "tet(X)"),
  "Polymyxin"      = c("eptA", "eptB", "pmrE", "pmrF"),
  "Other"          = c("dfrF", "catS")
)

df_subset <- arg_dfs[["summary prop pups by condition"]] %>%
  mutate(ARG_fix = fix_gene_case(ARG)) %>%
  filter(ARG_fix %in% unlist(arg_groups, use.names = FALSE)) %>%
  mutate(
    ARG_group = case_when(
      ARG_fix %in% arg_groups[["Beta-lactam"]]    ~ "Beta-lactam",
      ARG_fix %in% arg_groups[["Aminoglycoside"]] ~ "Aminoglycoside",
      ARG_fix %in% arg_groups[["Tetracycline"]]   ~ "Tetracycline",
      ARG_fix %in% arg_groups[["Polymyxin"]]      ~ "Polymyxin",
      ARG_fix %in% arg_groups[["Other"]]          ~ "Other"
    ),
    ARG_group = factor(ARG_group, levels = names(arg_groups))
  ) %>%
  arrange(ARG_group, ARG_fix)

mat <- df_subset %>% select(-ARG, -ARG_fix, -ARG_group) %>% as.matrix()
storage.mode(mat) <- "numeric"
rownames(mat) <- df_subset$ARG_fix
mat[!is.finite(mat)] <- 0

col_order <- if ("Controls" %in% colnames(mat)) c("Controls", sort(setdiff(colnames(mat), "Controls"))) else sort(colnames(mat))
mat <- mat[, col_order, drop = FALSE]

ht <- Heatmap(
  mat,
  name            = "Proportion",
  col             = colorRamp2(seq(0, 1, length.out = 100), viridis(100)),
  row_split       = df_subset$ARG_group,
  row_gap         = unit(4, "mm"),
  cluster_rows    = FALSE,
  cluster_columns = FALSE,
  row_title_side  = "left",
  row_title_rot   = 0,
  row_title_gp    = gpar(fontsize = 12, fontface = "bold"),
  row_title       = levels(df_subset$ARG_group),
  row_names_side  = "right",
  row_names_gp    = gpar(fontsize = 12, fontface = "italic"),
  column_names_gp = gpar(fontsize = 12),
  column_title    = NULL,
  heatmap_legend_param = list(at = c(0, 0.2, 0.4, 0.6, 0.8, 1), title = "Prop.", legend_height = unit(12, "cm")),
  border          = FALSE
)

png(file.path(DIR_FIG, "08_ARG_heatmap_main.png"), width = 10, height = 9, units = "in", res = 300)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("[08] ARG analysis figures saved.")