# ==============================================================================
# 09_cytokine_msd.R
# MSD cytokine/protein boxplots (Pups + Mothers) and pup % change vs Neg heatmap
# ==============================================================================

source("R/00_config_and_helpers.R")
library(tidyr)
library(stringr)
library(cowplot)
library(purrr)
library(pheatmap)

# Assumes 'meso_mouse' is loaded from data/raw/meso_mouse.RData or .rds
# load(file.path(DIR_RAW, "meso_mouse.RData"))

plot_df <- meso_mouse %>%
  filter(Generation %in% c("Pup", "Mother"),
         !Mother_ID %in% EXCLUDE_LITTERS,
         !SimpleNAME %in% EXCLUDE_SAMPLES_GLOBAL) %>%
  mutate(
    Calc.Conc.Mean = ifelse(is.nan(`Calc. Conc. Mean`), 0, `Calc. Conc. Mean`),
    Assay            = factor(gsub("/", "_", Assay)),
    Generation       = factor(Generation, levels = c("Pup", "Mother"))
  )

treatments_ordered <- c("Neg", sort(setdiff(unique(plot_df$Treatment), "Neg"), na.last = NA))
fill_vals  <- c("Pup" = "#E69F00", "Mother" = "#56B4E9")
color_vals <- c("Pup" = "#A65C00", "Mother" = "#1F78B4")

# 1. Boxplots per cytokine assay
plots <- map(levels(plot_df$Assay), function(asn) {
  df <- plot_df %>%
    filter(Assay == asn, !is.na(Treatment)) %>%
    mutate(Treatment = factor(Treatment, levels = treatments_ordered), Group = Generation)
  
  ggplot(df, aes(Treatment, `Calc. Conc. Mean`, fill = Group)) +
    geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA) +
    geom_point(aes(color = Group), position = position_jitter(width = 0.15, height = 0.005), size = 1.5, alpha = 0.6) +
    scale_x_discrete(drop = FALSE) +
    scale_fill_manual(values = fill_vals, drop = FALSE) +
    scale_color_manual(values = color_vals, drop = FALSE) +
    labs(title = paste("Assay:", asn), x = NULL, y = "Calc. Conc. Mean", fill = "Generation", color = "Generation") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom", plot.title = element_text(face = "bold"))
})
names(plots) <- levels(plot_df$Assay)

p_combined <- plot_grid(plotlist = plots, ncol = 3, align = "hv")
ggsave(file.path(DIR_FIG, "09_MSD_assay_pups_mothers_combined.png"), p_combined, width = 16, height = 10, dpi = 300)

# 2. Pup % Change vs Neg Heatmap (isolator-matched, assay-specific LOD pseudocount)
HEATMAP_CAP <- c(-100, 200)

heat_iso <- plot_df %>%
  filter(Generation == "Pup", !is.na(Isolator), !is.na(Treatment), !is.na(Assay)) %>%
  mutate(
    Assay = str_squish(as.character(Assay)) %>%
      str_replace_all("γ", "gamma") %>%
      str_replace_all("β", "beta") %>%
      str_replace_all("α", "alpha") %>%
      str_replace_all("–|—", "-")
  ) %>%
  group_by(Isolator, Assay, Treatment) %>%
  summarize(value = mean(`Calc. Conc. Mean`, na.rm = TRUE), .groups = "drop")

heat_pairs <- heat_iso %>%
  group_by(Isolator, Assay) %>%
  filter("Neg" %in% Treatment) %>%
  pivot_wider(names_from = Treatment, values_from = value) %>%
  ungroup()

assay_pseudo <- heat_pairs %>%
  pivot_longer(cols = -c(Isolator, Assay), names_to = "Group", values_to = "Value") %>%
  filter(Value > 0) %>%
  group_by(Assay) %>%
  summarize(pseudocount = min(Value, na.rm = TRUE) / 2, .groups = "drop")

heat_mat_df <- heat_pairs %>%
  pivot_longer(cols = -c(Isolator, Assay, Neg), names_to = "Treatment", values_to = "Trt_Value") %>%
  left_join(assay_pseudo, by = "Assay") %>%
  mutate(
    Neg_adj    = ifelse(Neg == 0, pseudocount, Neg),
    Trt_adj    = ifelse(Trt_Value == 0, pseudocount, Trt_Value),
    pct_change = (Trt_adj - Neg_adj) / Neg_adj * 100
  ) %>%
  group_by(Assay, Treatment) %>%
  summarize(pct_change = mean(pct_change, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Treatment, values_from = pct_change) %>%
  group_by(Assay) %>%
  summarize(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

heat_mat <- as.data.frame(heat_mat_df)
rownames(heat_mat) <- heat_mat$Assay
heat_mat$Assay <- NULL
heat_mat <- heat_mat[, treatments_ordered[treatments_ordered != "Neg"], drop = FALSE]
heat_mat <- pmax(pmin(as.matrix(heat_mat), HEATMAP_CAP[2]), HEATMAP_CAP[1])

breaks <- c(seq(HEATMAP_CAP[1], 0, length.out = 101), seq(0, HEATMAP_CAP[2], length.out = 101)[-1])

png(file.path(DIR_FIG, "09_MSD_cytokine_pct_change_pups.png"), width = 9, height = 7, units = "in", res = 300)
p_meso_heat_pups <- pheatmap(
  heat_mat,
  color        = colorRampPalette(c("blue", "white", "red"))(length(breaks) - 1),
  breaks       = breaks,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  border_color = NA,
  fontsize     = 10,
  fontsize_row = 9,
  fontsize_col = 9,
  angle_col    = 45,
  main         = " "
)
dev.off()
message("[09] MSD cytokine plots saved.")