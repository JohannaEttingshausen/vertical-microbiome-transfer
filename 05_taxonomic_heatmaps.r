# ==============================================================================
# 05_taxonomic_heatmaps.R
# CLR-transformed delta heatmaps (Treatment - isolator-matched Neg) with LMM
# ==============================================================================

source("R/00_config_and_helpers.R")
library(tidyr)
library(compositions)
library(emmeans)
library(glue)

phy_euth <- readRDS(file.path(DIR_PROCESSED, "phy_euth.rds"))
TREATMENTS        <- setdiff(treatment_levels, c("Donor", "Pool", "Neg"))
TREATMENTS_SORTED <- sort(TREATMENTS)

apply_clr <- function(phy, pseudocount = 1e-4) {
  mat <- as(otu_table(phy), "matrix")
  if (taxa_are_rows(phy)) mat <- t(mat)
  mat[mat == 0] <- pseudocount
  clr_mat <- compositions::clr(mat)
  if (taxa_are_rows(phy)) clr_mat <- t(clr_mat)
  otu_table(phy) <- otu_table(clr_mat, taxa_are_rows = taxa_are_rows(phy))
  phy
}

run_taxa_delta_heatmap <- function(taxrank = "Genus", top_n = 20, include_raw_signif = FALSE) {
  phy_treat <- prune_taxa(taxa_sums(subset_samples(phy_euth, Treatment %in% c("Neg", TREATMENTS))) > 0,
                          subset_samples(phy_euth, Treatment %in% c("Neg", TREATMENTS)))
  phy_clr   <- apply_clr(phy_treat)
  
  df_long <- psmelt(tax_glom(phy_clr, taxrank, NArm = FALSE)) %>%
    filter(Generation == "Pup") %>%
    mutate(
      Feature   = .data[[taxrank]],
      Treatment = as.character(Treatment),
      Isolator  = factor(Isolator),
      Mother_ID = factor(Mother_ID),
      Value     = as.numeric(Abundance)
    )
  
  iso_means <- df_long %>% group_by(Isolator, Treatment, Feature) %>% summarise(m = mean(Value), .groups = "drop")
  neg_iso   <- iso_means %>% filter(Treatment == "Neg") %>% select(Isolator, Feature, neg = m)
  
  heat <- iso_means %>%
    filter(Treatment %in% TREATMENTS) %>%
    left_join(neg_iso, by = c("Isolator", "Feature")) %>%
    filter(!is.na(neg)) %>%
    group_by(Treatment, Feature) %>%
    summarise(value = mean(m - neg), .groups = "drop")
  
  tests <- purrr::map_dfr(unique(df_long$Feature), function(f) {
    d <- df_long %>% filter(Feature == f, Treatment %in% c("Neg", TREATMENTS))
    if (!"Neg" %in% d$Treatment || length(unique(d$Treatment)) < 2) return(NULL)
    d$Treatment <- factor(d$Treatment, levels = c("Neg", TREATMENTS_SORTED))
    fit <- tryCatch(lmer(Value ~ Treatment + (1 | Isolator/Mother_ID), data = d), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    ct  <- tryCatch(summary(contrast(emmeans(fit, "Treatment"), "trt.vs.ctrl", ref = "Neg")), error = function(e) NULL)
    if (is.null(ct) || nrow(ct) == 0) return(NULL)
    tibble(Feature = f, Treatment = gsub(" - Neg", "", ct$contrast), p_raw = ct$p.value)
  }) %>%
    mutate(
      q_value = p.adjust(p_raw, "BH"),
      label   = case_when(q_value <= 0.001 ~ "***", q_value <= 0.01 ~ "**", q_value <= 0.05 ~ "*", p_raw <= 0.05 ~ "·", TRUE ~ "")
    )
  
  sig_feats <- tests %>% filter(q_value <= 0.05 | (include_raw_signif & p_raw <= 0.05)) %>% pull(Feature) %>% unique()
  top_feats <- heat %>% group_by(Feature) %>% summarise(m = mean(abs(value)), .groups = "drop") %>%
    arrange(desc(m)) %>% slice_head(n = top_n) %>% pull(Feature)
  
  final_feats <- union(top_feats, sig_feats)
  heat_ann    <- heat %>%
    filter(Feature %in% final_feats) %>%
    left_join(tests %>% select(Feature, Treatment, label), by = c("Feature", "Treatment"))
  
  feat_order <- heat_ann %>% group_by(Feature) %>% summarise(m = mean(value), .groups = "drop") %>% arrange(m) %>% pull(Feature)
  heat_ann   <- heat_ann %>%
    mutate(Feature = factor(Feature, levels = rev(feat_order)), Treatment = factor(Treatment, levels = TREATMENTS_SORTED))
  
  p <- ggplot(heat_ann, aes(Treatment, Feature, fill = value)) +
    geom_tile(color = "white", linewidth = 0.25) +
    geom_text(aes(label = label), size = 3.4, fontface = "bold", na.rm = TRUE) +
    scale_fill_gradient2(midpoint = 0, limits = c(-4, 4), oob = scales::squish, name = "Mean Δ (Treatment − Neg)") +
    labs(
      title    = glue("Top {top_n} {tolower(taxrank)} (incl. all significant) — Δ(Treatment − isolator Neg)"),
      subtitle = "· p ≤ 0.05 (unadjusted); *, **, *** BH-adjusted (global)",
      x = "Treatment", y = NULL
    ) +
    theme_mouse() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  out_name <- glue("05_heatmap_{tolower(taxrank)}_top{top_n}_CLR_LMM_BH.png")
  ggsave(file.path(DIR_FIG, out_name), p, width = 9, height = 8, dpi = 300)
  p
}

# Main figure (Genus, Top 20, BH only) + Supplementary figures
p_tax_heat <- run_taxa_delta_heatmap("Genus",   top_n = 20, include_raw_signif = FALSE)
p_sup1     <- run_taxa_delta_heatmap("Genus",   top_n = 30, include_raw_signif = TRUE)
p_sup2     <- run_taxa_delta_heatmap("Species", top_n = 50, include_raw_signif = TRUE)
message("[05] Taxonomic delta heatmaps complete.")