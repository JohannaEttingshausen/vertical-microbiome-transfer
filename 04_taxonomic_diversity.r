# ==============================================================================
# 04_taxonomic_diversity.R
# Taxonomic alpha diversity (Shannon + LMM), stacked bar compositions,
# and pup CLR-Euclidean PCoA/dbRDA + SAFE LMM forest plots
# ==============================================================================

source("R/00_config_and_helpers.R")
library(tidyr)
library(ggpubr)
library(emmeans)
library(vegan)
library(broom.mixed)
library(microbiome)
library(RColorBrewer)

physeq_clean <- readRDS(file.path(DIR_PROCESSED, "physeq_clean.rds"))
physeq_clean <- prune_samples(!(clean_id(sample_names(physeq_clean)) %in% EXCLUDE_SAMPLES_GLOBAL), physeq_clean)

# ==============================================================================
# A. ALPHA DIVERSITY (SHANNON) + LMM (PUPS VS NEG)
# ==============================================================================
alpha_div <- estimate_richness(physeq_clean, measures = "Shannon")
meta      <- data.frame(sample_data(physeq_clean))
alpha_df  <- cbind(meta, alpha_div) %>%
  mutate(Treatment = factor(as.character(Treatment), levels = treatment_levels))

write.csv(alpha_df, file.path(DIR_TAB, "04_alpha_diversity_shannon_per_sample.csv"), row.names = FALSE)

alpha_lmm_df <- alpha_df %>%
  filter(Generation == "Pup", !is.na(Shannon), !is.na(Isolator), !is.na(Mother_ID)) %>%
  mutate(
    Treatment = relevel(droplevels(Treatment), ref = "Neg"),
    Isolator  = factor(Isolator),
    Litter    = factor(Mother_ID)
  )

lmm_fit <- lmer(Shannon ~ Treatment + (1 | Isolator/Mother_ID), data = alpha_lmm_df)
emm     <- emmeans(lmm_fit, ~ Treatment)

lmm_contrasts <- contrast(emm, method = "trt.vs.ctrl", ref = "Neg") %>%
  as.data.frame() %>%
  mutate(
    group1   = "Neg",
    group2   = gsub(" - Neg", "", contrast),
    p        = p.value,
    p.signif = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")
  ) %>%
  filter(p < 0.05) %>%
  arrange(group2) %>%
  mutate(y.position = max(alpha_lmm_df$Shannon, na.rm = TRUE) + seq(0.04, by = 0.06, length.out = n()))

alpha_lmm_df$Treatment <- factor(
  alpha_lmm_df$Treatment,
  levels = c("Neg", sort(setdiff(unique(as.character(alpha_lmm_df$Treatment)), "Neg")))
)

p_lmm_tax <- ggplot(alpha_lmm_df, aes(x = Treatment, y = Shannon)) +
  geom_boxplot(aes(color = Treatment, fill = Treatment), width = 0.75, outlier.shape = NA, alpha = 0.3) +
  geom_jitter(aes(color = Treatment, fill = Treatment), width = 0.2, size = 1.6, alpha = 0.85, shape = 21, stroke = 0.4) +
  scale_color_treatment(guide = "none") +
  scale_fill_treatment(guide = "none") +
  stat_pvalue_manual(lmm_contrasts, label = "p.signif", tip.length = 0.01, size = 5) +
  labs(x = NULL, y = "Shannon diversity") +
  theme_mouse()

ggsave(file.path(DIR_FIG, "04_alpha_shannon_pups_LMM.png"), p_lmm_tax, width = 10, height = 6, dpi = 300, bg = "white")

# ==============================================================================
# B. SEGMENTED STACKED BARPLOT (FIG 1: POOL | NEG | TREATMENTS)
# ==============================================================================
collapse_topN <- function(df, taxcol = "Genus", N = 30) {
  top <- df %>%
    group_by(.data[[taxcol]]) %>%
    summarize(Abundance = sum(Abundance), .groups = "drop") %>%
    arrange(desc(Abundance)) %>%
    slice_head(n = N) %>%
    pull(.data[[taxcol]])
  df[[taxcol]] <- ifelse(df[[taxcol]] %in% top, df[[taxcol]], "Other")
  df[[taxcol]] <- factor(df[[taxcol]], levels = c(sort(top), "Other"))
  df
}

df_all <- make_psmelt_clean(physeq_clean, "Genus") %>% collapse_topN("Genus", 30)

df_pool <- df_all %>%
  filter(Treatment == "Pool") %>%
  group_by(Genus) %>%
  summarize(Abundance = mean(Abundance), .groups = "drop") %>%
  mutate(Abundance = Abundance / sum(Abundance), Segment = "Pool", X = "Pool", Generation = "All")

df_neg <- df_all %>%
  filter(Treatment == "Neg", Generation %in% c("Mother", "Pup")) %>%
  group_by(Isolator, Generation, Genus) %>%
  summarize(Abundance = mean(Abundance), .groups = "drop") %>%
  group_by(Isolator, Generation) %>%
  mutate(Abundance = Abundance / sum(Abundance)) %>%
  ungroup() %>%
  mutate(Segment = "Neg", X = paste0("Iso ", Isolator, " ", Generation))

df_treat <- df_all %>%
  filter(!is.na(Treatment), !Treatment %in% c("Neg", "Pool", "Donor"), Generation %in% c("Mother", "Pup")) %>%
  group_by(Treatment, Generation, Genus) %>%
  summarize(Abundance = mean(Abundance), .groups = "drop") %>%
  group_by(Treatment, Generation) %>%
  mutate(Abundance = Abundance / sum(Abundance)) %>%
  ungroup() %>%
  mutate(Segment = as.character(Treatment), X = factor(Generation, levels = c("Mother", "Pup")))

df_combined <- bind_rows(df_pool, df_neg, df_treat)
df_combined$Segment <- factor(df_combined$Segment, levels = c("Pool", "Neg", sort(unique(df_treat$Segment))))

genus_levels <- levels(df_all$Genus)
pal <- rep(unlist(list(brewer.pal(12, "Set3"), brewer.pal(12, "Paired"), brewer.pal(8, "Dark2"), brewer.pal(8, "Set2"))),
           length.out = length(genus_levels))
n <- length(genus_levels)
genus_colors <- setNames(pal[c(seq(1, n, 2), seq(2, n, 2))], genus_levels)

p_stacked_main <- ggplot(df_combined, aes(x = X, y = Abundance, fill = Genus)) +
  geom_bar(stat = "identity") +
  facet_grid(. ~ Segment, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = genus_colors, drop = FALSE) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Relative abundance", title = NULL) +
  theme_mouse() +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text.x     = element_text(angle = 90, hjust = 0.5, vjust = 0.5, face = "bold"),
    strip.placement  = "outside",
    panel.spacing.x  = unit(0.2, "lines"),
    legend.position  = "right"
  )

ggsave(file.path(DIR_FIG, "04_stacked_bars_segmented_main.png"), p_stacked_main, width = 14, height = 7, dpi = 300, bg = "white")

# ==============================================================================
# C. BETA DIVERSITY: CLR + EUCLIDEAN dbRDA + SAFE LMM FOREST PLOT (PUPS ONLY)
# ==============================================================================
phy_pup  <- prune_taxa(taxa_sums(subset_samples(physeq_clean, Generation == "Pup")) > 0,
                       subset_samples(physeq_clean, Generation == "Pup"))
meta_pup <- as(sample_data(phy_pup), "data.frame")
phy_ord  <- microbiome::transform(phy_pup, "clr")

dist_mat <- phyloseq::distance(phy_ord, "euclidean")
db       <- capscale(dist_mat ~ Treatment, data = meta_pup)

df_db <- as.data.frame(scores(db, display = "sites")[, 1:2])
colnames(df_db) <- c("Axis.1", "Axis.2")
df_db$SampleID  <- rownames(df_db)
df_db <- left_join(df_db, meta_pup %>% mutate(SampleID = rownames(meta_pup)), by = "SampleID") %>%
  assign_litter_shapes()

cent_db_iso <- df_db %>%
  group_by(Isolator, Treatment) %>%
  summarise(Axis.1 = mean(Axis.1), Axis.2 = mean(Axis.2), .groups = "drop")

arr_db_iso <- cent_db_iso %>%
  filter(Treatment != "Neg") %>%
  inner_join(cent_db_iso %>% filter(Treatment == "Neg"), by = "Isolator", suffix = c("", ".Neg")) %>%
  mutate(xstart = Axis.1.Neg, ystart = Axis.2.Neg, xend = Axis.1, yend = Axis.2)

p_global_db_tax <- ggplot(df_db, aes(Axis.1, Axis.2)) +
  geom_point(aes(color = Treatment, shape = .litter_shape), size = 3) +
  scale_shape_identity() +
  scale_color_manual(values = treatment_colors) +
  geom_point(data = cent_db_iso, aes(Axis.1, Axis.2, color = Treatment), shape = 3, size = 5, stroke = 1.2) +
  geom_segment(data = arr_db_iso, aes(x = xstart, y = ystart, xend = xend, yend = yend, color = Treatment),
               arrow = arrow(length = unit(0.28, "cm")), linewidth = 0.9) +
  coord_equal() +
  theme_mouse() +
  labs(title = NULL, x = "dbRDA1", y = "dbRDA2")

ggsave(file.path(DIR_FIG, "04_dbRDA_global_pups_CLR.png"), p_global_db_tax, width = 8, height = 6, dpi = 300, bg = "white")

# SAFE LMM Forest Plot on dbRDA axes
df_db_lmm <- df_db %>%
  rename(Axis1 = Axis.1, Axis2 = Axis.2) %>%
  mutate(Treatment = factor(Treatment), Isolator = factor(Isolator), Mother_ID = factor(Mother_ID))

results_db <- lapply(setdiff(levels(df_db_lmm$Treatment), "Neg"), function(trt) {
  iso_keep <- unique(df_db_lmm$Isolator[df_db_lmm$Treatment == trt])
  df_sub   <- df_db_lmm %>% filter(Isolator %in% iso_keep, Treatment %in% c("Neg", trt)) %>% droplevels()
  if (nrow(df_sub) < 3) return(NULL)
  
  bind_rows(
    broom.mixed::tidy(fit_safe_LMM(df_sub, "Axis1"), effects = "fixed") %>% filter(term == paste0("Treatment", trt)) %>% mutate(Axis = "dbRDA1"),
    broom.mixed::tidy(fit_safe_LMM(df_sub, "Axis2"), effects = "fixed") %>% filter(term == paste0("Treatment", trt)) %>% mutate(Axis = "dbRDA2")
  )
})

forest_db <- bind_rows(results_db) %>%
  mutate(
    Treatment = gsub("^Treatment", "", term),
    p_fdr     = p.adjust(p.value, method = "fdr"),
    star_fdr  = case_when(p_fdr <= 0.001 ~ "***", p_fdr <= 0.01 ~ "**", p_fdr <= 0.05 ~ "*", TRUE ~ ""),
    CI_lo     = estimate - 1.96 * std.error,
    CI_hi     = estimate + 1.96 * std.error,
    Treatment = factor(Treatment, levels = rev(sort(unique(Treatment)))),
    y_pos     = as.numeric(Treatment) + ifelse(Axis == "dbRDA1", +0.20, -0.20),
    axis_x    = ifelse(estimate >= 0, CI_hi + 0.10, CI_lo - 0.10),
    axis_y    = y_pos + ifelse(Axis == "dbRDA1", +0.12, -0.12),
    star_x    = ifelse(estimate >= 0, CI_hi + 0.28, CI_lo - 0.28),
    star_y    = y_pos + ifelse(Axis == "dbRDA1", +0.30, -0.30)
  )

p_forest_db_tax <- ggplot(forest_db, aes(x = estimate, y = y_pos, color = Treatment)) +
  geom_errorbar(aes(xmin = CI_lo, xmax = CI_hi), orientation = "y", linewidth = 0.9, width = 0.14) +
  geom_point(size = 3) +
  geom_text(aes(x = axis_x, y = axis_y, label = Axis), size = 4, fontface = "bold") +
  geom_text(aes(x = star_x, y = star_y, label = star_fdr), size = 5, fontface = "bold") +
  geom_vline(xintercept = 0, linetype = 2, color = "black") +
  scale_color_manual(values = treatment_colors) +
  scale_y_continuous(breaks = seq_along(levels(forest_db$Treatment)), labels = levels(forest_db$Treatment)) +
  theme_mouse() +
  theme(legend.position = "none", axis.text.y = element_text(size = 11, face = "bold")) +
  labs(title = NULL, x = "Effect size (estimate ± 95% CI)", y = "Treatment")

ggsave(file.path(DIR_FIG, "04_forest_dbRDA_pups_CLR.png"), p_forest_db_tax, width = 8, height = 6, dpi = 300, bg = "white")
message("[04] Taxonomic diversity plots saved.")