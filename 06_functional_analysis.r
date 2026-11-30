# ==============================================================================
# 06_functional_analysis.R
# Functional KM alpha diversity, log1p(CPM) Bray-Curtis dbRDA + forest plot,
# and Top 20 functional shift heatmaps (KO, KM, KP) with LMM
# ==============================================================================

source("R/00_config_and_helpers.R")
library(tidyr)
library(vegan)
library(broom.mixed)
library(tibble)
library(glue)
library(readr)
library(purrr)

physeq_clean <- readRDS(file.path(DIR_PROCESSED, "physeq_clean.rds"))
physeq_clean <- prune_samples(!(clean_id(sample_names(physeq_clean)) %in% EXCLUDE_SAMPLES_GLOBAL), physeq_clean)
km_cpm       <- readRDS(file.path(DIR_NORM, "KM_CPM_normalized.rds"))

# Prepare aligned pup metadata
meta <- data.frame(sample_data(physeq_clean))
meta$SampleID <- clean_id(rownames(meta))
meta <- meta %>%
  filter(Generation == "Pup", !Treatment %in% c("Donor", "Pool")) %>%
  mutate(
    Treatment = factor(Treatment, levels = treatment_levels),
    Isolator  = factor(Isolator),
    Mother_ID = factor(Mother_ID)
  )

colnames(km_cpm) <- clean_id(colnames(km_cpm))
common_samples   <- intersect(colnames(km_cpm), meta$SampleID)
km_mat           <- km_cpm[rowSums(km_cpm) > 0, common_samples, drop = FALSE]
meta             <- meta %>% filter(SampleID %in% common_samples) %>% arrange(match(SampleID, common_samples))

# ==============================================================================
# A. FUNCTIONAL ALPHA DIVERSITY (KM SHANNON ON log1p(CPM))
# ==============================================================================
alpha_df <- data.frame(
  SampleID = colnames(km_mat),
  Shannon  = vegan::diversity(t(log1p(km_mat)), index = "shannon")
) %>%
  left_join(meta %>% select(SampleID, Treatment, Isolator, Mother_ID), by = "SampleID")

trt_levels_fun <- c("Neg", sort(setdiff(unique(as.character(alpha_df$Treatment)), "Neg")))
alpha_df$Treatment <- factor(as.character(alpha_df$Treatment), levels = trt_levels_fun)

p_alpha_fun <- ggplot(alpha_df, aes(x = Treatment, y = Shannon)) +
  geom_boxplot(aes(color = Treatment, fill = Treatment), width = 0.75, outlier.shape = NA, alpha = 0.3) +
  geom_jitter(aes(color = Treatment, fill = Treatment), width = 0.2, size = 1.6, alpha = 0.85, shape = 21, stroke = 0.4) +
  scale_color_manual(values = treatment_colors, guide = "none", drop = FALSE) +
  scale_fill_manual(values = treatment_colors, guide = "none", drop = FALSE) +
  labs(x = NULL, y = "Shannon diversity (log1p(CPM))", title = NULL) +
  theme_mouse() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(DIR_FIG, "06_functional_KM_alpha_shannon.png"), p_alpha_fun, width = 10, height = 6, dpi = 300, bg = "white")

# ==============================================================================
# B. FUNCTIONAL dbRDA (log1p(CPM) + BRAY-CURTIS) + SAFE LMM FOREST PLOT
# ==============================================================================
dist_mat <- vegdist(t(log1p(km_mat)), method = "bray")
db       <- capscale(dist_mat ~ Treatment, data = meta)

df_db <- as.data.frame(scores(db, display = "sites")[, 1:2, drop = FALSE])
colnames(df_db) <- c("Axis.1", "Axis.2")
df_db$SampleID  <- rownames(df_db)
df_db <- df_db %>%
  left_join(meta %>% select(SampleID, Treatment, Isolator, Mother_ID), by = "SampleID") %>%
  assign_litter_shapes()

cent_db_iso <- df_db %>% group_by(Isolator, Treatment) %>% summarise(Axis.1 = mean(Axis.1), Axis.2 = mean(Axis.2), .groups = "drop")
arr_db_iso  <- cent_db_iso %>%
  filter(Treatment != "Neg") %>%
  inner_join(cent_db_iso %>% filter(Treatment == "Neg"), by = "Isolator", suffix = c("", ".Neg")) %>%
  mutate(xstart = Axis.1.Neg, ystart = Axis.2.Neg, xend = Axis.1, yend = Axis.2)

p_global_db_fun <- ggplot(df_db, aes(Axis.1, Axis.2)) +
  geom_point(aes(color = Treatment, shape = .litter_shape), size = 3) +
  scale_shape_identity() +
  scale_color_manual(values = treatment_colors) +
  geom_point(data = cent_db_iso, aes(Axis.1, Axis.2, color = Treatment), shape = 3, size = 5, stroke = 1.2) +
  geom_segment(data = arr_db_iso, aes(x = xstart, y = ystart, xend = xend, yend = yend, color = Treatment),
               arrow = arrow(length = unit(0.28, "cm")), linewidth = 0.9) +
  coord_equal() +
  theme_mouse() +
  labs(title = NULL, x = "dbRDA1", y = "dbRDA2")

ggsave(file.path(DIR_FIG, "06_functional_KM_dbRDA_global.png"), p_global_db_fun, width = 8, height = 6, dpi = 300, bg = "white")

# Forest plot
df_db_lmm <- df_db %>% rename(Axis1 = Axis.1, Axis2 = Axis.2)
results_db <- lapply(setdiff(levels(droplevels(df_db_lmm$Treatment)), "Neg"), function(trt) {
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
    axis_x    = ifelse(estimate >= 0, CI_hi + 0.06, CI_lo - 0.06),
    axis_y    = y_pos + ifelse(Axis == "dbRDA1", +0.15, -0.15),
    star_x    = ifelse(estimate >= 0, CI_hi + 0.32, CI_lo - 0.32),
    star_y    = y_pos + ifelse(Axis == "dbRDA1", +0.26, -0.26)
  )

p_forest_db_fun <- ggplot(forest_db, aes(x = estimate, y = y_pos, color = Treatment)) +
  geom_errorbar(aes(xmin = CI_lo, xmax = CI_hi), orientation = "y", linewidth = 0.9, width = 0.14) +
  geom_point(size = 3) +
  geom_text(aes(x = axis_x, y = axis_y, label = Axis), size = 4, fontface = "bold") +
  geom_text(aes(x = star_x, y = star_y, label = star_fdr), size = 5, fontface = "bold") +
  geom_vline(xintercept = 0, linetype = 2, color = "black") +
  scale_color_manual(values = treatment_colors) +
  scale_y_continuous(breaks = seq_along(levels(forest_db$Treatment)), labels = levels(forest_db$Treatment)) +
  theme_mouse() +
  theme(legend.position = "none") +
  labs(title = NULL, x = "Effect size (estimate ± 95% CI)", y = "Treatment")

ggsave(file.path(DIR_FIG, "06_functional_KM_forest_dbRDA.png"), p_forest_db_fun, width = 8, height = 6, dpi = 300, bg = "white")

# ==============================================================================
# C. TOP 20 FUNCTIONAL SHIFT HEATMAPS (KO, KM, KP) WITH LMM
# ==============================================================================
normalize_kegg_id <- function(x, type) {
  x <- as.character(x)
  if (type == "KO") sub("^.*?([Kk]\\d{5}).*$", "\\1", x)
  else if (type == "KM") sub("^.*?(M\\d{5}).*$", "\\1", x)
  else if (type == "KP") sub("^map", "ko", sub("^.*?(map\\d{5}|ko\\d{5}).*$", "\\1", tolower(x)))
  else x
}

make_functional_heatmap <- function(type, top_n = 20, fill_clamp = 3) {
  mat_file   <- file.path(DIR_NORM, glue("{type}_CPM_normalized.rds"))
  annot_file <- file.path(DIR_PROCESSED, glue("functional_annotations_df_{tolower(type)}.rds"))
  if (!file.exists(mat_file) || !file.exists(annot_file)) return(NULL)
  
  mat <- readRDS(mat_file)
  colnames(mat) <- clean_id(colnames(mat))
  annot_raw <- readRDS(annot_file)
  id_col <- c(KO = "KO", KM = "Module_ID", KP = "Pathway_ID")[type]
  
  annot <- annot_raw %>%
    mutate(ID_norm = normalize_kegg_id(.data[[id_col]], type), Name = ifelse(is.na(Name) | Name == "", ID_norm, Name))
  if (!"Level1" %in% names(annot) && "Class1" %in% names(annot)) annot$Level1 <- annot$Class1
  if (!"Level2" %in% names(annot) && "Class2" %in% names(annot)) annot$Level2 <- annot$Class2
  if (!"Level3" %in% names(annot) && "Class3" %in% names(annot)) annot$Level3 <- annot$Class3
  annot <- distinct(annot, ID_norm, .keep_all = TRUE)
  
  common <- intersect(colnames(mat), meta$SampleID)
  df_long <- mat[, common, drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("ID_raw") %>%
    mutate(ID_norm = normalize_kegg_id(ID_raw, type)) %>%
    pivot_longer(-c(ID_raw, ID_norm), names_to = "SampleID", values_to = "Abundance") %>%
    left_join(meta, by = "SampleID") %>%
    mutate(Abundance_t = log1p(pmax(as.numeric(Abundance), 0)),
           Treatment   = factor(as.character(Treatment), levels = trt_levels_fun)) %>%
    filter(!is.na(Isolator), !is.na(Mother_ID))
  
  pvals <- df_long %>%
    group_by(ID_norm) %>%
    group_modify(function(df_feat, ...) {
      df_feat <- df_feat %>% filter(is.finite(Abundance_t)) %>% mutate(Treatment = droplevels(Treatment))
      keep <- df_feat %>% count(Treatment) %>% filter(n >= 2) %>% pull(Treatment) %>% as.character()
      if (!("Neg" %in% keep) || length(keep) < 2) return(tibble(Treatment = character(), p_value = numeric()))
      df_feat <- df_feat %>% filter(as.character(Treatment) %in% keep) %>% mutate(Treatment = relevel(droplevels(Treatment), ref = "Neg"))
      fit <- tryCatch(lmer(Abundance_t ~ Treatment + Isolator + (1 | Isolator / Mother_ID), data = df_feat, REML = FALSE), error = function(e) NULL)
      if (is.null(fit)) return(tibble(Treatment = character(), p_value = numeric()))
      coefs <- coef(summary(fit))
      tr <- rownames(coefs)[grepl("^Treatment", rownames(coefs))]
      tibble(Treatment = sub("^Treatment", "", tr), p_value = coefs[tr, "Pr(>|t|)"])
    }) %>%
    ungroup() %>%
    group_by(Treatment) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
    ungroup()
  
  neg_means <- df_long %>% filter(Treatment == "Neg") %>% group_by(ID_norm, Isolator) %>% summarise(neg_mean = mean(Abundance_t), .groups = "drop")
  merged <- df_long %>%
    group_by(ID_norm, Isolator, Treatment) %>%
    summarise(mean_t = mean(Abundance_t), .groups = "drop") %>%
    left_join(neg_means, by = c("ID_norm", "Isolator")) %>%
    mutate(delta = mean_t - neg_mean) %>%
    left_join(annot, by = "ID_norm") %>%
    group_by(ID_norm, Treatment, Name, Level1, Level2, Level3) %>%
    summarise(mean_delta = mean(delta, na.rm = TRUE), .groups = "drop") %>%
    left_join(pvals, by = c("ID_norm", "Treatment")) %>%
    mutate(
      Significance = case_when(is.na(p_adj) ~ "", p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**", p_adj < 0.05 ~ "*", TRUE ~ ""),
      Group = if (type == "KM") ifelse(!is.na(Level2) & Level2 != "", Level2, "Unclassified")
              else ifelse(is.na(Level1) | Level1 == "", "Unclassified", Level1),
      Label = if (type == "KM") Name
              else ifelse(!is.na(Level2) & Level2 != "", paste0(Name, " [", Level2, "]"), Name)
    )
  
  top_labels <- merged %>% filter(Treatment != "Neg") %>% group_by(Label) %>%
    summarise(var_delta = var(mean_delta, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(var_delta)) %>% slice_head(n = top_n) %>% pull(Label)
  
  plot_df <- merged %>%
    filter(Label %in% top_labels, Treatment != "Neg") %>%
    mutate(Label = factor(Label, levels = top_labels),
           Treatment = factor(as.character(Treatment), levels = trt_levels_fun))
  
  p <- ggplot(plot_df, aes(Treatment, Label, fill = mean_delta)) +
    geom_tile(color = "grey90", linewidth = 0.2) +
    geom_text(aes(label = Significance), size = 2.5) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                         limits = c(-fill_clamp, fill_clamp), oob = scales::squish, name = expression(Delta ~ log(1 + CPM))) +
    facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
    theme_mouse() +
    theme(strip.text.y = element_text(angle = 0, face = "bold", hjust = 0, size = 9),
          axis.text.y = element_text(size = 7), axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom", panel.grid = element_blank()) +
    labs(title = glue("{type}: Functional Shifts per Treatment"),
         subtitle = "Effect size and statistics on log1p(CPM); LMM with Isolator + nested Litter",
         x = "Treatment (vs Neg)", y = glue("{type}: Top {top_n} functions"))
  
  h <- min(max(8, 0.4 * n_distinct(plot_df$Label)), 50)
  ggsave(file.path(DIR_FIG, glue("06_functional_heatmap_{tolower(type)}_top{top_n}_log1pCPM_LMM.png")), p, width = 12, height = h, dpi = 400, bg = "white")
  write_csv(plot_df, file.path(DIR_TAB, glue("06_functional_stats_top{top_n}_{tolower(type)}_log1pCPM_LMM.csv")))
  p
}

HEATMAP_PLOTS <- lapply(setNames(c("KO", "KM", "KP"), c("KO", "KM", "KP")), make_functional_heatmap)
p_heat_fun    <- HEATMAP_PLOTS[["KM"]]
message("[06] Functional analyses and heatmaps complete.")