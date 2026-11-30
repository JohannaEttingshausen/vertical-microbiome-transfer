# ==============================================================================
# 03_kegg_annotations.R
# Query KEGG REST API to build annotation tables for KO, KM, and KP
# ==============================================================================

source("R/00_config_and_helpers.R")
library(KEGGREST)
library(purrr)

parse_kegg_class <- function(class_str, idx) {
  if (is.null(class_str)) return(NA_character_)
  parts <- strsplit(class_str, ";")[[1]]
  if (length(parts) >= idx) trimws(parts[idx]) else NA_character_
}

# 1. KEGG Orthology (KO)
KO_count <- readRDS(file.path(DIR_PROCESSED, "KO_count.rds"))
df_ko <- map(rownames(KO_count), function(id) {
  out <- tryCatch(keggGet(id)[[1]], error = function(e) NULL)
  if (is.null(out)) return(NULL)
  list(
    KO      = out$ENTRY,
    Name    = if (!is.null(out$NAME)) out$NAME else NA_character_,
    Level1  = parse_kegg_class(out$CLASS, 1),
    Level2  = parse_kegg_class(out$CLASS, 2),
    Level3  = parse_kegg_class(out$CLASS, 3),
    Modules = if (!is.null(out$MODULE)) paste(out$MODULE, collapse = "; ") else NA_character_
  )
}) %>% compact() %>% bind_rows()

saveRDS(df_ko, file.path(DIR_PROCESSED, "functional_annotations_df_ko.rds"))
write.csv(df_ko, file.path(DIR_PROCESSED, "functional_annotations_df_ko.csv"), row.names = FALSE)

# 2. KEGG Modules (KM)
KM_count <- readRDS(file.path(DIR_PROCESSED, "KM_count.rds"))
df_km <- map(rownames(KM_count), function(id) {
  out <- tryCatch(keggGet(id)[[1]], error = function(e) NULL)
  if (is.null(out)) return(NULL)
  list(
    Module_ID  = out$ENTRY,
    Name       = if (!is.null(out$NAME)) paste(out$NAME, collapse = "; ") else NA_character_,
    Definition = if (!is.null(out$DEFINITION)) out$DEFINITION else NA_character_,
    Pathway    = if (!is.null(out$PATHWAY)) paste(names(out$PATHWAY), out$PATHWAY, collapse = "; ") else NA_character_,
    Class1     = parse_kegg_class(out$CLASS, 1),
    Class2     = parse_kegg_class(out$CLASS, 2),
    Class3     = parse_kegg_class(out$CLASS, 3),
    KOs        = if (!is.null(out$ORTHOLOGY)) paste(names(out$ORTHOLOGY), collapse = "; ") else NA_character_
  )
}) %>% compact() %>% bind_rows()

saveRDS(df_km, file.path(DIR_PROCESSED, "functional_annotations_df_km.rds"))
write.csv(df_km, file.path(DIR_PROCESSED, "functional_annotations_df_km.csv"), row.names = FALSE)

# 3. KEGG Pathways (KP)
KP_count <- readRDS(file.path(DIR_PROCESSED, "KP_count.rds"))
df_kp <- map(rownames(KP_count), function(id) {
  out <- tryCatch(keggGet(id)[[1]], error = function(e) NULL)
  if (is.null(out)) return(NULL)
  list(
    Pathway_ID  = out$ENTRY,
    Name        = if (!is.null(out$NAME)) paste(out$NAME, collapse = "; ") else NA_character_,
    Description = if (!is.null(out$DESCRIPTION)) out$DESCRIPTION else NA_character_,
    Class1      = parse_kegg_class(out$CLASS, 1),
    Class2      = parse_kegg_class(out$CLASS, 2),
    KOs         = if (!is.null(out$ORTHOLOGY)) paste(names(out$ORTHOLOGY), collapse = "; ") else NA_character_
  )
}) %>% compact() %>% bind_rows()

saveRDS(df_kp, file.path(DIR_PROCESSED, "functional_annotations_df_kp.rds"))
write.csv(df_kp, file.path(DIR_PROCESSED, "functional_annotations_df_kp.csv"), row.names = FALSE)
message("[03] KEGG annotations saved.")