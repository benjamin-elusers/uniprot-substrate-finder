# ==============================================================================
# scripts/00_extract_euk_reference.R
#
# STEP 0 (UPSTREAM REFERENCE EXTRACTION):
# Reads the full UniProt v30 Parquet datasets from `uniprot-enzyme-finder`
# lazily via Arrow, extracts the reference eukaryotic (non-plant) enzyme and
# non-enzyme subsets, records raw & deduplicated counts, verifies zero overlap,
# and writes compact Parquet inputs for downstream steps.
# ==============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(stringr)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))

setDTthreads(N_THREADS)
ensure_dir(OUT_REF)

# --- 1. Columns needed downstream (keep compact) ------------------------------
KEEP_COLS <- c(
  "accession", "id", "protein_name", "reviewed", "protein_existence",
  "length", "fragment", "organism_id", "organism_name", "kingdom",
  "lineage", "gene_primary", "enzyme_type", "confidence_tier", "confidence_score",
  "ec", "all_ec", "ec_completeness", "keyword", "go_term",
  "rhea_ids", "reaction_text", "substrates", "products",
  "cc_catalytic_activity", "cc_cofactor", "cc_pathway",
  "ec_eco_rk", "catalytic_activity_eco_rk", "rhea_id_eco_rk",
  "flag_is_pseudo", "flag_has_ec", "flag_has_active_site", "flag_has_kinetics",
  "flag_has_reaction", "flag_has_catalytic_domain", "caution_activity_relevance",
  "xref_brenda", "xref_kegg", "xref_reactome", "xref_unipathway"
)

add_taxonomy_flags <- function(dt) {
  dt[, `:=`(
    is_ref_proteome = TRUE,
    is_yeast        = as.character(organism_id) %chin% YEAST_TAXIDS,
    is_human        = as.character(organism_id) == HUMAN_TAXID,
    is_fungi        = kingdom == "Fungi",
    is_metazoa      = kingdom == "Metazoa"
  )]
  dt
}

# --- 2. Extract Eukaryotic (non-plant) Reference Enzymes ----------------------
log_msg("STEP 00", "Scanning enzyme Parquet dataset: %s", UP_ENZ_DIR)
enz_files <- list.files(UP_ENZ_DIR, pattern = "\\.parquet$", full.names = TRUE)
if (length(enz_files) == 0L) stop("No Parquet files found in UP_ENZ_DIR: ", UP_ENZ_DIR)

ds_enz <- open_dataset(enz_files, format = "parquet")
enz_cols <- intersect(KEEP_COLS, names(ds_enz))

euk_enz <- ds_enz %>%
  filter(
    str_detect(lineage, "Eukaryota"),
    kingdom != "Plants",
    str_detect(keyword, "Reference proteome"),
    organism_id != HUMAN_TAXID | reviewed == TRUE,
    enzyme_type %in% c("Enzyme", "Inferred_Enzyme"),
    confidence_score >= THR_ENZ_MIN,
    (ec_completeness %in% c("Full", "Partial") |
       (!is.na(cc_catalytic_activity) & cc_catalytic_activity != "")),
    !caution_activity_relevance,
    fragment == FALSE
  ) %>%
  select(all_of(enz_cols)) %>%
  collect() %>%
  as.data.table()

n_enz_raw <- nrow(euk_enz)
log_msg("STEP 00", "euk_enz raw rows collected: %s", format(n_enz_raw, big.mark = ","))
euk_enz <- dedup_accession(euk_enz, label = "euk_enz")
euk_enz <- add_taxonomy_flags(euk_enz)
n_enz_uniq <- nrow(euk_enz)

# --- 3. Extract Eukaryotic (non-plant) Reference Non-Enzymes ------------------
log_msg("STEP 00", "Scanning non-enzyme Parquet dataset: %s", UP_NON_DIR)
non_files <- list.files(UP_NON_DIR, pattern = "\\.parquet$", full.names = TRUE)
if (length(non_files) == 0L) stop("No Parquet files found in UP_NON_DIR: ", UP_NON_DIR)

ds_non <- open_dataset(non_files, format = "parquet")
non_cols <- intersect(KEEP_COLS, names(ds_non))

euk_non <- ds_non %>%
  filter(
    str_detect(lineage, "Eukaryota"),
    kingdom != "Plants",
    str_detect(keyword, "Reference proteome"),
    organism_id != HUMAN_TAXID | reviewed == TRUE,
    enzyme_type %in% c("Non_Enzyme", "Structural_or_Transport"),
    confidence_score >= THR_NON_MIN,
    confidence_score <= THR_NON_MAX,
    protein_existence %in% NON_ENZ_PE,
    fragment == FALSE,
    !flag_has_ec,
    !flag_has_active_site,
    !flag_has_kinetics,
    !flag_has_reaction,
    !flag_has_catalytic_domain
  ) %>%
  select(all_of(non_cols)) %>%
  collect() %>%
  as.data.table()

n_non_raw <- nrow(euk_non)
log_msg("STEP 00", "euk_non raw rows collected: %s", format(n_non_raw, big.mark = ","))
euk_non <- dedup_accession(euk_non, label = "euk_non")
euk_non <- add_taxonomy_flags(euk_non)
n_non_uniq <- nrow(euk_non)

# --- 4. Verify zero overlap & UniPathway lookup completeness ------------------
n_overlap <- sum(euk_enz$accession %chin% euk_non$accession)
log_msg("CHECK", "Overlap between euk_enz and euk_non accessions: %d", n_overlap)
if (n_overlap > 0L) {
  stop("Unexpected accession overlap between euk_enz and euk_non: ", n_overlap)
}

pw_tbl <- fread(file.path(TABLES_DIR, "unipathway_categories.tsv"))
pw_raw <- euk_enz[nzchar(safe_chr(euk_enz, "cc_pathway")), cc_pathway]
pw_top <- unique(trimws(sub("\\.$", "", sub(";.*$", "", trimws(unlist(strsplit(pw_raw, "\\|")))))))
missing_pw <- setdiff(pw_top, pw_tbl$pathway_top)
if (length(missing_pw) > 0L) {
  warning("Missing UniPathway top-level entries in data_tables/unipathway_categories.tsv: ",
          paste(missing_pw, collapse = ", "))
} else {
  log_msg("CHECK", "All %d normalized top-level cc_pathway entries covered by unipathway_categories.tsv",
          length(pw_top))
}

# --- 5. Save outputs & summary ------------------------------------------------
save_table(euk_enz, path_parquet = file.path(OUT_REF, "euk_enz.parquet"))
save_table(euk_non, path_parquet = file.path(OUT_REF, "euk_non.parquet"))

step00_summary <- data.table(
  dataset       = c("euk_enz", "euk_non"),
  n_raw_rows    = c(n_enz_raw, n_non_raw),
  n_unique_acc  = c(n_enz_uniq, n_non_uniq),
  n_dup_removed = c(n_enz_raw - n_enz_uniq, n_non_raw - n_non_uniq),
  n_reviewed    = c(sum(safe_lgl(euk_enz, "reviewed")), sum(safe_lgl(euk_non, "reviewed"))),
  n_yeast       = c(sum(euk_enz$is_yeast), sum(euk_non$is_yeast)),
  n_human       = c(sum(euk_enz$is_human), sum(euk_non$is_human)),
  n_overlap     = c(n_overlap, n_overlap)
)
save_table(step00_summary, path_tsv_gz = file.path(OUT_REF, "step00_summary.tsv"))
print(step00_summary)
log_msg("STEP 00", "Done.")
