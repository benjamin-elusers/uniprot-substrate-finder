# ==============================================================================
# scripts/05_build_master_datasets.R
#
# STEP 5 (FINAL INTEGRATED TABULAR DATASETS):
# Combines Step 01 enzyme classes & flags + Step 03 substrate classifications +
# minimal metadata into:
#   1. UNIPROT_EUK_SUBSTRATE_MASTER.tsv.gz (10 compact, human-readable columns)
#   2. UNIPROT_EUK_SUBSTRATE_FULL.parquet  (extended table, 24 columns w/ lineage)
#   3. UNIPROT_EUK_TAXONOMY.tsv            (1 row per organism_id w/ lineage & clade flags)
#   4. step05_training_labels_summary.tsv  (counts across 5 training/eval scopes)
#   5. step05_subtype_distribution_by_scope.tsv (All Eukaryotes, Human reviewed,
#      and Yeast reviewed counts & % per sub_class and sub_type)
# Guarantees exact 1 row per unique accession across every table.
# ==============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))

setDTthreads(N_THREADS)
ensure_dir(OUT_MASTER)

log_msg("STEP 05", "Loading Step 01 classes, flags, and Step 03 classifications...")
cls_enz <- as.data.table(read_parquet(file.path(OUT_ENZ_CLASS, "euk_enzyme_classes.parquet")))
flags   <- as.data.table(read_parquet(file.path(OUT_ENZ_CLASS, "UNIPROT_EUK_FLAGS.parquet")))
sub_cls <- as.data.table(read_parquet(file.path(OUT_CLASS, "euk_substrate_classified.parquet")))

meta_cols <- c("accession", "organism_name", "kingdom", "lineage", "protein_name", "all_ec", "rhea_ids")
meta_enz <- as.data.table(read_parquet(file.path(OUT_REF, "euk_enz.parquet"), col_select = all_of(meta_cols)))
meta_non <- as.data.table(read_parquet(file.path(OUT_REF, "euk_non.parquet"), col_select = all_of(meta_cols)))
meta_all <- rbindlist(list(meta_enz, meta_non), use.names = TRUE)
rm(meta_enz, meta_non); invisible(gc())

# Merge all onto Step 01 universe
full_dt <- merge(
  cls_enz,
  flags[, .(accession, is_reviewed, is_human, is_yeast,
            is_primate, is_saccharomyces, is_saccharomycetales)],
  by = "accession", all.x = TRUE, sort = FALSE
)
full_dt <- merge(full_dt, sub_cls[, !c("has_conflict"), with = FALSE],
                 by = "accession", all.x = TRUE, sort = FALSE)
full_dt <- merge(full_dt, meta_all, by = "accession", all.x = TRUE, sort = FALSE)
rm(cls_enz, sub_cls, meta_all); invisible(gc())

# Fill non-enzyme / uncharacterized / putative rows cleanly (never assign substrates to non-enzymes!)
no_sub <- is.na(full_dt$sub_class)
full_dt[no_sub & enz_class == "nonenzyme", `:=`(
  sub_class   = "non_catalytic",
  sub_type    = "none",
  sub_tier    = "none",
  sub_sources = "none",
  go_call     = "none",
  ec_call     = "none",
  rhea_call   = "none",
  path_call   = "none"
)]
full_dt[no_sub & enz_class != "nonenzyme", `:=`(
  sub_class   = "Unclassified",
  sub_type    = "Unclassified",
  sub_tier    = "Unclassified",
  sub_sources = "none",
  go_call     = "none",
  ec_call     = "none",
  rhea_call   = "none",
  path_call   = "none"
)]

# Assert strict 1 row per unique accession
if (uniqueN(full_dt$accession) != nrow(full_dt)) {
  stop("Duplicate accessions detected in final integrated master table!")
}

# --- 1. Simplified ML Training Label Columns ----------------------------------
is_hq_enz <- full_dt$enz_class %chin% c("consensus", "inferred") & full_dt$exclude_train == FALSE
is_hq_non <- full_dt$enz_class == "nonenzyme" & full_dt$exclude_train == FALSE

full_dt[, `:=`(
  train_enzyme = fcase(
    is_hq_enz, "enzyme",
    is_hq_non, "non_enzyme",
    default =  "exclude"
  ),
  train_substrate = fcase(
    is_hq_enz & sub_class == "SmallMol"     & sub_tier == "Gold", "SmallMol",
    is_hq_enz & sub_class == "Macro"        & sub_tier == "Gold", "Macro",
    is_hq_enz & sub_class == "NonMetabolic" & sub_tier == "Gold", "NonMetabolic",
    is_hq_non,                                                    "None",
    default =                                                     "exclude"
  )
)]

# --- 2. Master Human-Readable Table (10 columns) ------------------------------
master_tbl <- full_dt[, .(
  accession, organism_id, enz_class, enz_score,
  sub_class, sub_type, sub_tier, sub_sources,
  train_enzyme, train_substrate
)]
setorder(master_tbl, enz_class, sub_class, accession)

# --- 3. Extended Parquet Table (24 columns) -----------------------------------
ext_tbl <- full_dt[, .(
  accession, organism_id, organism_name, kingdom, lineage, is_reviewed,
  enz_class, enz_score, sub_class, sub_type, sub_tier, sub_sources,
  exclude_train, train_enzyme, train_substrate,
  n_mf, n_mf_cat, go_call, ec_call, rhea_call, path_call,
  all_ec, rhea_ids, protein_name
)]
setorder(ext_tbl, enz_class, sub_class, accession)

# --- 3b. Compact Organism Taxonomy Lookup (1 row per organism_id) -------------
tax_tbl <- full_dt[, .(
  organism_name        = organism_name[1L],
  kingdom              = kingdom[1L],
  lineage              = lineage[1L],
  is_primate           = any(is_primate),
  is_saccharomyces     = any(is_saccharomyces),
  is_saccharomycetales = any(is_saccharomycetales),
  n_total              = .N,
  n_train_enz          = sum(train_enzyme != "exclude"),
  n_train_sub          = sum(train_substrate != "exclude")
), by = organism_id][order(-n_total)]

n_tax_combos <- uniqueN(full_dt[, .(organism_id, organism_name, lineage)])
if (uniqueN(tax_tbl$organism_id) != nrow(tax_tbl) || n_tax_combos != nrow(tax_tbl)) {
  stop(sprintf("Non-1:1 taxonomy mapping detected: %d organisms vs %d (id, name, lineage) combos",
               nrow(tax_tbl), n_tax_combos))
}
log_msg("CHECK", "1:1 taxonomy mapping verified across %s unique organisms.",
        format(nrow(tax_tbl), big.mark = ","))

save_table(master_tbl, path_tsv_gz  = file.path(OUT_MASTER, "UNIPROT_EUK_SUBSTRATE_MASTER.tsv.gz"))
save_table(ext_tbl,    path_parquet = file.path(OUT_MASTER, "UNIPROT_EUK_SUBSTRATE_FULL.parquet"))
save_table(tax_tbl,    path_tsv_gz  = file.path(OUT_MASTER, "UNIPROT_EUK_TAXONOMY.tsv"))

# --- 4. Training label counts across 5 scopes ---------------------------------
calc_train_sum <- function(dt, scope_label) {
  t_enz <- dt[, .(column = "train_enzyme",    label = train_enzyme,    n = .N), by = train_enzyme][, .(column, label, n)]
  t_sub <- dt[, .(column = "train_substrate", label = train_substrate, n = .N), by = train_substrate][, .(column, label, n)]
  out <- rbindlist(list(t_enz, t_sub))
  out[, `:=`(scope = scope_label, pct_of_scope = round(100 * n / nrow(dt), 2))]
  setcolorder(out, c("scope", "column", "label", "n", "pct_of_scope"))
  setorder(out, column, -n)
  out
}

train_sum <- rbindlist(list(
  calc_train_sum(full_dt,                                                  "All_Eukaryotes"),
  calc_train_sum(full_dt[is_human == FALSE & is_yeast == FALSE],           "Train_Excl_Human_Yeast"),
  calc_train_sum(full_dt[is_primate == FALSE & is_saccharomycetales == FALSE], "Train_Excl_Primates_Sacch"),
  calc_train_sum(full_dt[is_human == TRUE & is_reviewed == TRUE],          "Human_Reviewed"),
  calc_train_sum(full_dt[is_yeast == TRUE & is_reviewed == TRUE],          "Yeast_Reviewed")
))
save_table(train_sum, path_tsv_gz = file.path(OUT_MASTER, "step05_training_labels_summary.tsv"))
cat("\n=== STEP 05: SIMPLIFIED TRAINING LABELS SUMMARY ===\n")
print(train_sum)

# --- 3. Subtype Distribution Across 3 Scopes (All Eukaryotes, Human, Yeast) ---
calc_scope_dist <- function(dt, scope_label) {
  n_all <- nrow(dt)
  d <- dt[, .(n = .N), by = .(enz_group = fifelse(enz_class %chin% c("consensus", "inferred"), "enzyme", enz_class),
                              sub_class, sub_type)]
  d[, scope := scope_label]
  d[, pct_of_scope := round(100 * n / n_all, 2)]
  d[, pct_within_subclass := round(100 * n / sum(n), 2), by = sub_class]
  setcolorder(d, c("scope", "enz_group", "sub_class", "sub_type", "n", "pct_of_scope", "pct_within_subclass"))
  setorder(d, enz_group, sub_class, -n)
  d
}

hq_dt <- full_dt[exclude_train == FALSE]
scope_dist <- rbindlist(list(
  calc_scope_dist(hq_dt,                                 "All_Eukaryotes_HQ"),
  calc_scope_dist(hq_dt[is_human == TRUE & is_reviewed == TRUE], "Human_Reviewed_HQ"),
  calc_scope_dist(hq_dt[is_yeast == TRUE & is_reviewed == TRUE], "Yeast_Reviewed_HQ")
))
save_table(scope_dist, path_tsv_gz = file.path(OUT_MASTER, "step05_subtype_distribution_by_scope.tsv"))

# --- 4. Overall class summary (all 9.77M proteins) ----------------------------
overall_sum <- full_dt[, .(n = .N, n_hq = sum(!exclude_train)),
                       by = .(enz_class, sub_class, sub_tier)][order(enz_class, sub_class, sub_tier)]
save_table(overall_sum, path_tsv_gz = file.path(OUT_MASTER, "step05_overall_summary.tsv"))

cat("\n=== STEP 05: OVERALL INTEGRATED SUMMARY ===\n")
print(overall_sum)
cat("\n=== STEP 05: SMALLMOL & MACRO SUBTYPE SHARES (HQ ENZYMES) ===\n")
print(scope_dist[sub_class %chin% c("SmallMol", "Macro", "NonMetabolic"),
                 .(scope, sub_class, sub_type, n, pct_within_subclass)])
log_msg("STEP 05", "Done.")
