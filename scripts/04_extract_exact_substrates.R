# ==============================================================================
# scripts/04_extract_exact_substrates.R
#
# STEP 4 (COMPANION EXACT SUBSTRATE MOLECULES TABLE — 8 COLUMNS):
# Joins Rhea reaction IDs on all eukaryotic enzymes to the official Rhea master
# catalog (ChEBI IDs + names), keeping currency/cofactor molecules cleanly
# separated from main substrates and tagging every protein with `sub_evidence`:
#   - Exp       : STRICT_EXP on catalytic_activity or rhea_id
#   - Curated   : CURATED on catalytic_activity/rhea_id, OR reviewed Swiss-Prot
#   - Automated : TrEMBL automated rule-propagated Rhea annotations
# Guarantees exactly 1 row per unique accession (multi-Rhea merged with ';').
# ==============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(stringr)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))

setDTthreads(N_THREADS)
ensure_dir(OUT_EXACT)

# --- 1. Load minimal enzyme metadata + Step 03 sub_class + Rhea catalog -------
log_msg("STEP 04", "Loading Rhea reaction catalog and direction map...")
rdir <- fread(file.path(RHEA_DIR, "rhea-directions.tsv"))
id_map <- unique(rbindlist(list(
  rdir[, .(rhea_id = as.character(RHEA_ID_MASTER), rhea_master_id = as.character(RHEA_ID_MASTER))],
  rdir[, .(rhea_id = as.character(RHEA_ID_LR),     rhea_master_id = as.character(RHEA_ID_MASTER))],
  rdir[, .(rhea_id = as.character(RHEA_ID_RL),     rhea_master_id = as.character(RHEA_ID_MASTER))],
  rdir[, .(rhea_id = as.character(RHEA_ID_BI),     rhea_master_id = as.character(RHEA_ID_MASTER))]
)), by = "rhea_id")

rc <- fread(file.path(OUT_EVID, "rhea_reaction_catalog.tsv.gz"),
            select = c("rhea_master_id", "main_sub_name", "main_sub_chebi",
                       "cofactor_name", "cofactor_chebi"))
rc[, rhea_master_id := as.character(rhea_master_id)]

log_msg("STEP 04", "Loading enzyme Rhea annotations and Step 03 classes...")
enz <- as.data.table(read_parquet(
  file.path(OUT_REF, "euk_enz.parquet"),
  col_select = c("accession", "reviewed", "rhea_ids",
                 "catalytic_activity_eco_rk", "rhea_id_eco_rk")
))
enz <- dedup_accession(enz, label = "euk_enz")

cls <- as.data.table(read_parquet(
  file.path(OUT_CLASS, "euk_substrate_classified.parquet"),
  col_select = c("accession", "sub_class")
))
enz <- merge(enz, cls, by = "accession", all.x = TRUE)

# Keep only enzymes with at least one RHEA:<id>
enz_r <- enz[grepl("RHEA:\\d+", safe_chr(enz, "rhea_ids"))]
log_msg("STEP 04", "Enzymes with RHEA:<id>: %s / %s (%.1f%%)",
        format(nrow(enz_r), big.mark = ","),
        format(nrow(enz), big.mark = ","),
        100 * nrow(enz_r) / nrow(enz))

# Assign substrate-molecule evidence tier
enz_r[, sub_evidence := fcase(
  catalytic_activity_eco_rk == "STRICT_EXP" | rhea_id_eco_rk == "STRICT_EXP", "Exp",
  catalytic_activity_eco_rk == "CURATED"    | rhea_id_eco_rk == "CURATED" |
    safe_lgl(enz_r, "reviewed"),                                              "Curated",
  default =                                                                   "Automated"
)]

# --- 2. Expand ONLY RHEA:<id> -> master ID -> exact ChEBI names/IDs -----------
r_list <- lapply(str_extract_all(enz_r$rhea_ids, "(?<=RHEA:)\\d+"), unique)
r_long <- unique(data.table(
  accession = rep(enz_r$accession, lengths(r_list)),
  rhea_id   = unlist(r_list, use.names = FALSE)
))
r_long <- merge(r_long, id_map, by = "rhea_id", all.x = TRUE)
r_long[is.na(rhea_master_id), rhea_master_id := rhea_id]
r_long <- unique(r_long[, .(accession, rhea_master_id)])
r_long <- merge(r_long, rc, by = "rhea_master_id", all.x = TRUE)

# Fast helper to deduplicate semicolon-joined tokens cleanly per accession
merge_tokens <- function(x) {
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) return("")
  if (length(x) == 1L) return(x)
  toks <- unique(unlist(strsplit(x, ";", fixed = TRUE), use.names = FALSE))
  toks <- toks[nzchar(toks)]
  paste(toks, collapse = ";")
}

# Fast path: single-reaction accessions (majority of eukaryotes!) need zero strsplit!
acc_n <- r_long[, .N, by = accession]
single_acc <- acc_n[N == 1L, accession]
multi_acc  <- acc_n[N > 1L,  accession]

log_msg("STEP 04", "Collapsing substrates: %s single-Rhea + %s multi-Rhea accessions...",
        format(length(single_acc), big.mark = ","),
        format(length(multi_acc), big.mark = ","))

res_single <- r_long[accession %chin% single_acc, .(
  accession,
  rhea_ids       = paste0("RHEA:", rhea_master_id),
  main_sub_name  = fcoalesce(main_sub_name,  ""),
  main_sub_chebi = fcoalesce(main_sub_chebi, ""),
  cofactor_name  = fcoalesce(cofactor_name,  ""),
  cofactor_chebi = fcoalesce(cofactor_chebi, "")
)]

if (length(multi_acc) > 0L) {
  res_multi <- r_long[accession %chin% multi_acc, .(
    rhea_ids       = paste(paste0("RHEA:", sort(unique(rhea_master_id))), collapse = ";"),
    main_sub_name  = merge_tokens(main_sub_name),
    main_sub_chebi = merge_tokens(main_sub_chebi),
    cofactor_name  = merge_tokens(cofactor_name),
    cofactor_chebi = merge_tokens(cofactor_chebi)
  ), by = accession]
  exact_agg <- rbindlist(list(res_single, res_multi), use.names = TRUE)
} else {
  exact_agg <- res_single
}

exact_tbl <- merge(
  enz_r[, .(accession, sub_class, sub_evidence)],
  exact_agg,
  by = "accession", all.x = TRUE
)
setcolorder(exact_tbl, c("accession", "sub_class", "sub_evidence", "rhea_ids",
                         "main_sub_name", "main_sub_chebi",
                         "cofactor_name", "cofactor_chebi"))

# Assert strict 1-row-per-accession invariant
if (uniqueN(exact_tbl$accession) != nrow(exact_tbl)) {
  stop("Duplicate accessions in UNIPROT_EUK_EXACT_SUBSTRATES!")
}

# --- 3. Save outputs & summary ------------------------------------------------
save_table(exact_tbl,
           path_tsv_gz  = file.path(OUT_EXACT, "UNIPROT_EUK_EXACT_SUBSTRATES.tsv.gz"),
           path_parquet = file.path(OUT_EXACT, "UNIPROT_EUK_EXACT_SUBSTRATES.parquet"))

exact_sum <- exact_tbl[, .(
  n_proteins     = .N,
  n_with_main_sm = sum(nzchar(main_sub_chebi)),
  pct_main_sm    = round(100 * mean(nzchar(main_sub_chebi)), 1),
  n_with_cofact  = sum(nzchar(cofactor_chebi)),
  pct_cofact     = round(100 * mean(nzchar(cofactor_chebi)), 1)
), by = .(sub_class, sub_evidence)][order(sub_class, sub_evidence)]

save_table(exact_sum, path_tsv_gz = file.path(OUT_EXACT, "step04_exact_summary.tsv"))
cat("\n=== STEP 04: EXACT SUBSTRATES COVERAGE SUMMARY ===\n")
print(exact_sum)
log_msg("STEP 04", "Done.")
