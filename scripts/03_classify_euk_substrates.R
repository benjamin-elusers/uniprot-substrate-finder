# ==============================================================================
# scripts/03_classify_euk_substrates.R
#
# STEP 3 (SUBSTRATE CLASSIFICATION — EUKARYOTES):
# Applies the validated rules (prefer_macro_over_ntp = TRUE) to the structured
# evidence table from Step 02, writes a compact 10-column classified table plus
# summary tables by class, subtype, and evidence support pattern.
# ==============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))
source(file.path(ROOT_DIR, "R/helpers_substrates.R"))

setDTthreads(N_THREADS)
ensure_dir(OUT_CLASS)

log_msg("STEP 03", "Loading eukaryotic substrate evidence table...")
evid <- as.data.table(read_parquet(file.path(OUT_EVID, "euk_substrate_evidence.parquet")))
evid <- dedup_accession(evid, label = "euk_substrate_evidence")

cls <- classify_substrates(
  evid_dt               = evid,
  include_go            = TRUE,
  include_ec            = TRUE,
  include_rhea          = TRUE,
  include_pathway       = TRUE,
  prefer_macro_over_ntp = TRUE
)

# Compact per-source calls (for the extended Parquet table)
go_call <- fcase(
  evid$go_cat_macro & evid$go_bp_sm, "Macro", # direct catalysis wins over BP context
  evid$go_cat_macro,                 "Macro",
  evid$go_bp_sm,                     "SmallMol",
  default =                          "none"
)
ec_call <- fcase(
  evid$ec_has_conflict,  "Conflict",
  evid$ec_is_macro,      "Macro",
  evid$ec_is_nonmetab,   "NonMetabolic",
  evid$ec_is_sm,         "SmallMol",
  default =              "none"
)
rhea_call <- fcase(
  evid$rhea_has_conflict, "Conflict",
  evid$rhea_is_macro,     "Macro",
  evid$rhea_is_nonmetab,  "NonMetabolic",
  evid$rhea_is_sm,        "SmallMol",
  default =               "none"
)
path_call <- fcase(
  evid$path_is_macro & evid$path_is_sm, "Conflict",
  evid$path_is_macro,                   "Macro",
  evid$path_is_sm,                      "SmallMol",
  default =                             "none"
)

out_cls <- data.table(
  accession    = evid$accession,
  sub_class    = cls$sub_class,
  sub_type     = cls$sub_type,
  sub_tier     = cls$sub_tier,
  sub_sources  = cls$sub_sources,
  go_call      = go_call,
  ec_call      = ec_call,
  rhea_call    = rhea_call,
  path_call    = path_call,
  has_conflict = cls$has_conflict
)

save_table(out_cls, path_parquet = file.path(OUT_CLASS, "euk_substrate_classified.parquet"))

n_tot <- nrow(out_cls)
class_sum <- out_cls[, .(n = .N, pct = round(100 * .N / n_tot, 2)),
                     by = .(sub_class, sub_tier)][order(sub_class, sub_tier)]
subtype_sum <- out_cls[, .(n = .N, pct = round(100 * .N / n_tot, 2)),
                       by = .(sub_class, sub_type, sub_tier)][order(sub_class, -n)]
sup_sum <- out_cls[sub_class %chin% c("SmallMol", "Macro", "NonMetabolic"),
                   .(n = .N), by = .(sub_class, sub_tier, sub_sources)]
sup_sum[, pct_of_class := round(100 * n / sum(n), 2), by = sub_class]
setorder(sup_sum, sub_class, -n)

save_table(class_sum,   path_tsv_gz = file.path(OUT_CLASS, "step03_class_summary.tsv"))
save_table(subtype_sum, path_tsv_gz = file.path(OUT_CLASS, "step03_subtype_summary.tsv"))
save_table(sup_sum,     path_tsv_gz = file.path(OUT_CLASS, "step03_support_patterns.tsv"))

cat("\n=== STEP 03: CLASS x TIER SUMMARY ===\n")
print(class_sum)
log_msg("STEP 03", "Done.")
