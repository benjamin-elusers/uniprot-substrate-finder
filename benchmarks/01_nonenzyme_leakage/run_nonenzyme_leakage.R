# ==============================================================================
# benchmarks/01_nonenzyme_leakage/run_nonenzyme_leakage.R
# Standalone QC benchmark: tests false-positive leakage of every substrate
# signal across all characterized HQ non-enzymes (enz_class == "nonenzyme" &
# !exclude_train).
# ==============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(stringr)
  library(GO.db)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))
source(file.path(ROOT_DIR, "R/helpers_go.R"))
source(file.path(BENCH_DIR, "01_nonenzyme_leakage/functions_leakage.R"))

setDTthreads(N_THREADS)
out_dir <- file.path(BENCH_DIR, "01_nonenzyme_leakage/output")
ensure_dir(out_dir)

# Load Step 01 table to identify retained characterized HQ non-enzymes
enz_cls <- as.data.table(read_parquet(
  file.path(OUT_ENZ_CLASS, "euk_enzyme_classes.parquet"),
  col_select = c("accession", "enz_class", "exclude_train")
))
keep_ids <- enz_cls[enz_class == "nonenzyme" & !exclude_train, accession]
log_msg("BENCH 01", "Retained characterized HQ non-enzymes: %s",
        format(length(keep_ids), big.mark = ","))

# Load only needed columns from euk_non.parquet
non_dt <- as.data.table(read_parquet(
  file.path(OUT_REF, "euk_non.parquet"),
  col_select = c("accession", "all_ec", "rhea_ids", "cc_pathway", "go_term")
))
non_dt <- non_dt[accession %chin% keep_ids]

go_sets <- build_standard_go_sets()
res <- compute_nonenzyme_leakage(non_dt, go_sets)

save_table(res, path_tsv_gz = file.path(out_dir, "nonenzyme_leakage_summary.tsv"))
cat("\n=== NON-ENZYME SUBSTRATE SIGNAL LEAKAGE (FPR) ===\n")
print(res)
log_msg("BENCH 01", "Done.")
