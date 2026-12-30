# ==============================================================================
# scripts/util_map_taxonomy.R
#
# STANDALONE UTILITY (NO CLI ARGUMENTS):
# Demonstrates attaching organism_name, kingdom, lineage, and clade holdout
# flags from `UNIPROT_EUK_TAXONOMY.tsv` onto the compact 10-column master table
# via `organism_id` without bloating the gzipped TSV deliverables.
#
# Toggle WRITE_MAPPED_PARQUET <- TRUE below to export a lineage-enriched Parquet.
# ==============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))

setDTthreads(N_THREADS)

WRITE_MAPPED_PARQUET <- FALSE
OUT_MAPPED_PATH <- file.path(OUT_MASTER, "UNIPROT_EUK_SUBSTRATE_MASTER_WITH_TAXONOMY.parquet")

log_msg("TAX MAP", "Reading master table and attaching UNIPROT_EUK_TAXONOMY.tsv...")
master <- fread(
  file.path(OUT_MASTER, "UNIPROT_EUK_SUBSTRATE_MASTER.tsv.gz"),
  sep = "\t",
  colClasses = list(character = "organism_id")
)
mapped <- attach_taxonomy(
  master,
  cols = c("organism_name", "kingdom", "lineage",
           "is_primate", "is_saccharomyces", "is_saccharomycetales")
)
log_msg("TAX MAP", "Mapped %s rows x %d cols with 0 unmatched organism_id values.",
        format(nrow(mapped), big.mark = ","), ncol(mapped))

cat("\n=== COUNTS BY KINGDOM ===\n")
print(mapped[, .(
  n_organisms = uniqueN(organism_id),
  n_total     = .N,
  n_train_enz = sum(train_enzyme != "exclude"),
  n_train_sub = sum(train_substrate != "exclude")
), by = kingdom][order(-n_total)])

cat("\n=== CLADE HOLDOUT COUNTS ===\n")
clade_sum <- data.table(
  clade = c("Primates", "Saccharomycetales", "Saccharomyces"),
  n_organisms = c(
    mapped[is_primate == TRUE, uniqueN(organism_id)],
    mapped[is_saccharomycetales == TRUE, uniqueN(organism_id)],
    mapped[is_saccharomyces == TRUE, uniqueN(organism_id)]
  ),
  n_total = c(
    mapped[is_primate == TRUE, .N],
    mapped[is_saccharomycetales == TRUE, .N],
    mapped[is_saccharomyces == TRUE, .N]
  ),
  n_train_enz = c(
    mapped[is_primate == TRUE & train_enzyme != "exclude", .N],
    mapped[is_saccharomycetales == TRUE & train_enzyme != "exclude", .N],
    mapped[is_saccharomyces == TRUE & train_enzyme != "exclude", .N]
  ),
  n_train_sub = c(
    mapped[is_primate == TRUE & train_substrate != "exclude", .N],
    mapped[is_saccharomycetales == TRUE & train_substrate != "exclude", .N],
    mapped[is_saccharomyces == TRUE & train_substrate != "exclude", .N]
  )
)
print(clade_sum)

if (isTRUE(WRITE_MAPPED_PARQUET)) {
  save_table(mapped, path_parquet = OUT_MAPPED_PATH)
}
log_msg("TAX MAP", "Done.")
