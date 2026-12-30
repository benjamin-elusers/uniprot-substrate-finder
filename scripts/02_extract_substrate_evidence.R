# ==============================================================================
# scripts/02_extract_substrate_evidence.R
#
# STEP 2 (STRUCTURED SUBSTRATE EVIDENCE EXTRACTION — EUKARYOTES):
# Builds official Rhea & EC catalogs (saved for inspection), extracts GO DAG,
# EC, structured Rhea, and UniPathway evidence for all 2.17M eukaryotic enzymes.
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
source(file.path(ROOT_DIR, "R/helpers_substrates.R"))

setDTthreads(N_THREADS)
ensure_dir(OUT_EVID)

# --- 1. Load curated tables & build reference catalogs ------------------------
unipathway_tbl <- fread(file.path(TABLES_DIR, "unipathway_categories.tsv"))
ec_rules_tbl   <- fread(file.path(TABLES_DIR, "ec_substrate_rules.tsv"))
ntp_tbl        <- fread(file.path(TABLES_DIR, "rhea_ntp_hydrolysis.tsv"))
currency_tbl   <- fread(file.path(TABLES_DIR, "currency_chebi.tsv"))
carrier_tbl    <- fread(file.path(TABLES_DIR, "rhea_protein_carriers.tsv"))
sm_polymer_tbl  <- fread(file.path(TABLES_DIR, "rhea_smallmol_polymers.tsv"))
go_subtype_tbl  <- fread(file.path(TABLES_DIR, "go_subtype_rules.tsv"))

go_sets         <- build_standard_go_sets()
go_subtype_sets <- build_go_subtype_sets(go_subtype_tbl)

rhea_obj <- build_rhea_catalog(
  rhea_master_path = RHEA_MASTER_PATH,
  rhea_sparql_path = RHEA_SPARQL_PATH,
  rhea_dir         = RHEA_DIR,
  ntp_tbl          = ntp_tbl,
  currency_tbl     = currency_tbl,
  carrier_tbl      = carrier_tbl,
  sm_polymer_tbl   = sm_polymer_tbl,
  go_sets          = go_sets
)

ec_catalog <- build_ec_catalog(
  ec2go_path   = EC2GO_PATH,
  ec_rules_tbl = ec_rules_tbl,
  rhea_dir     = RHEA_DIR,
  rhea_catalog = rhea_obj$catalog,
  go_sets      = go_sets
)

save_table(rhea_obj$catalog, path_tsv_gz = file.path(OUT_EVID, "rhea_reaction_catalog.tsv.gz"))
save_table(ec_catalog,       path_tsv_gz = file.path(OUT_EVID, "ec_substrate_catalog.tsv.gz"))

# --- 2. Extract evidence across all eukaryotic enzymes ------------------------
want_cols <- c("accession", "organism_id", "enzyme_type", "confidence_score",
               "protein_name", "all_ec", "ec", "rhea_ids", "cc_pathway", "go_term")
p_enz <- file.path(OUT_REF, "euk_enz.parquet")
ds_cols <- names(open_dataset(p_enz))
euk_enz <- as.data.table(read_parquet(p_enz, col_select = intersect(want_cols, ds_cols)))

euk_evid <- extract_substrate_evidence(
  dt              = euk_enz,
  go_sets         = go_sets,
  go_subtype_sets = go_subtype_sets,
  rhea_obj        = rhea_obj,
  ec_catalog      = ec_catalog,
  ec_rules_tbl    = ec_rules_tbl,
  unipathway_tbl  = unipathway_tbl,
  label           = "Eukaryotes"
)

save_table(euk_evid, path_parquet = file.path(OUT_EVID, "euk_substrate_evidence.parquet"))

evid_summary <- data.table(
  feature = c("go_cat_macro", "go_cat_prot", "go_cat_dna", "go_cat_rna", "go_bp_sm",
              "ec_is_macro", "ec_is_sm", "ec_is_nonmetab", "ec_has_conflict",
              "rhea_is_macro", "rhea_is_sm", "rhea_is_nonmetab", "rhea_has_conflict",
              "path_is_sm", "path_is_macro"),
  n_pos = sapply(c("go_cat_macro", "go_cat_prot", "go_cat_dna", "go_cat_rna", "go_bp_sm",
                   "ec_is_macro", "ec_is_sm", "ec_is_nonmetab", "ec_has_conflict",
                   "rhea_is_macro", "rhea_is_sm", "rhea_is_nonmetab", "rhea_has_conflict",
                   "path_is_sm", "path_is_macro"),
                 function(col) sum(euk_evid[[col]], na.rm = TRUE))
)
evid_summary[, pct := round(100 * n_pos / nrow(euk_evid), 2)]
save_table(evid_summary, path_tsv_gz = file.path(OUT_EVID, "step02_evidence_summary.tsv"))
print(evid_summary)
log_msg("STEP 02", "Done.")
