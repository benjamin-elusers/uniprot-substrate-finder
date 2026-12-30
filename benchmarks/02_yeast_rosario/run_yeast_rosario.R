# ==============================================================================
# benchmarks/02_yeast_rosario/run_yeast_rosario.R
# Standalone Benchmark 2: evaluates uniprot-substrate-finder against Rosario's
# manually curated yeast enzyme proteome (1,893 consensus+inferred enzymes;
# 1,816 labeled with Small metabolites / Proteins / DNA-RNA) AND audits
# enz_class alignment across all 6,066 yeast proteins.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(GO.db)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))
source(file.path(ROOT_DIR, "R/helpers_go.R"))
source(file.path(ROOT_DIR, "R/helpers_substrates.R"))
source(file.path(BENCH_DIR, "02_yeast_rosario/functions_rosario.R"))

setDTthreads(N_THREADS)
out_dir <- file.path(BENCH_DIR, "02_yeast_rosario/output")
ensure_dir(out_dir)
ensure_dir(OUT_EVID)

# --- 1. Build & save official Rhea + EC catalogs (reused in Checkpoint 3) -----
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

# --- 2. Load yeast inputs & extract structured substrate evidence -------------
log_msg("BENCH 02", "Loading yeast UniProt annotations & Rosario baseline...")
yeast_up <- fread(YEAST_UNIPROT_PATH, na.strings = c("", "NA", "NaN"))
yeast_ma <- fread(YEAST_MASTER_PATH,  na.strings = c("", "NA", "NaN"))

# Part A: enz_class (5-group) audit vs Rosario
part_a <- audit_enz_class_vs_rosario(yeast_ma, yeast_up)
save_table(part_a$xtab,        path_tsv_gz = file.path(out_dir, "yeast_enz_class_vs_rosario.tsv"))
save_table(part_a$char_xtab,   path_tsv_gz = file.path(out_dir, "yeast_enz_class_vs_rosario_char.tsv"))
save_table(part_a$nonenz_disc, path_tsv_gz = file.path(out_dir, "yeast_nonenzyme_rosario_discrepancies.tsv"))

cat("\n=== PART A: YEAST enz_class x ROSARIO ACTING_ON ===\n")
print(dcast(part_a$xtab, enz_class ~ rosario_class, value.var = "n", fill = 0L))
cat(sprintf("\nNon-enzyme entries labeled with a substrate by Rosario: %d\n", nrow(part_a$nonenz_disc)))

# Part B: Structured substrate evidence & Rosario benchmark on consensus+inferred
yeast_evid <- extract_substrate_evidence(
  dt              = yeast_up,
  go_sets         = go_sets,
  go_subtype_sets = go_subtype_sets,
  rhea_obj        = rhea_obj,
  ec_catalog      = ec_catalog,
  ec_rules_tbl    = ec_rules_tbl,
  unipathway_tbl  = unipathway_tbl,
  label           = "Yeast"
)
yeast_evid <- merge(yeast_evid,
                    unique(yeast_up[, .(accession, gene_primary, cc_pathway)], by = "accession"),
                    by = "accession", all.x = TRUE)

yb <- merge(
  yeast_ma[group %chin% c("consensus", "inferred") &
             acting_on_clean %chin% c("Small metabolites", "Proteins", "DNA/RNA"),
           .(accession, group, acting_on_clean)],
  yeast_evid,
  by = "accession", all.x = TRUE
)
yb[, `:=`(is_sm = (acting_on_clean == "Small metabolites"),
          is_macro = (acting_on_clean %chin% c("Proteins", "DNA/RNA")))]

# Individual criteria
indiv_tbl <- benchmark_individual_criteria(yb)
save_table(indiv_tbl, path_tsv_gz = file.path(out_dir, "yeast_individual_criteria.tsv"))

cat("\n=== PART B1: INDIVIDUAL CRITERIA VS ROSARIO (n = 1,816) ===\n")
print(indiv_tbl)

# Progressive combinations (both NonMetab_Cat policies)
combo_tbl <- benchmark_combinations(yb)
save_table(combo_tbl, path_tsv_gz = file.path(out_dir, "yeast_combination_benchmark.tsv"))

cat("\n=== PART B2: PROGRESSIVE COMBINATIONS VS ROSARIO ===\n")
print(combo_tbl)

# Detailed subtype cross-tab under default policy (#5 prefer_macro_over_ntp = TRUE)
cls_default <- classify_substrates(yb, TRUE, TRUE, TRUE, TRUE, prefer_macro_over_ntp = TRUE)
sub_xtab <- cbind(yb[, .(rosario_class = acting_on_clean)], cls_default[, .(sub_class, sub_type, sub_tier)])
sub_sum  <- sub_xtab[, .(n = .N), by = .(sub_class, sub_type, rosario_class)][order(sub_class, sub_type, -n)]
save_table(sub_sum, path_tsv_gz = file.path(out_dir, "yeast_subtype_vs_rosario.tsv"))

cat("\n=== PART B3: sub_class x sub_type VS ROSARIO (prefer_macro_over_ntp = TRUE) ===\n")
print(dcast(sub_sum, sub_class + sub_type ~ rosario_class, value.var = "n", fill = 0L))

# Full disagreement audit table (for human inspection)
dis_tbl <- extract_disagreement_audit(yb, cls_default)
save_table(dis_tbl, path_tsv_gz = file.path(out_dir, "yeast_substrate_disagreements.tsv"))

cat(sprintf("\n=== PART B4: DISAGREEMENTS / NONMETAB / CONFLICT / UNCLASSIFIED (n = %d) ===\n", nrow(dis_tbl)))
print(table(sub_class = dis_tbl$sub_class, rosario = dis_tbl$rosario_class))
log_msg("BENCH 02", "Done.")
