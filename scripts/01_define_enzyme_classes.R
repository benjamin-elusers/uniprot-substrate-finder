# ==============================================================================
# scripts/01_define_enzyme_classes.R
#
# STEP 1 (ENZYME CLASSES, UNCHARACTERIZED FILTERING & SUBSET FLAGS):
# Parses UniProt GO terms (excluding GO root terms) for both euk_enz and
# euk_non, assigns the original 5-level `enz_class` (consensus, inferred,
# putative, nonenzyme, uncharacterized), applies curated protein-name filters
# to exclude uncharacterized, putative, and enzyme-family-derived proteins
# (e.g., regulatory subunits) from characterized non-enzymes, and flags
# pseudoenzymes without dropping them silently.
#
# Outputs (in output/01_enzyme_classes/):
#   - euk_enzyme_classes.parquet (7 concise columns)
#   - UNIPROT_EUK_FLAGS.parquet & .tsv.gz (19 columns: IDs + subset/filter flags)
#   - step01_class_summary.tsv (counts per source_set & enz_class)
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

setDTthreads(N_THREADS)
ensure_dir(OUT_ENZ_CLASS)

# --- 1. Curated protein-name filter patterns (matches legacy 06_build_reference_dataset.R)
PATTERN_NAME_UNCHAR <- paste0(
  "(?i)\\b(",
  "uncharacteri[sz]ed|unknown|hypothetical|unnamed|orphan|",
  "predicted protein|expressed protein|conserved protein|",
  "domain of unknown function|family with sequence similarity|",
  "open reading frame|upf\\d+|duf\\d+|c\\d+orf\\d+|kiaa\\d+",
  ")\\b"
)

PATTERN_NAME_PUTATIVE <- paste0(
  "(?i)\\b(putative|probable|possible|potential|predicted|candidate)\\b"
)

PATTERN_NAME_PSEUDO <- paste0(
  "(?i)\\b(",
  "inactive|pseudoenzyme|pseudokinase|pseudophosphatase|pseudoprotease|",
  "catalytically inactive|non-catalytic|enzyme-dead|kinase-dead",
  ")\\b"
)

PATTERN_NAME_ENZYME <- paste0(
  "(?i)\\b(",
  "enzyme|catalytic|proteasome|ribozyme|",
  "oxidoreductase|dehydrogenase|reductase|oxidase|oxygenase|monooxygenase|dioxygenase|",
  "hydroxylase|peroxidase|catalase|desaturase|dismutase|ferroxidase|cytochrome p450|",
  "transferase|kinase|phosphorylase|methylase|acetylase|transaminase|aminotransferase|",
  "transketolase|transaldolase|polymerase|primase|telomerase|glycosyltransferase|",
  "acyltransferase|palmitoyltransferase|methyltransferase|acetyltransferase|sulfotransferase|",
  "hydrolase|phosphatase|protease|peptidase|proteinase|endopeptidase|exopeptidase|",
  "aminopeptidase|carboxypeptidase|nuclease|endonuclease|exonuclease|dnase|rnase|",
  "ribonuclease|deoxyribonuclease|helicase|atpase|gtpase|ntpase|lipase|phospholipase|",
  "esterase|thioesterase|pectinesterase|glycosidase|glucosidase|galactosidase|mannosidase|",
  "chitinase|cellulase|amylase|amidase|deaminase|deacetylase|deubiquitinase|deubiquitinating|",
  "caspase|cathepsin|calpain|subtilisin|metalloprotease|metalloproteinase|sulfatase|",
  "pyrophosphatase|diphosphatase|triphosphatase|nucleotidase|urease|arginase|lactamase|",
  "lyase|decarboxylase|aldolase|dehydratase|hydratase|synthase|cyclase|anhydrase|",
  "aconitase|fumarase|enolase|eliminase|acetoacetase|",
  "isomerase|racemase|epimerase|mutase|tautomerase|topoisomerase|gyrase|rotamase|",
  "ligase|synthetase|carboxylase|",
  "translocase|flippase|floppase|scramblase",
  ")\\b"
)

# --- 2. Build exact GO:0003824 catalytic activity descendants -----------------
cat_go_ids <- get_go_descendants("GO:0003824", "MF")
log_msg("STEP 01", "Loaded %s GO:0003824 catalytic descendants from GO.db",
        format(length(cat_go_ids), big.mark = ","))

CLASS_COLS <- c(
  "accession", "organism_id", "lineage", "reviewed", "protein_existence", "protein_name",
  "enzyme_type", "confidence_score", "go_term", "flag_is_pseudo",
  "is_ref_proteome", "is_yeast", "is_human", "is_fungi", "is_metazoa"
)

process_classes <- function(parquet_path, role = c("enzyme", "nonenzyme")) {
  role <- match.arg(role)
  log_msg("STEP 01", "[%s] Reading %s", toupper(role), parquet_path)
  ds_cols <- names(open_dataset(parquet_path))
  dt <- as.data.table(read_parquet(parquet_path, col_select = intersect(CLASS_COLS, ds_cols)))
  dt <- dedup_accession(dt, label = role)

  log_msg("STEP 01", "[%s] Parsing GO terms for %s accessions...",
          toupper(role), format(nrow(dt), big.mark = ","))
  go_sum <- summarize_go_counts(dt, cat_go_ids)
  dt <- merge(dt, go_sum, by = "accession", all.x = TRUE, sort = FALSE)

  pname <- safe_chr(dt, "protein_name")
  lin   <- safe_chr(dt, "lineage")
  dt[, `:=`(
    source_set           = if (role == "enzyme") "euk_enz" else "euk_non",
    is_reviewed          = safe_lgl(dt, "reviewed"),
    is_pe12              = as.character(protein_existence) %chin% c("1", "2"),
    is_primate           = grepl("\\bPrimates\\b", lin),
    is_saccharomyces     = grepl("\\bSaccharomyces\\b", lin),
    is_saccharomycetales = grepl("\\bSaccharomycetales\\b", lin),
    is_unchar_go         = (n_mf == 0L),
    is_unchar_name       = grepl(PATTERN_NAME_UNCHAR, pname, perl = TRUE),
    is_putative_name     = grepl(PATTERN_NAME_PUTATIVE, pname, perl = TRUE),
    is_enzyme_name       = grepl(PATTERN_NAME_ENZYME, pname, perl = TRUE),
    is_pseudo_name       = grepl(PATTERN_NAME_PSEUDO, pname, perl = TRUE),
    has_catalytic_go     = (n_mf_cat > 0L)
  )]
  dt[, is_pseudo := safe_lgl(dt, "flag_is_pseudo") | is_pseudo_name]

  if (role == "enzyme") {
    dt[, enz_class := fcase(
      enzyme_type == "Enzyme",          "consensus",
      enzyme_type == "Inferred_Enzyme", "inferred",
      default =                         "putative"
    )]
    dt[, exclude_train := is_unchar_go | is_unchar_name | is_pseudo_name]
  } else {
    dt[, enz_class := fcase(
      is_unchar_go,                                   "uncharacterized",
      n_mf > 0L & n_mf_cat == 0L & !is_enzyme_name,   "nonenzyme",
      default =                                       "putative"
    )]
    dt[, exclude_train := is_unchar_go | is_unchar_name | is_putative_name |
         is_enzyme_name | has_catalytic_go]
  }

  dt[, enz_score := as.integer(confidence_score)]
  dt[, .(
    accession, organism_id, source_set, enz_class, enz_score,
    n_mf, n_mf_cat,
    is_reviewed, is_pe12, is_ref_proteome,
    is_yeast, is_human, is_primate, is_saccharomyces, is_saccharomycetales,
    is_fungi, is_metazoa,
    is_unchar_go, is_unchar_name, is_pseudo, is_putative_name,
    is_enzyme_name, has_catalytic_go, exclude_train
  )]
}

# --- 3. Process both sets & assemble unified tables ---------------------------
cls_enz <- process_classes(file.path(OUT_REF, "euk_enz.parquet"), role = "enzyme")
cls_non <- process_classes(file.path(OUT_REF, "euk_non.parquet"), role = "nonenzyme")

cls_all <- rbindlist(list(cls_enz, cls_non), use.names = TRUE)
rm(cls_enz, cls_non); invisible(gc())

if (uniqueN(cls_all$accession) != nrow(cls_all)) {
  stop("Duplicate accessions found after binding cls_enz and cls_non!")
}

# Table A: Concise Step 01 table (7 columns)
enz_class_tbl <- cls_all[, .(
  accession, organism_id, enz_class, enz_score, n_mf, n_mf_cat, exclude_train
)]

# Table B: Dedicated subset, clade holdout & filter flags table (19 columns)
flags_tbl <- cls_all[, .(
  accession, organism_id,
  is_reviewed, is_pe12, is_ref_proteome,
  is_yeast, is_human, is_primate, is_saccharomyces, is_saccharomycetales,
  is_fungi, is_metazoa,
  is_unchar_go, is_unchar_name, is_pseudo, is_putative_name,
  is_enzyme_name, has_catalytic_go, exclude_train
)]

# Table C: Summary counts per dataset & enz_class
step01_summary <- cls_all[, .(
  n_total         = .N,
  n_pe12          = sum(is_pe12),
  n_unchar_go     = sum(is_unchar_go),
  n_unchar_name   = sum(is_unchar_name),
  n_pseudo        = sum(is_pseudo),
  n_enzyme_name   = sum(is_enzyme_name),
  n_cat_go_pos    = sum(has_catalytic_go),
  n_exclude_train = sum(exclude_train),
  n_retained_hq   = sum(!exclude_train)
), by = .(source_set, enz_class)][order(source_set, enz_class)]

# --- 4. Save outputs ----------------------------------------------------------
save_table(enz_class_tbl, path_parquet = file.path(OUT_ENZ_CLASS, "euk_enzyme_classes.parquet"))
save_table(flags_tbl,
           path_tsv_gz  = file.path(OUT_ENZ_CLASS, "UNIPROT_EUK_FLAGS.tsv.gz"),
           path_parquet = file.path(OUT_ENZ_CLASS, "UNIPROT_EUK_FLAGS.parquet"))
save_table(step01_summary, path_tsv_gz = file.path(OUT_ENZ_CLASS, "step01_class_summary.tsv"))

cat("\n=== STEP 01 ENZYME CLASS SUMMARY ===\n")
print(step01_summary)
log_msg("STEP 01", "Done.")
