# ==============================================================================
# config.R
# Single configuration file for uniprot-substrate-finder.
# Edit paths and thresholds here — no command-line arguments are used anywhere.
# ==============================================================================

# --- 1. Repository & Compute Settings -----------------------------------------
ROOT_DIR  <- "/media/benjamin/DATA/GitHub/uniprot-substrate-finder"
N_THREADS <- max(1L, parallel::detectCores() - 1L)

# --- 2. Upstream UniProt Extraction Inputs (from uniprot-enzyme-finder v30) ---
UP_RELEASE_TAG <- "2026_01_v30"
UP_ENZ_DIR <- "/media/benjamin/DATA/GitHub/uniprot-enzyme-finder/output/2026_01_v30/uniprot_enzymes_dataset"
UP_NON_DIR <- "/media/benjamin/DATA/GitHub/uniprot-enzyme-finder/output/2026_01_v30/uniprot_non_enzymes_dataset"

# --- 3. External Reference Data & Curated Lookup Tables -----------------------
RHEA_DIR            <- "/media/benjamin/DATA/GitHub/EnzymeCAGE/dataset/uncharacterized_yeast/rhea"
EXT_DIR             <- file.path(ROOT_DIR, "external_data")
TABLES_DIR          <- file.path(ROOT_DIR, "data_tables")
RHEA_MASTER_PATH <- file.path(EXT_DIR, "rhea_master_table.tsv.gz")
RHEA_SPARQL_PATH <- file.path(EXT_DIR, "rhea_sparql_flags.tsv.gz")
EC2GO_PATH       <- file.path(EXT_DIR, "ec2go")

# --- 4. Benchmark-Only Inputs (not required for the core pipeline) ------------
YEAST_UNIPROT_PATH <- "/media/benjamin/DATA/GitHub/EnzymeCAGE/dataset/uncharacterized_yeast/analysis/metabo/input/yeast_uniprot_annotations.tsv"
YEAST_MASTER_PATH  <- "/media/benjamin/DATA/GitHub/EnzymeCAGE/dataset/uncharacterized_yeast/analysis/metabo/input/yeast_curated_uncharacterized_enzymes_6066.tsv"

# --- 5. Pipeline Output Directories -------------------------------------------
OUT_REF       <- file.path(ROOT_DIR, "output/00_reference")
OUT_ENZ_CLASS <- file.path(ROOT_DIR, "output/01_enzyme_classes")
OUT_EVID      <- file.path(ROOT_DIR, "output/02_evidence")
OUT_CLASS     <- file.path(ROOT_DIR, "output/03_classified")
OUT_EXACT     <- file.path(ROOT_DIR, "output/04_exact_substrates")
OUT_MASTER    <- file.path(ROOT_DIR, "output/05_master")
OUT_FIG       <- file.path(ROOT_DIR, "output/06_figures")
BENCH_DIR     <- file.path(ROOT_DIR, "benchmarks")

# --- 6. Biological & QC Thresholds --------------------------------------------
# Reference enzymes: Enzyme or Inferred_Enzyme with confidence_score >= 50
THR_ENZ_MIN <- 50L

# Reference non-enzymes: Non_Enzyme / Structural_or_Transport, score in [-20, 45].
# Upper cap stays strictly below THR_ENZ_MIN (50) while recovering well-studied
# model-organism non-enzymes whose PE=1 (+10), KEGG/Reactome (+10), Misc_Exp (+5),
# and PDB (+10) bonuses push them into scores 25-40 despite zero catalytic score.
# Step 01 also exports `is_pe12` in UNIPROT_EUK_FLAGS for strict PE 1-2 subsetting.
THR_NON_MIN <- -20L
THR_NON_MAX <- 45L
NON_ENZ_PE  <- c("1", "2", "3")

# Taxon IDs used for convenience subset flags
YEAST_TAXIDS <- c("4932", "559292")
HUMAN_TAXID  <- "9606"

# Note: `enz_class` retains the original 5 levels:
#   consensus | inferred | putative | nonenzyme | uncharacterized
# Note: `exclude_train` flags uncharacterized/name-flagged/catalytic-GO
#   contaminants (and putative non-enzymes) for clean ML training.
