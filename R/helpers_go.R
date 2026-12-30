# ==============================================================================
# R/helpers_go.R
# Generic, reusable Gene Ontology (GO.db) DAG and UniProt GO string helpers.
# ==============================================================================

GO_ROOT_TERMS <- c(
  "GO:0003674", # molecular_function
  "GO:0008150", # biological_process
  "GO:0005575"  # cellular_component
)

get_go_descendants <- function(go_id, ont = c("MF", "BP")) {
  ont <- match.arg(ont)
  if (!requireNamespace("GO.db", quietly = TRUE) ||
      !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stop("Bioconductor packages 'GO.db' and 'AnnotationDbi' are required.")
  }
  offspring_map <- if (ont == "MF") GO.db::GOMFOFFSPRING else GO.db::GOBPOFFSPRING
  kids <- AnnotationDbi::as.list(offspring_map)[[go_id]]
  unique(c(go_id, kids[!is.na(kids)]))
}

build_standard_go_sets <- function() {
  list(
    # Direct catalytic activity (GO MF)
    cat_root         = get_go_descendants("GO:0003824", "MF"), # catalytic activity
    cat_protein      = get_go_descendants("GO:0140096", "MF"), # catalytic activity, acting on a protein
    cat_dna          = get_go_descendants("GO:0140097", "MF"), # catalytic activity, acting on DNA
    cat_rna          = get_go_descendants("GO:0140098", "MF"), # catalytic activity, acting on RNA
    cat_nucleic_acid = get_go_descendants("GO:0140640", "MF"), # catalytic activity, acting on a nucleic acid

    # Metabolic context (GO BP — enzyme-gated only)
    bp_small_mol     = get_go_descendants("GO:0044281", "BP"), # small molecule metabolic process

    # Binding terms (DIAGNOSTIC / BENCHMARK ONLY — never used for classification)
    bind_macro       = unique(c(get_go_descendants("GO:0005515", "MF"),  # protein binding
                                get_go_descendants("GO:0003676", "MF"))), # nucleic acid binding
    bind_sm_clean    = setdiff(
      get_go_descendants("GO:0036094", "MF"), # small molecule binding
      unique(c(get_go_descendants("GO:0000166", "MF"), # minus nucleotide binding
               get_go_descendants("GO:0032553", "MF"), # minus ribonucleotide binding
               get_go_descendants("GO:0005524", "MF"), # minus ATP binding
               get_go_descendants("GO:0005525", "MF"))) # minus GTP binding
    )
  )
}

# Fast vectorized UniProt GO string parser:
# Input format in `go_term`: "GO:0004069|ECO:0000250|F:term;GO:0005739|..."
# Excludes GO root terms and deduplicates (accession, go_id) before counting.
summarize_go_counts <- function(dt, cat_go_ids) {
  dt_base <- unique(data.table::data.table(
    accession = as.character(dt$accession),
    go_term   = data.table::fcoalesce(as.character(dt$go_term), "")
  ), by = "accession")

  dt_nonempty <- dt_base[nzchar(trimws(go_term))]

  if (nrow(dt_nonempty) == 0L) {
    return(data.table::data.table(
      accession        = dt_base$accession,
      n_mf             = 0L,
      n_bp             = 0L,
      n_cc             = 0L,
      n_go_total       = 0L,
      n_mf_cat         = 0L,
      has_only_root_go = FALSE
    ))
  }

  # Split semicolon-delimited GO entries into long format
  dt_long <- dt_nonempty[, .(entry = unlist(strsplit(go_term, ";", fixed = TRUE))), by = accession]
  dt_long[, entry := trimws(entry)]
  dt_long <- dt_long[nzchar(entry)]

  parts <- data.table::tstrsplit(dt_long$entry, "|", fixed = TRUE, fill = NA_character_)
  dt_long[, `:=`(
    go_id    = parts[[1L]],
    term_raw = if (length(parts) >= 3L) parts[[3L]] else NA_character_
  )]

  # Deduplicate (accession, go_id) so repeated ECO codes never double-count
  dt_long <- unique(dt_long, by = c("accession", "go_id"))

  dt_long[, `:=`(
    is_root = go_id %chin% GO_ROOT_TERMS,
    is_mf   = grepl("^F:", term_raw),
    is_bp   = grepl("^P:", term_raw),
    is_cc   = grepl("^C:", term_raw)
  )]
  dt_long[, is_mf_cat := is_mf & !is_root & (go_id %chin% cat_go_ids)]

  dt_sum <- dt_long[, .(
    n_mf             = sum(is_mf & !is_root, na.rm = TRUE),
    n_bp             = sum(is_bp & !is_root, na.rm = TRUE),
    n_cc             = sum(is_cc & !is_root, na.rm = TRUE),
    n_go_total       = sum(!is_root, na.rm = TRUE),
    n_mf_cat         = sum(is_mf_cat, na.rm = TRUE),
    n_root_only_hits = sum(is_root, na.rm = TRUE)
  ), by = accession]

  dt_sum[, has_only_root_go := (n_go_total == 0L & n_root_only_hits > 0L)]
  dt_sum[, n_root_only_hits := NULL]

  out <- merge(dt_base[, .(accession)], dt_sum, by = "accession", all.x = TRUE, sort = FALSE)
  for (col in c("n_mf", "n_bp", "n_cc", "n_go_total", "n_mf_cat")) {
    data.table::set(out, which(is.na(out[[col]])), col, 0L)
  }
  data.table::set(out, which(is.na(out[["has_only_root_go"]])), "has_only_root_go", FALSE)
  out
}

# Fast vectorized GO set membership checker returning one logical column per set.
flag_go_sets <- function(dt, go_sets) {
  acc_vec <- as.character(dt$accession)
  go_chr  <- data.table::fcoalesce(as.character(dt$go_term), "")

  go_list <- stringr::str_extract_all(go_chr, "GO:\\d{7}")
  go_long <- data.table::data.table(
    accession = rep(acc_vec, lengths(go_list)),
    go_id     = unlist(go_list, use.names = FALSE)
  )

  out <- data.table::data.table(accession = acc_vec)
  for (nm in names(go_sets)) {
    ids <- go_sets[[nm]]
    hit_acc <- unique(go_long[go_id %chin% ids, accession])
    data.table::set(out, j = nm, value = acc_vec %chin% hit_acc)
  }
  out
}
