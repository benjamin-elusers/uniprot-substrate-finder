# ==============================================================================
# R/helpers_substrates.R
# Specialized structured annotation helpers for:
#   1. Official Rhea ontology catalog (SPARQL compound classes + isTransport +
#      rhea2go + currency/carrier/small-mol-polymer tables + exact ChEBI lists)
#   2. EC catalog (explicit IUBMB rules + ec2go + rhea2ec consensus)
#   3. GO BP chemical subtype descendant sets
#   4. Unified evidence extraction & substrate classification (Yeast & Eukaryotes)
#
# Vocabulary:
#   sub_class : SmallMol | Macro | NonMetabolic | Conflict | Unclassified | non_catalytic
#   sub_type  :
#     - SmallMol     : Lipid | AminoAcid | Carbohydrate | Cofactor_Vit |
#                      Nucleotide | OrganicAcid | SmallMol_Other (7 levels)
#     - Macro        : Protein | DNA | RNA | Macro_Other | DNA_RNA | Prot_NA
#     - NonMetabolic : Currency_Only
#     - Other        : Conflict | Unclassified | none
#   sub_tier  : Gold (>=2 concordant sources) | Silver (1 source) | Excluded | Unclassified
# ==============================================================================

# --- 1. Build GO BP small-molecule chemical subtype sets ----------------------
build_go_subtype_sets <- function(go_subtype_tbl) {
  out <- list()
  for (i in seq_len(nrow(go_subtype_tbl))) {
    gid  <- go_subtype_tbl$go_id[i]
    ont  <- go_subtype_tbl$ontology[i]
    st   <- go_subtype_tbl$sub_type[i]
    excl <- go_subtype_tbl$exclude_go_ids[i]

    ids <- get_go_descendants(gid, ont)
    if (!is.na(excl) && nzchar(excl)) {
      excl_ids <- trimws(unlist(strsplit(excl, ";", fixed = TRUE)))
      drop <- unique(unlist(lapply(excl_ids, function(e) get_go_descendants(e, ont))))
      ids <- setdiff(ids, drop)
    }
    out[[st]] <- unique(c(out[[st]], ids))
  }
  out
}

# --- 2. Build Official Rhea Master Reaction Catalog ---------------------------
build_rhea_catalog <- function(rhea_master_path, rhea_sparql_path, rhea_dir,
                               ntp_tbl, currency_tbl, carrier_tbl,
                               sm_polymer_tbl, go_sets) {
  log_msg("RHEA", "Building official Rhea master reaction catalog...")

  # 2a. Map every directional Rhea ID (MASTER, LR, RL, BI) -> master ID
  rdir <- data.table::fread(file.path(rhea_dir, "rhea-directions.tsv"))
  id_map <- unique(data.table::rbindlist(list(
    rdir[, .(rhea_id = as.character(RHEA_ID_MASTER), rhea_master_id = as.character(RHEA_ID_MASTER))],
    rdir[, .(rhea_id = as.character(RHEA_ID_LR),     rhea_master_id = as.character(RHEA_ID_MASTER))],
    rdir[, .(rhea_id = as.character(RHEA_ID_RL),     rhea_master_id = as.character(RHEA_ID_MASTER))],
    rdir[, .(rhea_id = as.character(RHEA_ID_BI),     rhea_master_id = as.character(RHEA_ID_MASTER))]
  )), by = "rhea_id")

  # 2b. Master REST table (equation, aligned ChEBI names/IDs, EC)
  rm <- data.table::fread(rhea_master_path, quote = "")
  data.table::setnames(rm, c("rhea_acc", "equation", "chebi_names", "chebi_ids_rest", "ec_rhea"))
  rm[, rhea_master_id := sub("^RHEA:", "", rhea_acc)]

  # 2c. SPARQL RDF ontology flags (isTransport + compound subclasses)
  sp <- data.table::fread(rhea_sparql_path, quote = "")
  data.table::setnames(sp, c("rhea_id_raw", "is_transport_raw", "compound_types_raw",
                             "chebi_ids_sp_raw", "compound_names_raw"))
  clean_sp <- function(x) trimws(gsub('^"|"$', "", trimws(as.character(x))))
  sp[, `:=`(
    rhea_master_id = gsub('"', "", sub("\\^\\^.*$", "", clean_sp(rhea_id_raw)), fixed = TRUE),
    is_transport   = grepl("true", is_transport_raw, fixed = TRUE),
    compound_types = clean_sp(compound_types_raw),
    chebi_ids_sp   = gsub("_", ":", clean_sp(chebi_ids_sp_raw)),
    compound_names = clean_sp(compound_names_raw)
  )]
  sp <- unique(sp[, .(rhea_master_id, is_transport, compound_types, chebi_ids_sp, compound_names)],
               by = "rhea_master_id")

  cat_dt <- merge(rm, sp, by = "rhea_master_id", all.x = TRUE)
  n_sp_matched <- sum(!is.na(cat_dt$is_transport))
  log_msg("RHEA", "Matched SPARQL ontology flags for %s / %s master reactions",
          format(n_sp_matched, big.mark = ","), format(nrow(cat_dt), big.mark = ","))
  cat_dt[is.na(is_transport), is_transport := FALSE]
  cat_dt[, compound_types := data.table::fcoalesce(compound_types, "")]
  cat_dt[, compound_names := data.table::fcoalesce(compound_names, "")]

  # 2d. Join rhea2go.tsv -> GO DAG macromolecule flags
  r2go <- data.table::fread(file.path(rhea_dir, "rhea2go.tsv"))
  r2go[, rhea_master_id := as.character(MASTER_ID)]
  r2go_agg <- r2go[, .(
    rhea_go_prot = any(ID %chin% go_sets$cat_protein),
    rhea_go_dna  = any(ID %chin% go_sets$cat_dna),
    rhea_go_rna  = any(ID %chin% go_sets$cat_rna),
    rhea_go_na   = any(ID %chin% go_sets$cat_nucleic_acid)
  ), by = rhea_master_id]
  cat_dt <- merge(cat_dt, r2go_agg, by = "rhea_master_id", all.x = TRUE)
  for (col in c("rhea_go_prot", "rhea_go_dna", "rhea_go_rna", "rhea_go_na")) {
    data.table::set(cat_dt, which(is.na(cat_dt[[col]])), col, FALSE)
  }

  # 2e. Split ChEBI IDs & names into main_sub vs currency/cofactor (aligned 1-to-1)
  currency_ids <- unique(currency_tbl$chebi_id)
  id_list   <- strsplit(data.table::fcoalesce(cat_dt$chebi_ids_rest, ""), ";", fixed = TRUE)
  name_list <- strsplit(data.table::fcoalesce(cat_dt$chebi_names, ""),    ";", fixed = TRUE)

  n_rxn <- nrow(cat_dt)
  has_noncurr_chebi  <- logical(n_rxn)
  all_chebi_currency <- logical(n_rxn)
  main_sub_chebi     <- character(n_rxn)
  main_sub_name      <- character(n_rxn)
  cofactor_chebi     <- character(n_rxn)
  cofactor_name      <- character(n_rxn)

  for (i in seq_len(n_rxn)) {
    ids <- id_list[[i]]
    nms <- name_list[[i]]
    ok  <- nzchar(ids)
    ids <- ids[ok]
    if (length(ids) == 0L) next
    # Guard against mismatched lengths (use NA if needed)
    if (length(nms) != length(ok)) {
      nms <- if (length(nms) >= length(ids)) nms[seq_along(ids)] else c(nms, rep("", length(ids) - length(nms)))
    } else {
      nms <- nms[ok]
    }
    keep_u <- !duplicated(ids)
    ids <- ids[keep_u]
    nms <- nms[keep_u]

    is_cur <- ids %chin% currency_ids
    has_noncurr_chebi[i]  <- any(!is_cur)
    all_chebi_currency[i] <- all(is_cur)
    if (any(!is_cur)) {
      main_sub_chebi[i] <- paste(ids[!is_cur], collapse = ";")
      main_sub_name[i]  <- paste(nms[!is_cur], collapse = ";")
    }
    if (any(is_cur)) {
      cofactor_chebi[i] <- paste(ids[is_cur], collapse = ";")
      cofactor_name[i]  <- paste(nms[is_cur], collapse = ";")
    }
  }

  # 2f. Identify RDF compound classes (excluding small-mol repeating-unit polymers)
  has_rdf_poly <- grepl("Polymer", cat_dt$compound_types, fixed = TRUE)
  has_rdf_prot <- grepl("GenericPolypeptide", cat_dt$compound_types, fixed = TRUE)
  has_rdf_na   <- grepl("GenericPolynucleotide", cat_dt$compound_types, fixed = TRUE)

  eq_lower <- tolower(cat_dt$equation)

  # Exclude variable-chain small molecules tagged as rh:Polymer by Rhea RDF
  # (ubiquinone, polyprenols, dolichols, polyphosphate, folylpolyglutamate)
  smp_pats <- tolower(sm_polymer_tbl$pattern)
  is_smallmol_polymer <- has_rdf_poly & vapply(eq_lower, function(s) {
    any(vapply(smp_pats, function(p) grepl(p, s, fixed = TRUE), logical(1L)))
  }, logical(1L))
  has_true_poly <- has_rdf_poly & !is_smallmol_polymer

  # Check if GenericPolypeptide is purely a known redox/acyl carrier partner
  # (e.g. cyt b5, ferredoxin, ACP, ETF) paired with a real non-currency small molecule
  carrier_pats <- tolower(carrier_tbl$carrier_pattern)
  is_carrier_rxn <- vapply(eq_lower, function(s) {
    any(vapply(carrier_pats, function(p) grepl(p, s, fixed = TRUE), logical(1L)))
  }, logical(1L))

  ntp_ids <- as.character(ntp_tbl$rhea_master_id)
  is_explicit_ntp <- cat_dt$rhea_master_id %chin% ntp_ids

  has_true_prot <- cat_dt$rhea_go_prot | (has_rdf_prot & !(is_carrier_rxn & has_noncurr_chebi))
  has_true_na   <- cat_dt$rhea_go_na | has_rdf_na
  is_currency_only <- is_explicit_ntp |
    (all_chebi_currency & !has_true_poly & !has_true_prot & !has_true_na)

  # Split true polymer subtypes (polysaccharides/glycans vs NA vs protein)
  poly_is_na   <- has_true_poly & grepl("\\bdna\\b|\\brna\\b|oligonucleotide|polynucleotide|nucleic acid", eq_lower)
  poly_is_prot <- has_true_poly & grepl("\\bprotein\\b|\\bpeptide\\b|polypeptide|histone|ubiquitin", eq_lower)

  txt_dna <- grepl("\\bdna\\b|deoxyribo", eq_lower)
  txt_rna <- grepl("\\brna\\b|\\bmrna\\b|\\btrna\\b|\\brrna\\b|\\bsnrna\\b|ribo-", eq_lower)

  cat_dt[, `:=`(
    has_noncurr_chebi   = has_noncurr_chebi,
    is_smallmol_polymer = is_smallmol_polymer,
    is_carrier_rxn      = is_carrier_rxn,
    is_currency_only    = is_currency_only,
    has_rdf_poly        = has_rdf_poly,
    has_true_poly       = has_true_poly,
    has_rdf_prot        = has_rdf_prot,
    has_rdf_na          = has_rdf_na,
    main_sub_chebi      = main_sub_chebi,
    main_sub_name       = main_sub_name,
    cofactor_chebi      = cofactor_chebi,
    cofactor_name       = cofactor_name,
    rhea_class = data.table::fcase(
      is_transport | is_currency_only,                           "NonMetabolic",
      has_true_prot | has_true_na | has_true_poly,               "Macro",
      has_noncurr_chebi | is_smallmol_polymer,                   "SmallMol",
      default =                                                  "Unclassified"
    ),
    rhea_subtype = data.table::fcase(
      is_transport | is_currency_only,                                        "Currency_Only",
      (has_true_prot | poly_is_prot) & (has_true_na | poly_is_na),            "Prot_NA",
      (has_true_na | poly_is_na) & (cat_dt$rhea_go_dna & cat_dt$rhea_go_rna), "DNA_RNA",
      (has_true_na | poly_is_na) & (cat_dt$rhea_go_dna | (txt_dna & !txt_rna)), "DNA",
      (has_true_na | poly_is_na) & (cat_dt$rhea_go_rna | (txt_rna & !txt_dna)), "RNA",
      has_true_na | poly_is_na,                                               "DNA_RNA",
      has_true_prot | poly_is_prot,                                           "Protein",
      has_true_poly,                                                          "Macro_Other",
      has_noncurr_chebi | is_smallmol_polymer,                                "SmallMol_Other",
      default =                                                               "Unclassified"
    )
  )]

  log_msg("RHEA", "Catalog built: %s master reactions | SmallMol=%s (incl. %s sm-polymers) | Macro=%s | NonMetabolic=%s | Transport=%s",
          format(nrow(cat_dt), big.mark = ","),
          format(sum(cat_dt$rhea_class == "SmallMol"), big.mark = ","),
          format(sum(cat_dt$is_smallmol_polymer), big.mark = ","),
          format(sum(cat_dt$rhea_class == "Macro"), big.mark = ","),
          format(sum(cat_dt$rhea_class == "NonMetabolic"), big.mark = ","),
          format(sum(cat_dt$is_transport), big.mark = ","))

  list(catalog = cat_dt, id_map = id_map)
}

# --- 3. Build EC Substrate Catalog (rules + ec2go + rhea2ec) ------------------
build_ec_catalog <- function(ec2go_path, ec_rules_tbl, rhea_dir, rhea_catalog, go_sets) {
  log_msg("EC", "Building EC catalog from rules + ec2go + rhea2ec...")

  lines <- readLines(ec2go_path, warn = FALSE)
  lines <- lines[startsWith(lines, "EC:")]
  ec_go_dt <- data.table::data.table(
    ec_num = sub("^EC:([^ ]+)\\s*>.*$", "\\1", lines),
    go_id  = sub("^.*;\\s*(GO:\\d{7}).*$", "\\1", lines)
  )
  ec_go_agg <- ec_go_dt[, .(
    go_prot = any(go_id %chin% go_sets$cat_protein),
    go_dna  = any(go_id %chin% go_sets$cat_dna),
    go_rna  = any(go_id %chin% go_sets$cat_rna),
    go_na   = any(go_id %chin% go_sets$cat_nucleic_acid)
  ), by = ec_num]

  r2ec <- data.table::fread(file.path(rhea_dir, "rhea2ec.tsv"))
  r2ec[, rhea_master_id := as.character(MASTER_ID)]
  r2ec <- merge(r2ec[, .(ec_num = as.character(ID), rhea_master_id)],
                rhea_catalog[, .(rhea_master_id, rhea_class, rhea_subtype)],
                by = "rhea_master_id", all.x = TRUE)
  ec_rhea_agg <- r2ec[, .(
    rhea_any_macro    = any(rhea_class == "Macro", na.rm = TRUE),
    rhea_any_sm       = any(rhea_class == "SmallMol", na.rm = TRUE),
    rhea_any_nonmetab = any(rhea_class == "NonMetabolic", na.rm = TRUE),
    rhea_sub_prot     = any(rhea_subtype == "Protein", na.rm = TRUE),
    rhea_sub_dna      = any(rhea_subtype == "DNA", na.rm = TRUE),
    rhea_sub_rna      = any(rhea_subtype == "RNA", na.rm = TRUE),
    rhea_sub_other    = any(rhea_subtype == "Macro_Other", na.rm = TRUE)
  ), by = ec_num]

  all_ecs <- sort(unique(c(ec_go_agg$ec_num, ec_rhea_agg$ec_num)))
  ec_cat <- data.table::data.table(ec_num = all_ecs)
  ec_cat <- merge(ec_cat, ec_go_agg, by = "ec_num", all.x = TRUE)
  ec_cat <- merge(ec_cat, ec_rhea_agg, by = "ec_num", all.x = TRUE)
  for (col in names(ec_cat)[-1L]) {
    data.table::set(ec_cat, which(is.na(ec_cat[[col]])), col, FALSE)
  }

  # Apply explicit curated rules (exact first, then longest prefix)
  ec_cat[, `:=`(rule_class = NA_character_, rule_subtype = NA_character_)]
  rules_ord <- data.table::copy(ec_rules_tbl)
  rules_ord[, ord := data.table::fifelse(match_type == "exact", 1L, 2L)]
  rules_ord[, pat_len := nchar(ec_pattern)]
  data.table::setorder(rules_ord, ord, -pat_len)

  for (i in seq_len(nrow(rules_ord))) {
    pat <- rules_ord$ec_pattern[i]
    mt  <- rules_ord$match_type[i]
    hit <- is.na(ec_cat$rule_class) &
      if (mt == "exact") ec_cat$ec_num == pat else startsWith(ec_cat$ec_num, pat)
    if (any(hit)) {
      data.table::set(ec_cat, which(hit), "rule_class",   rules_ord$sub_class[i])
      data.table::set(ec_cat, which(hit), "rule_subtype", rules_ord$sub_type[i])
    }
  }

  ec_cat[, `:=`(
    ec_class = data.table::fcase(
      !is.na(rule_class),                                                    rule_class,
      go_prot | go_na,                                                       "Macro",
      rhea_any_macro & !rhea_any_sm & !rhea_any_nonmetab,                    "Macro",
      rhea_any_nonmetab & !rhea_any_macro & !rhea_any_sm,                    "NonMetabolic",
      rhea_any_sm & !rhea_any_macro & !rhea_any_nonmetab,                    "SmallMol",
      grepl("^(?:1|4)\\.", ec_num) & !rhea_any_macro & !rhea_any_nonmetab,   "SmallMol",
      default =                                                              "Unclassified"
    ),
    ec_subtype = data.table::fcase(
      !is.na(rule_subtype),                                                  rule_subtype,
      go_prot & go_na,                                                       "Prot_NA",
      go_dna & go_rna,                                                       "DNA_RNA",
      go_dna,                                                                "DNA",
      go_rna,                                                                "RNA",
      go_na,                                                                 "DNA_RNA",
      go_prot,                                                               "Protein",
      rhea_any_macro & !rhea_any_sm & rhea_sub_dna & rhea_sub_rna,           "DNA_RNA",
      rhea_any_macro & !rhea_any_sm & rhea_sub_dna,                          "DNA",
      rhea_any_macro & !rhea_any_sm & rhea_sub_rna,                          "RNA",
      rhea_any_macro & !rhea_any_sm & rhea_sub_prot,                         "Protein",
      rhea_any_macro & !rhea_any_sm & rhea_sub_other,                        "Macro_Other",
      rhea_any_nonmetab & !rhea_any_macro & !rhea_any_sm,                    "Currency_Only",
      rhea_any_sm & !rhea_any_macro & !rhea_any_nonmetab,                    "SmallMol_Other",
      grepl("^(?:1|4)\\.", ec_num) & !rhea_any_macro & !rhea_any_nonmetab,   "SmallMol_Other",
      default =                                                              "Unclassified"
    ),
    ec_source = data.table::fcase(
      !is.na(rule_class), "rule",
      go_prot | go_na,    "ec2go",
      rhea_any_macro | rhea_any_sm | rhea_any_nonmetab, "rhea2ec",
      grepl("^(?:1|4)\\.", ec_num), "ec14",
      default = "none"
    )
  )]

  log_msg("EC", "Catalog built: %s ECs | SmallMol=%s | Macro=%s | NonMetabolic=%s | Unclassified=%s",
          format(nrow(ec_cat), big.mark = ","),
          format(sum(ec_cat$ec_class == "SmallMol"), big.mark = ","),
          format(sum(ec_cat$ec_class == "Macro"), big.mark = ","),
          format(sum(ec_cat$ec_class == "NonMetabolic"), big.mark = ","),
          format(sum(ec_cat$ec_class == "Unclassified"), big.mark = ","))

  ec_cat[, .(ec_num, ec_class, ec_subtype, ec_source)]
}

match_ec_rules_vec <- function(ec_vec, ec_rules_tbl) {
  n <- length(ec_vec)
  rc <- rep(NA_character_, n)
  rs <- rep(NA_character_, n)
  rules_ord <- data.table::copy(ec_rules_tbl)
  rules_ord[, ord := data.table::fifelse(match_type == "exact", 1L, 2L)]
  rules_ord[, pat_len := nchar(ec_pattern)]
  data.table::setorder(rules_ord, ord, -pat_len)
  for (i in seq_len(nrow(rules_ord))) {
    pat <- rules_ord$ec_pattern[i]
    mt  <- rules_ord$match_type[i]
    hit <- is.na(rc) & if (mt == "exact") ec_vec == pat else startsWith(ec_vec, pat)
    if (any(hit)) {
      rc[hit] <- rules_ord$sub_class[i]
      rs[hit] <- rules_ord$sub_type[i]
    }
  }
  list(cls = rc, sub = rs)
}

# --- 4. Core Feature Extraction (GO DAG + EC + Rhea + UniPathway) -------------
extract_substrate_evidence <- function(dt, go_sets, go_subtype_sets, rhea_obj,
                                       ec_catalog, ec_rules_tbl, unipathway_tbl,
                                       label = "dataset") {
  dt <- dedup_accession(dt, label = label)
  n  <- nrow(dt)
  log_msg("EVID", "Extracting substrate evidence for %s (n = %s)...",
          label, format(n, big.mark = ","))

  acc_vec <- as.character(dt$accession)

  # (A) GO DAG features
  all_go_check <- c(go_sets, setNames(go_subtype_sets, paste0("st_", names(go_subtype_sets))))
  gf <- flag_go_sets(dt, all_go_check)

  st_priority <- c("Lipid", "AminoAcid", "Carbohydrate", "Cofactor_Vit",
                   "Nucleotide", "OrganicAcid", "SmallMol_Other")
  go_bp_subtype <- rep(NA_character_, n)
  for (st in st_priority) {
    col <- paste0("st_", st)
    if (col %in% names(gf)) {
      hit <- is.na(go_bp_subtype) & gf[[col]]
      go_bp_subtype[hit] <- st
    }
  }

  # (B) EC features using all_ec (lookarounds match partial ECs ending in '-')
  ec_raw <- if ("all_ec" %in% names(dt)) safe_chr(dt, "all_ec") else safe_chr(dt, "ec")
  ec_list <- stringr::str_extract_all(ec_raw, "(?<![0-9.-])[1-7]\\.(?:\\d+|-)\\.(?:\\d+|-)\\.(?:\\d+|n\\d+|-)(?![0-9-])")
  ec_long <- unique(data.table::data.table(
    accession = rep(acc_vec, lengths(ec_list)),
    ec_num    = unlist(ec_list, use.names = FALSE)
  ))
  ec_long <- merge(ec_long, ec_catalog, by = "ec_num", all.x = TRUE)
  miss_idx <- which(is.na(ec_long$ec_class))
  if (length(miss_idx) > 0L) {
    rm <- match_ec_rules_vec(ec_long$ec_num[miss_idx], ec_rules_tbl)
    data.table::set(ec_long, miss_idx, "ec_class",   data.table::fcoalesce(rm$cls, "Unclassified"))
    data.table::set(ec_long, miss_idx, "ec_subtype", data.table::fcoalesce(rm$sub, "Unclassified"))
  }
  ec_long[, is_partial := grepl("-", ec_num, fixed = TRUE)]
  part_sm <- ec_long$ec_class == "Unclassified" & grepl("^(?:1|4)\\.", ec_long$ec_num)
  if (any(part_sm)) {
    data.table::set(ec_long, which(part_sm), "ec_class", "SmallMol")
    data.table::set(ec_long, which(part_sm), "ec_subtype", "SmallMol_Other")
  }

  ec_agg <- ec_long[, .(
    ec_count       = .N,
    ec_partial     = any(is_partial),
    ec_is_macro    = any(ec_class == "Macro"),
    ec_is_prot     = any(ec_subtype %chin% c("Protein", "Prot_NA")),
    ec_is_dna      = any(ec_subtype %chin% c("DNA", "DNA_RNA", "Prot_NA")),
    ec_is_rna      = any(ec_subtype %chin% c("RNA", "DNA_RNA", "Prot_NA")),
    ec_is_sm       = any(ec_class == "SmallMol"),
    ec_is_nonmetab = any(ec_class == "NonMetabolic")
  ), by = accession]
  ec_agg[, `:=`(
    ec_has_conflict = (ec_is_macro & ec_is_sm),
    ec_status = data.table::fcase(
      ec_count == 1L & !ec_partial, "Single_Complete",
      ec_count == 1L &  ec_partial, "Single_Partial",
      ec_is_macro & ec_is_sm,       "Multi_Conflict",
      default =                     "Multi_Consistent"
    )
  )]

  # (C) Structured Rhea features (extract ONLY RHEA:<id>, never RHEA-COMP:<id>)
  rhea_raw  <- safe_chr(dt, "rhea_ids")
  rhea_list <- lapply(stringr::str_extract_all(rhea_raw, "(?<=RHEA:)\\d+"), unique)
  rhea_long <- unique(data.table::data.table(
    accession = rep(acc_vec, lengths(rhea_list)),
    rhea_id   = unlist(rhea_list, use.names = FALSE)
  ))
  rhea_long <- merge(rhea_long, rhea_obj$id_map, by = "rhea_id", all.x = TRUE)
  rhea_long[is.na(rhea_master_id), rhea_master_id := rhea_id]
  rhea_long <- merge(rhea_long,
                     rhea_obj$catalog[, .(rhea_master_id, rhea_class, rhea_subtype)],
                     by = "rhea_master_id", all.x = TRUE)
  rhea_agg <- rhea_long[, .(
    has_rhea          = TRUE,
    rhea_is_macro     = any(rhea_class == "Macro", na.rm = TRUE),
    rhea_is_prot      = any(rhea_subtype %chin% c("Protein", "Prot_NA"), na.rm = TRUE),
    rhea_is_dna       = any(rhea_subtype %chin% c("DNA", "DNA_RNA", "Prot_NA"), na.rm = TRUE),
    rhea_is_rna       = any(rhea_subtype %chin% c("RNA", "DNA_RNA", "Prot_NA"), na.rm = TRUE),
    rhea_is_mac_other = any(rhea_subtype == "Macro_Other", na.rm = TRUE),
    rhea_is_sm        = any(rhea_class == "SmallMol", na.rm = TRUE),
    rhea_is_nonmetab  = any(rhea_class == "NonMetabolic", na.rm = TRUE)
  ), by = accession]
  rhea_agg[, rhea_has_conflict := (rhea_is_macro & rhea_is_sm)]

  # (D) UniPathway (cc_pathway) exact top-level lookup
  pw_raw <- safe_chr(dt, "cc_pathway")
  pw_list <- strsplit(pw_raw, "|", fixed = TRUE)
  pw_long <- data.table::data.table(
    accession   = rep(acc_vec, lengths(pw_list)),
    pathway_top = trimws(sub("\\.$", "", sub(";.*$", "", trimws(unlist(pw_list, use.names = FALSE)))))
  )
  pw_long <- unique(pw_long[nzchar(pathway_top)])
  pw_long <- merge(pw_long, unipathway_tbl, by = "pathway_top", all.x = TRUE)
  pw_agg <- pw_long[, .(
    has_pathway       = TRUE,
    path_is_sm        = any(sub_class == "SmallMol", na.rm = TRUE),
    path_is_macro     = any(sub_class == "Macro", na.rm = TRUE),
    path_is_prot      = any(sub_type == "Protein", na.rm = TRUE),
    path_is_rna       = any(sub_type == "RNA", na.rm = TRUE),
    path_is_mac_other = any(sub_type == "Macro_Other", na.rm = TRUE),
    path_subtype      = {
      sm_st <- sub_type[sub_class == "SmallMol" & !is.na(sub_type)]
      if (length(sm_st) > 0L) sm_st[1L] else NA_character_
    }
  ), by = accession]

  # (E) Assemble clean evidence table
  meta_cols <- intersect(c("accession", "organism_id", "enzyme_type",
                           "confidence_score", "protein_name", "all_ec", "rhea_ids"),
                         names(dt))
  out <- data.table::copy(dt[, ..meta_cols])
  out[, `:=`(
    go_cat_prot    = gf$cat_protein,
    go_cat_dna     = gf$cat_dna,
    go_cat_rna     = gf$cat_rna,
    go_cat_na      = gf$cat_nucleic_acid,
    go_cat_macro   = gf$cat_protein | gf$cat_nucleic_acid,
    go_bp_sm       = gf$bp_small_mol,
    go_bp_subtype  = go_bp_subtype,
    go_bind_sm     = gf$bind_sm_clean,
    go_bind_macro  = gf$bind_macro
  )]

  out <- merge(out, ec_agg[, .(accession, ec_count, ec_status, ec_has_conflict,
                               ec_is_macro, ec_is_prot, ec_is_dna, ec_is_rna,
                               ec_is_sm, ec_is_nonmetab)],
               by = "accession", all.x = TRUE, sort = FALSE)
  out <- merge(out, rhea_agg, by = "accession", all.x = TRUE, sort = FALSE)
  out <- merge(out, pw_agg,   by = "accession", all.x = TRUE, sort = FALSE)

  out[is.na(ec_count), `:=`(ec_count = 0L, ec_status = "No_EC")]
  lgl_fill <- c("ec_has_conflict", "ec_is_macro", "ec_is_prot", "ec_is_dna", "ec_is_rna",
                "ec_is_sm", "ec_is_nonmetab", "has_rhea", "rhea_is_macro", "rhea_is_prot",
                "rhea_is_dna", "rhea_is_rna", "rhea_is_mac_other", "rhea_is_sm",
                "rhea_is_nonmetab", "rhea_has_conflict",
                "has_pathway", "path_is_sm", "path_is_macro", "path_is_prot",
                "path_is_rna", "path_is_mac_other")
  for (col in lgl_fill) {
    data.table::set(out, which(is.na(out[[col]])), col, FALSE)
  }
  out[, has_ec := ec_count > 0L]
  out
}

# --- 5. Classify Substrates (class, substrate subtype, tier, sources) ---------
classify_substrates <- function(evid_dt,
                                include_go = TRUE,
                                include_ec = TRUE,
                                include_rhea = TRUE,
                                include_pathway = TRUE,
                                prefer_macro_over_ntp = TRUE) {
  n_rows <- nrow(evid_dt)
  zeros  <- integer(n_rows)

  n_mac_dir <- (if (include_go)   as.integer(evid_dt$go_cat_macro)  else zeros) +
               (if (include_ec)   as.integer(evid_dt$ec_is_macro)   else zeros) +
               (if (include_rhea) as.integer(evid_dt$rhea_is_macro) else zeros)

  n_sm_dir  <- (if (include_ec)   as.integer(evid_dt$ec_is_sm)      else zeros) +
               (if (include_rhea) as.integer(evid_dt$rhea_is_sm)    else zeros)

  n_nonmet  <- (if (include_ec)   as.integer(evid_dt$ec_is_nonmetab)   else zeros) +
               (if (include_rhea) as.integer(evid_dt$rhea_is_nonmetab) else zeros)

  n_sm_ctx  <- ifelse(n_mac_dir == 0L & n_nonmet == 0L,
                      (if (include_go)      as.integer(evid_dt$go_bp_sm)   else zeros) +
                      (if (include_pathway) as.integer(evid_dt$path_is_sm) else zeros),
                      0L)
  n_mac_ctx <- ifelse(n_sm_dir == 0L & n_nonmet == 0L,
                      (if (include_pathway) as.integer(evid_dt$path_is_macro) else zeros),
                      0L)

  n_macro <- n_mac_dir + n_mac_ctx
  n_sm    <- n_sm_dir  + n_sm_ctx

  has_conflict <- (include_ec   & evid_dt$ec_has_conflict) |
                  (include_rhea & evid_dt$rhea_has_conflict) |
                  (n_mac_dir > 0L & n_sm_dir > 0L)

  if (isTRUE(prefer_macro_over_ntp)) {
    sub_class <- data.table::fcase(
      has_conflict,                        "Conflict",
      n_mac_dir >= 1L & n_sm_dir == 0L,    "Macro",
      n_nonmet  >= 1L & n_sm_dir == 0L,    "NonMetabolic",
      n_macro   >= 1L & n_sm     == 0L,    "Macro",
      n_sm      >= 1L & n_macro  == 0L,    "SmallMol",
      default =                            "Unclassified"
    )
  } else {
    sub_class <- data.table::fcase(
      has_conflict,                        "Conflict",
      n_nonmet >= 1L & n_sm_dir == 0L,     "NonMetabolic",
      n_macro  >= 1L & n_sm     == 0L,     "Macro",
      n_sm     >= 1L & n_macro  == 0L,     "SmallMol",
      default =                            "Unclassified"
    )
  }

  # Direct catalytic Macro subtype signals FIRST (so pathway "Protein modification"
  # never overwrites direct Rhea Macro_Other / polysaccharide annotations!)
  dir_prot <- (if (include_go)   evid_dt$go_cat_prot  else rep(FALSE, n_rows)) |
              (if (include_ec)   evid_dt$ec_is_prot   else rep(FALSE, n_rows)) |
              (if (include_rhea) evid_dt$rhea_is_prot else rep(FALSE, n_rows))
  dir_dna  <- (if (include_go)   evid_dt$go_cat_dna   else rep(FALSE, n_rows)) |
              (if (include_ec)   evid_dt$ec_is_dna    else rep(FALSE, n_rows)) |
              (if (include_rhea) evid_dt$rhea_is_dna  else rep(FALSE, n_rows))
  dir_rna  <- (if (include_go)   evid_dt$go_cat_rna   else rep(FALSE, n_rows)) |
              (if (include_ec)   evid_dt$ec_is_rna    else rep(FALSE, n_rows)) |
              (if (include_rhea) evid_dt$rhea_is_rna  else rep(FALSE, n_rows))
  dir_na   <- dir_dna | dir_rna |
              (if (include_go) evid_dt$go_cat_na else rep(FALSE, n_rows))
  dir_mac_other <- (if (include_rhea) evid_dt$rhea_is_mac_other else rep(FALSE, n_rows))

  has_any_dir_mac <- dir_prot | dir_na | dir_mac_other
  ctx_prot <- !has_any_dir_mac & (if (include_pathway) evid_dt$path_is_prot else rep(FALSE, n_rows))
  ctx_rna  <- !has_any_dir_mac & (if (include_pathway) evid_dt$path_is_rna  else rep(FALSE, n_rows))

  sub_type <- data.table::fcase(
    sub_class == "Conflict",                                 "Conflict",
    sub_class == "Unclassified",                             "Unclassified",
    sub_class == "NonMetabolic",                             "Currency_Only",
    sub_class == "SmallMol" & !is.na(evid_dt$path_subtype),  evid_dt$path_subtype,
    sub_class == "SmallMol" & !is.na(evid_dt$go_bp_subtype), evid_dt$go_bp_subtype,
    sub_class == "SmallMol",                                 "SmallMol_Other",
    sub_class == "Macro" & dir_prot & dir_na,                "Prot_NA",
    sub_class == "Macro" & dir_dna  & dir_rna,               "DNA_RNA",
    sub_class == "Macro" & dir_dna,                          "DNA",
    sub_class == "Macro" & dir_rna,                          "RNA",
    sub_class == "Macro" & dir_na,                           "DNA_RNA",
    sub_class == "Macro" & dir_prot,                         "Protein",
    sub_class == "Macro" & dir_mac_other,                    "Macro_Other",
    sub_class == "Macro" & ctx_rna,                          "RNA",
    sub_class == "Macro" & ctx_prot,                         "Protein",
    default =                                                "Macro_Other"
  )

  sub_tier <- data.table::fcase(
    sub_class == "Conflict",                               "Excluded",
    sub_class == "Macro"        & n_macro >= 2L,           "Gold",
    sub_class == "SmallMol"     & n_sm    >= 2L,           "Gold",
    sub_class == "NonMetabolic" & n_nonmet >= 2L,          "Gold",
    sub_class %in% c("Macro", "SmallMol", "NonMetabolic"), "Silver",
    default =                                              "Unclassified"
  )

  sub_sources <- data.table::fcase(
    sub_class == "Macro",
    paste0(ifelse(include_go & evid_dt$go_cat_macro,      "GO+", ""),
           ifelse(include_ec & evid_dt$ec_is_macro,       "EC+", ""),
           ifelse(include_rhea & evid_dt$rhea_is_macro,   "Rhea+", ""),
           ifelse(include_pathway & evid_dt$path_is_macro,"Path+", "")),
    sub_class == "SmallMol",
    paste0(ifelse(include_go & evid_dt$go_bp_sm,          "GO+", ""),
           ifelse(include_ec & evid_dt$ec_is_sm,          "EC+", ""),
           ifelse(include_rhea & evid_dt$rhea_is_sm,      "Rhea+", ""),
           ifelse(include_pathway & evid_dt$path_is_sm,   "Path+", "")),
    sub_class == "NonMetabolic",
    paste0(ifelse(include_ec & evid_dt$ec_is_nonmetab,       "EC+", ""),
           ifelse(include_rhea & evid_dt$rhea_is_nonmetab,   "Rhea+", "")),
    default = sub_class
  )
  sub_sources <- sub("\\+$", "", sub_sources)

  data.table::data.table(
    sub_class    = sub_class,
    sub_type     = sub_type,
    sub_tier     = sub_tier,
    sub_sources  = sub_sources,
    has_conflict = has_conflict
  )
}
