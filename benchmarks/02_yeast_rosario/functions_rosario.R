# ==============================================================================
# benchmarks/02_yeast_rosario/functions_rosario.R
# Benchmark functions comparing uniprot-substrate-finder against Rosario's
# manually curated yeast enzyme & substrate reference dataset.
# ==============================================================================

audit_enz_class_vs_rosario <- function(yeast_master, yeast_uniprot) {
  ym <- data.table::copy(yeast_master)
  ym[, enz_class := data.table::fifelse(group %chin% c("consensus", "inferred", "putative", "nonenzyme", "uncharacterized"),
                                        group, "other")]
  ym[, rosario_class := data.table::fcoalesce(acting_on_clean, "Unclassified")]

  # Cross-tabulation of enz_class vs Rosario substrate curation
  xtab <- ym[, .(n = .N), by = .(enz_class, rosario_class)]
  xtab[, pct_within_enz_class := round(100 * n / sum(n), 1), by = enz_class]
  data.table::setorder(xtab, enz_class, -n)

  # Detailed audit table for the ~38 yeast nonenzyme entries labeled with a substrate by Rosario
  yu_sub <- unique(yeast_uniprot[, .(accession, gene_primary, protein_name, enzyme_type,
                                     confidence_score, all_ec, rhea_ids, cc_pathway)],
                   by = "accession")
  nonenz_disc <- ym[enz_class == "nonenzyme" & rosario_class %chin% c("Small metabolites", "Proteins", "DNA/RNA"),
                    .(accession, enz_class, rosario_class, rosario_char_status, up_n_mf, al_n_mf)]
  nonenz_disc <- merge(nonenz_disc, yu_sub, by = "accession", all.x = TRUE)
  data.table::setorder(nonenz_disc, rosario_class, gene_primary)

  # Cross-tab of enz_class vs Rosario characterization status
  char_xtab <- ym[, .(n = .N), by = .(enz_class, rosario_char = data.table::fcoalesce(rosario_char_status, "NA"))]
  char_xtab[, pct := round(100 * n / sum(n), 1), by = enz_class]

  list(xtab = xtab, nonenz_disc = nonenz_disc, char_xtab = char_xtab)
}

score_binary_criterion <- function(pred, truth) {
  pred  <- data.table::fcoalesce(as.logical(pred), FALSE)
  truth <- data.table::fcoalesce(as.logical(truth), FALSE)
  tp <- sum(pred & truth)
  fp <- sum(pred & !truth)
  fn <- sum(!pred & truth)
  p  <- if ((tp + fp) > 0L) 100 * tp / (tp + fp) else NA_real_
  r  <- if ((tp + fn) > 0L) 100 * tp / (tp + fn) else NA_real_
  f1 <- if (!is.na(p) && !is.na(r) && (p + r) > 0) 2 * p * r / (p + r) else NA_real_
  list(
    n_flagged     = tp + fp,
    n_matched     = tp,
    agreement_pct = round(p, 1),
    recall_pct    = round(r, 1),
    F1            = round(f1, 1)
  )
}

benchmark_individual_criteria <- function(yb) {
  criteria <- data.table::data.table(
    criterion = c(
      "go_cat_macro",
      "go_bp_sm",
      "ec_is_macro",
      "ec_is_sm",
      "rhea_is_macro",
      "rhea_is_sm",
      "path_is_macro",
      "path_is_sm",
      "go_bind_macro",
      "go_bind_sm"
    ),
    label = c(
      "GO MF: Macromol. catalysis",
      "GO BP: Small-mol. metabolism",
      "EC (rules+ec2go+rhea): Macro",
      "EC (rules+ec2go+rhea): SmallMol",
      "Rhea (RDF+rhea2go): Macro",
      "Rhea (RDF+rhea2go): SmallMol",
      "UniPathway (curated): Macro",
      "UniPathway (curated): SmallMol",
      "GO MF: Prot/NA binding [diag]",
      "GO MF: Small-mol. binding [diag]"
    ),
    target = c(
      "Macro", "SmallMol",
      "Macro", "SmallMol",
      "Macro", "SmallMol",
      "Macro", "SmallMol",
      "Macro", "SmallMol"
    )
  )

  data.table::rbindlist(lapply(seq_len(nrow(criteria)), function(i) {
    col <- criteria$criterion[i]
    tgt <- criteria$target[i]
    sc  <- score_binary_criterion(yb[[col]], if (tgt == "SmallMol") yb$is_sm else yb$is_macro)
    c(as.list(criteria[i]), sc)
  }))
}

benchmark_combinations <- function(yb) {
  specs <- list(
    list(name = "1. GO only (MF+BP)",                    go = TRUE,  ec = FALSE, rhea = FALSE, path = FALSE, pref = FALSE),
    list(name = "2. EC + Rhea (structured)",             go = FALSE, ec = TRUE,  rhea = TRUE,  path = FALSE, pref = FALSE),
    list(name = "3. GO + EC + Rhea [NonMetab separate]", go = TRUE,  ec = TRUE,  rhea = TRUE,  path = FALSE, pref = FALSE),
    list(name = "4. GO+EC+Rhea+Path [NonMetab separate]",go = TRUE,  ec = TRUE,  rhea = TRUE,  path = TRUE,  pref = FALSE),
    list(name = "5. #4 [prefer_macro_over_ntp = TRUE]",  go = TRUE,  ec = TRUE,  rhea = TRUE,  path = TRUE,  pref = TRUE)
  )

  data.table::rbindlist(lapply(specs, function(sp) {
    cls <- classify_substrates(
      yb,
      include_go = sp$go, include_ec = sp$ec,
      include_rhea = sp$rhea, include_pathway = sp$path,
      prefer_macro_over_ntp = sp$pref
    )
    p_sm  <- cls$sub_class == "SmallMol"
    p_mac <- cls$sub_class == "Macro"
    p_nm  <- cls$sub_class == "NonMetabolic"
    s_sm  <- score_binary_criterion(p_sm,  yb$is_sm)
    s_mac <- score_binary_criterion(p_mac, yb$is_macro)

    n_sm_mac <- sum(p_sm | p_mac)
    n_match  <- sum(p_sm & yb$is_sm) + sum(p_mac & yb$is_macro)
    acc_all  <- if (n_sm_mac > 0L) round(100 * n_match / n_sm_mac, 1) else NA_real_

    # Gold-only subset accuracy
    g_mask   <- (p_sm | p_mac) & cls$sub_tier == "Gold"
    g_match  <- sum(p_sm & yb$is_sm & cls$sub_tier == "Gold") +
                sum(p_mac & yb$is_macro & cls$sub_tier == "Gold")
    acc_gold <- if (sum(g_mask) > 0L) round(100 * g_match / sum(g_mask), 1) else NA_real_

    data.table::data.table(
      combination     = sp$name,
      n_total         = nrow(yb),
      n_sm_or_macro   = n_sm_mac,
      coverage_pct    = round(100 * n_sm_mac / nrow(yb), 1),
      n_matched       = n_match,
      agreement_pct   = acc_all,
      n_gold          = sum(g_mask),
      gold_agree_pct  = acc_gold,
      n_nonmetab_sep  = sum(p_nm),
      n_conflict      = sum(cls$has_conflict),
      SM_agree        = s_sm$agreement_pct,
      SM_recall       = s_sm$recall_pct,
      Mac_agree       = s_mac$agreement_pct,
      Mac_recall      = s_mac$recall_pct
    )
  }))
}

extract_disagreement_audit <- function(yb, cls_dt) {
  dt <- cbind(
    yb[, .(accession, gene_primary, protein_name, all_ec, rhea_ids, cc_pathway, rosario_class = acting_on_clean)],
    cls_dt[, .(sub_class, sub_type, sub_tier, sub_sources, has_conflict)]
  )
  dt[, is_match := (rosario_class == "Small metabolites" & sub_class == "SmallMol") |
                   (rosario_class %chin% c("Proteins", "DNA/RNA") & sub_class == "Macro")]
  dt[is_match == FALSE][order(sub_class, rosario_class, gene_primary)]
}
