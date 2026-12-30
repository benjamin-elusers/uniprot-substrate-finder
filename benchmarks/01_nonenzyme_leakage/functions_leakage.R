# ==============================================================================
# benchmarks/01_nonenzyme_leakage/functions_leakage.R
# Functions for measuring substrate-signal false-positive leakage on
# characterized HQ non-enzymes (enz_class == "nonenzyme" & !exclude_train).
# ==============================================================================

compute_nonenzyme_leakage <- function(non_dt, go_sets) {
  n_tot <- nrow(non_dt)

  # Direct annotation fields
  has_ec      <- nzchar(safe_chr(non_dt, "all_ec"))
  has_rhea    <- nzchar(safe_chr(non_dt, "rhea_ids"))
  has_pathway <- nzchar(safe_chr(non_dt, "cc_pathway"))

  # GO DAG features
  go_flags <- flag_go_sets(non_dt, list(
    go_cat_prot  = go_sets$cat_protein,
    go_cat_dna   = go_sets$cat_dna,
    go_cat_rna   = go_sets$cat_rna,
    go_bp_sm     = go_sets$bp_small_mol,
    go_bind_sm   = go_sets$bind_sm_clean,
    go_bind_mac  = go_sets$bind_macro
  ))

  rows <- data.table::data.table(
    feature = c(
      "EC Number (all_ec)",
      "Rhea Reaction ID (rhea_ids)",
      "GO MF: Protein catalysis",
      "GO MF: DNA catalysis",
      "GO MF: RNA catalysis",
      "UniProt Pathway (cc_pathway)",
      "GO BP: Small-mol. metabolism",
      "GO MF: Small-mol. binding",
      "GO MF: Protein/NA binding"
    ),
    category = c(
      "Direct catalytic",
      "Direct catalytic",
      "Direct catalytic",
      "Direct catalytic",
      "Direct catalytic",
      "Context (enzyme-gated)",
      "Context (enzyme-gated)",
      "Binding (excluded)",
      "Binding (excluded)"
    ),
    n_hits = c(
      sum(has_ec),
      sum(has_rhea),
      sum(go_flags$go_cat_prot),
      sum(go_flags$go_cat_dna),
      sum(go_flags$go_cat_rna),
      sum(has_pathway),
      sum(go_flags$go_bp_sm),
      sum(go_flags$go_bind_sm),
      sum(go_flags$go_bind_mac)
    ),
    n_total = n_tot
  )
  rows[, fpr_pct := round(100 * n_hits / n_total, 2)]
  rows
}
