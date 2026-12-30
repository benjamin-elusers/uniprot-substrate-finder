# ==============================================================================
# benchmarks/03_uncharacterized/functions_unchar.R
# Evaluates yeast uncharacterized-protein definitions across 3 independent axes
# to prevent consensus inflation from correlated annotation sources:
#   Axis 1 (axis_go_mf)  : Absence of GO MF in UniProt OR Alliance/SGD
#   Axis 2 (axis_curated): SGD Uncharacterized ORF, Cohen 2022, OR Rosario
#   Axis 3 (axis_depth)  : Bottom-20% Rocha 2023 knownness OR UniProt score <= 2
# ==============================================================================

RAW_UNCHAR_COLS <- c(
  "u_up_unk_mf", "u_al_unk_mf", "u_uniprot_grp",
  "u_sgd_unchar", "u_nir_unchar", "u_rosario",
  "u_low_known"
)

build_3axis_unchar_table <- function(yeast_master) {
  dt <- data.table::copy(yeast_master)
  req <- c("accession", "group", RAW_UNCHAR_COLS)
  missing <- setdiff(req, names(dt))
  if (length(missing) > 0L) {
    stop("Missing expected columns in yeast master table: ", paste(missing, collapse = ", "))
  }

  for (col in RAW_UNCHAR_COLS) {
    data.table::set(dt, j = col, value = data.table::fcoalesce(as.logical(dt[[col]]), FALSE))
  }
  has_up_score <- "uniprot_annotation_score" %in% names(dt)
  low_up_score <- if (has_up_score) {
    !is.na(dt$uniprot_annotation_score) & as.numeric(dt$uniprot_annotation_score) <= 2
  } else {
    rep(FALSE, nrow(dt))
  }

  dt[, `:=`(
    enz_class    = data.table::fifelse(group %chin% c("consensus", "inferred", "putative", "nonenzyme", "uncharacterized"),
                                       group, "other"),
    axis_go_mf   = u_up_unk_mf | u_al_unk_mf,
    axis_curated = u_sgd_unchar | u_nir_unchar | u_rosario,
    axis_depth   = u_low_known | low_up_score
  )]
  dt[, n_axes := as.integer(axis_go_mf) + as.integer(axis_curated) + as.integer(axis_depth)]
  dt[, axis_pattern := data.table::fcase(
    axis_go_mf &  axis_curated &  axis_depth, "GO+Curated+Depth",
    axis_go_mf &  axis_curated & !axis_depth, "GO+Curated",
    axis_go_mf & !axis_curated &  axis_depth, "GO+Depth",
   !axis_go_mf &  axis_curated &  axis_depth, "Curated+Depth",
    axis_go_mf & !axis_curated & !axis_depth, "GO_only",
   !axis_go_mf &  axis_curated & !axis_depth, "Curated_only",
   !axis_go_mf & !axis_curated &  axis_depth, "Depth_only",
    default =                                 "None"
  )]
  dt
}

compute_criteria_jaccard <- function(yeast_master) {
  cols <- intersect(RAW_UNCHAR_COLS, names(yeast_master))
  mat <- as.matrix(yeast_master[, lapply(.SD, function(x) data.table::fcoalesce(as.logical(x), FALSE)), .SDcols = cols])
  k <- length(cols)
  res <- list()
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      inter <- sum(mat[, i] & mat[, j])
      union <- sum(mat[, i] | mat[, j])
      res[[length(res) + 1L]] <- data.table::data.table(
        crit_a  = cols[i],
        crit_b  = cols[j],
        jaccard = if (union > 0L) round(inter / union, 3) else 0
      )
    }
  }
  data.table::rbindlist(res)
}

summarize_3axis_sensitivity <- function(dt) {
  non_cons <- dt[enz_class != "consensus"]
  enz_cols <- intersect(c("src_PLM", "src_UniProt", "src_NirEnz", "src_198"), names(non_cons))
  data.table::rbindlist(lapply(1:3, function(k) {
    sub <- non_cons[n_axes >= k]
    out <- data.table::data.table(
      min_axes        = k,
      n_unchar_pool   = nrow(sub),
      n_any_enz_src   = if ("n_enzyme_sources" %in% names(sub)) sum(sub$n_enzyme_sources >= 1L, na.rm = TRUE) else NA_integer_,
      n_ge2_enz_src   = if ("n_enzyme_sources" %in% names(sub)) sum(sub$n_enzyme_sources >= 2L, na.rm = TRUE) else NA_integer_
    )
    for (ec in enz_cols) {
      data.table::set(out, j = ec, value = sum(data.table::fcoalesce(as.logical(sub[[ec]]), FALSE)))
    }
    out
  }))
}
