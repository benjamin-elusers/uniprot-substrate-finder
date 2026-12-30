# ==============================================================================
# R/helpers_io.R
# Generic, reusable I/O, logging, and data.table safety helpers.
# ==============================================================================

log_msg <- function(tag, fmt, ...) {
  ts  <- format(Sys.time(), "%H:%M:%S")
  msg <- if (length(list(...)) > 0L) sprintf(fmt, ...) else fmt
  cat(sprintf("[%s] [%s] %s\n", ts, tag, msg))
  invisible(NULL)
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

safe_chr <- function(dt, col) {
  if (col %in% names(dt)) {
    data.table::fcoalesce(as.character(dt[[col]]), "")
  } else {
    rep("", nrow(dt))
  }
}

safe_lgl <- function(dt, col, default = FALSE) {
  if (col %in% names(dt)) {
    v <- as.logical(dt[[col]])
    data.table::fcoalesce(v, default)
  } else {
    rep(default, nrow(dt))
  }
}

dedup_accession <- function(dt, label = "table") {
  n_before <- nrow(dt)
  dt_out   <- unique(data.table::as.data.table(dt), by = "accession")
  n_drop   <- n_before - nrow(dt_out)
  if (n_drop > 0L) {
    log_msg("DEDUP", "%s: removed %s duplicate accession row(s) (%s -> %s)",
            label, format(n_drop, big.mark = ","),
            format(n_before, big.mark = ","),
            format(nrow(dt_out), big.mark = ","))
  } else {
    log_msg("DEDUP", "%s: 0 duplicates (%s unique accessions)",
            label, format(nrow(dt_out), big.mark = ","))
  }
  dt_out
}

save_table <- function(dt, path_tsv_gz = NULL, path_parquet = NULL) {
  dt <- data.table::as.data.table(dt)
  n_r <- format(nrow(dt), big.mark = ",")
  n_c <- ncol(dt)

  if (!is.null(path_tsv_gz)) {
    ensure_dir(dirname(path_tsv_gz))
    data.table::fwrite(dt, path_tsv_gz, sep = "\t")
    sz_mb <- file.info(path_tsv_gz)$size / (1024^2)
    log_msg("SAVED", "%s (%s rows x %d cols, %.1f MB)", path_tsv_gz, n_r, n_c, sz_mb)
  }

  if (!is.null(path_parquet)) {
    ensure_dir(dirname(path_parquet))
    arrow::write_parquet(dt, path_parquet)
    sz_mb <- file.info(path_parquet)$size / (1024^2)
    log_msg("SAVED", "%s (%s rows x %d cols, %.1f MB)", path_parquet, n_r, n_c, sz_mb)
  }

  invisible(dt)
}

attach_taxonomy <- function(
    dt,
    tax_path = file.path(OUT_MASTER, "UNIPROT_EUK_TAXONOMY.tsv"),
    cols     = c("organism_name", "kingdom", "lineage")
) {
  if (!"organism_id" %in% names(dt)) {
    stop("attach_taxonomy() requires an 'organism_id' column in `dt`.")
  }
  if (!file.exists(tax_path)) {
    stop("Taxonomy lookup table not found: ", tax_path)
  }
  dt <- data.table::as.data.table(dt)
  tax <- data.table::fread(tax_path, sep = "\t", colClasses = list(character = "organism_id"))
  keep_cols <- intersect(cols, setdiff(names(tax), "organism_id"))
  if (length(keep_cols) == 0L) {
    stop("None of the requested taxonomy columns exist in ", tax_path)
  }
  dt[, organism_id := as.character(organism_id)]
  out <- merge(
    dt,
    tax[, c("organism_id", keep_cols), with = FALSE],
    by = "organism_id",
    all.x = TRUE,
    sort = FALSE
  )
  n_miss <- sum(is.na(out[[keep_cols[1L]]]))
  if (n_miss > 0L) {
    stop(sprintf("attach_taxonomy(): %s row(s) had unmatched organism_id values.",
                 format(n_miss, big.mark = ",")))
  }
  out
}
