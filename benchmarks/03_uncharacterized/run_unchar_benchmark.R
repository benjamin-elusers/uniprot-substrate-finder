# ==============================================================================
# benchmarks/03_uncharacterized/run_unchar_benchmark.R
# Standalone Benchmark 3: quantifies redundancy among the 7 raw yeast
# uncharacterized criteria (Jaccard similarity) and evaluates the 3 truly
# independent axes (GO MF absence, Curated status, Annotation depth).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))
source(file.path(BENCH_DIR, "03_uncharacterized/functions_unchar.R"))

out_dir <- file.path(BENCH_DIR, "03_uncharacterized/output")
ensure_dir(out_dir)

log_msg("BENCH 03", "Loading yeast master table: %s", YEAST_MASTER_PATH)
ym <- fread(YEAST_MASTER_PATH, na.strings = c("", "NA", "NaN"))

dt3  <- build_3axis_unchar_table(ym)
jacc <- compute_criteria_jaccard(ym)
sens <- summarize_3axis_sensitivity(dt3)

by_cls <- dt3[, .(n = .N), by = .(enz_class, n_axes)][order(enz_class, n_axes)]
by_cls[, pct := round(100 * n / sum(n), 1), by = enz_class]

by_pat <- dt3[, .(n = .N), by = .(axis_pattern, n_axes)][order(-n_axes, -n)]
by_pat[, pct := round(100 * n / nrow(dt3), 1)]

save_table(by_cls, path_tsv_gz = file.path(out_dir, "unchar_3axis_by_enz_class.tsv"))
save_table(by_pat, path_tsv_gz = file.path(out_dir, "unchar_3axis_patterns.tsv"))
save_table(jacc,   path_tsv_gz = file.path(out_dir, "unchar_raw_criteria_jaccard.tsv"))
save_table(sens,   path_tsv_gz = file.path(out_dir, "unchar_3axis_sensitivity.tsv"))

cat("\n=== BENCHMARK 3: 3-AXIS UNCHARACTERIZED BY enz_class ===\n")
print(dcast(by_cls, enz_class ~ n_axes, value.var = "n", fill = 0L))
cat("\n=== BENCHMARK 3: 3-AXIS PATTERNS (n = 6,066) ===\n")
print(by_pat)
cat("\n=== BENCHMARK 3: SENSITIVITY (NON-CONSENSUS PROTEINS) ===\n")
print(sens)
log_msg("BENCH 03", "Done.")
