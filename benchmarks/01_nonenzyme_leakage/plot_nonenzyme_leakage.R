# ==============================================================================
# benchmarks/01_nonenzyme_leakage/plot_nonenzyme_leakage.R
# Visualization for Benchmark 1: false-positive leakage rate (%) of substrate
# features on characterized HQ non-enzymes.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))

out_dir <- file.path(BENCH_DIR, "01_nonenzyme_leakage/output")
res <- fread(file.path(out_dir, "nonenzyme_leakage_summary.tsv"))
n_tot <- res$n_total[1]

fmt_num <- function(x) {
  ifelse(x >= 1e6, sprintf("%.2fM", x / 1e6),
  ifelse(x >= 1e3, sprintf("%.1fk", x / 1e3), format(x, big.mark = ",")))
}

res[, feature_f := factor(feature, levels = rev(feature))]
res[, category_f := factor(category, levels = c(
  "Direct catalytic", "Context (enzyme-gated)", "Binding (excluded)"
))]

pal <- c(
  "Direct catalytic"       = "#009E73",
  "Context (enzyme-gated)" = "#E69F00",
  "Binding (excluded)"     = "#D55E00"
)

p <- ggplot(res, aes(x = fpr_pct, y = feature_f, fill = category_f)) +
  geom_col(width = 0.68) +
  geom_text(
    aes(label = sprintf("%.2f%% (%s)", fpr_pct, fmt_num(n_hits))),
    hjust = -0.08, size = 3.8, fontface = "bold", color = "#1E272E"
  ) +
  scale_fill_manual(values = pal, name = "Feature role") +
  scale_x_continuous(limits = c(0, max(res$fpr_pct) + 18), expand = c(0, 0),
                     labels = function(x) paste0(x, "%")) +
  labs(
    title    = "Substrate Feature Leakage on Characterized Non-Enzymes",
    subtitle = sprintf("Evaluated on n = %s retained HQ non-enzymes (PE 1-2, n_mf > 0, no catalytic flags)",
                       format(n_tot, big.mark = ",")),
    x        = "False-Positive Rate (%)",
    y        = NULL,
    caption  = "Direct catalytic signals show 0.00% leakage; GO binding terms are excluded from substrate classification."
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position    = "top",
    legend.title       = element_text(face = "bold"),
    plot.title         = element_text(face = "bold", size = 15, color = "#1E272E"),
    plot.subtitle      = element_text(size = 11, color = "#475569", margin = margin(b = 8)),
    plot.caption       = element_text(size = 9, color = "#64748B", hjust = 0),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank()
  )

fig_path <- file.path(out_dir, "fig_nonenzyme_leakage_fpr.png")
ggsave(fig_path, p, width = 10.5, height = 6.2, dpi = 300, bg = "white")
log_msg("PLOT 01", "Saved %s", fig_path)
