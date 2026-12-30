# ==============================================================================
# benchmarks/03_uncharacterized/plot_unchar_benchmark.R
# Visualization for Benchmark 3:
#   Panel A: Pairwise Jaccard similarity across 7 raw criteria (redundancy)
#   Panel B: 3 independent uncharacterized axes (0..3) across enz_class
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))

out_dir <- file.path(BENCH_DIR, "03_uncharacterized/output")
jacc   <- fread(file.path(out_dir, "unchar_raw_criteria_jaccard.tsv"))
by_cls <- fread(file.path(out_dir, "unchar_3axis_by_enz_class.tsv"))

nice_labels <- c(
  u_up_unk_mf   = "UniProt GO MF=0",
  u_al_unk_mf   = "Alliance GO MF=0",
  u_uniprot_grp = "UniProt grp=unchar",
  u_sgd_unchar  = "SGD Uncharacterized",
  u_nir_unchar  = "Cohen 2022 list",
  u_rosario     = "Rosario unchar",
  u_low_known   = "Rocha knownness<=Q20"
)
ord <- names(nice_labels)
jacc[, `:=`(
  a_f = factor(nice_labels[crit_a], levels = nice_labels[ord]),
  b_f = factor(nice_labels[crit_b], levels = rev(nice_labels[ord]))
)]

p_jacc <- ggplot(jacc, aes(x = a_f, y = b_f, fill = jaccard)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", jaccard)),
            size = 3.2, fontface = "bold",
            color = ifelse(jacc$jaccard > 0.55, "white", "#1E272E")) +
  scale_fill_gradient(low = "#F1F5F9", high = "#1F618D", limits = c(0, 1), name = "Jaccard") +
  labs(
    title    = "Redundancy Among 7 Raw Uncharacterized Criteria",
    subtitle = "High Jaccard blocks motivate grouping into 3 independent axes",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11.5) +
  theme(
    axis.text.x = element_text(angle = 32, hjust = 1),
    plot.title  = element_text(face = "bold"),
    panel.grid  = element_blank()
  )

cls_ord <- rev(c("consensus", "inferred", "putative", "nonenzyme", "uncharacterized"))
by_cls_p <- by_cls[enz_class %chin% cls_ord]
by_cls_p[, enz_f := factor(enz_class, levels = cls_ord)]
by_cls_p[, axes_f := factor(n_axes, levels = c("0", "1", "2", "3"))]

p_ax <- ggplot(by_cls_p, aes(x = pct, y = enz_f, fill = axes_f)) +
  geom_col(width = 0.66, color = "white", linewidth = 0.4) +
  geom_text(
    data = by_cls_p[pct >= 7],
    aes(label = sprintf("%d", n)),
    position = position_stack(vjust = 0.5),
    size = 3.4, fontface = "bold", color = "#1E272E"
  ) +
  scale_fill_manual(values = c("0" = "#CBD5E1", "1" = "#80B1D3", "2" = "#E69F00", "3" = "#D55E00"),
                    name = "# Independent axes") +
  scale_x_continuous(labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  labs(
    title    = "3-Axis Uncharacterized Support by enz_class",
    subtitle = "Axis 1: GO MF=0 | Axis 2: Curated (SGD/Cohen/Rosario) | Axis 3: Low depth",
    x = "Share within enz_class (%)", y = NULL
  ) +
  theme_minimal(base_size = 11.5) +
  theme(
    legend.position    = "top",
    plot.title         = element_text(face = "bold"),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank()
  )

fig_path <- file.path(out_dir, "fig_unchar_3axis_benchmark.png")
ggsave(fig_path, p_jacc | p_ax, width = 14.2, height = 6.2, dpi = 300, bg = "white")
log_msg("PLOT 03", "Saved %s", fig_path)
