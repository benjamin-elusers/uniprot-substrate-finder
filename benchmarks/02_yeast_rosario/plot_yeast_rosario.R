# ==============================================================================
# benchmarks/02_yeast_rosario/plot_yeast_rosario.R
# Diagnostic figures for Benchmark 2 (Yeast vs Rosario manual curation).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))

out_dir <- file.path(BENCH_DIR, "02_yeast_rosario/output")

# --- Figure 1: enz_class (5-group) alignment with Rosario ---------------------
xtab <- fread(file.path(out_dir, "yeast_enz_class_vs_rosario.tsv"))
xtab[, enz_class := factor(enz_class, levels = rev(c("consensus", "inferred", "putative", "nonenzyme", "uncharacterized", "other")))]
xtab[, rosario_class := factor(rosario_class, levels = c("Small metabolites", "Proteins", "DNA/RNA", "Unclassified", "Not in Rosario"))]

pal_ros <- c(
  "Small metabolites" = "#0072B2",
  "Proteins"          = "#D55E00",
  "DNA/RNA"           = "#88419D",
  "Unclassified"      = "#CBD5E1",
  "Not in Rosario"    = "#94A3B8"
)

p_enz <- ggplot(xtab[enz_class != "other"], aes(x = pct_within_enz_class, y = enz_class, fill = rosario_class)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.4) +
  geom_text(
    data = xtab[enz_class != "other" & pct_within_enz_class >= 6],
    aes(label = sprintf("%d", n)),
    position = position_stack(vjust = 0.5),
    size = 3.6, fontface = "bold", color = "#1E272E"
  ) +
  scale_fill_manual(values = pal_ros, name = "Rosario curation") +
  scale_x_continuous(labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  labs(
    title    = "Yeast 5-Group enz_class vs. Rosario Manual Curation",
    subtitle = "Labels show protein counts within each enz_class (n = 6,066 S288c proteins)",
    x        = "Share within enz_class (%)",
    y        = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position    = "top",
    plot.title         = element_text(face = "bold", size = 14.5),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank()
  )

fig1 <- file.path(out_dir, "fig_yeast_enz_class_vs_rosario.png")
ggsave(fig1, p_enz, width = 10.8, height = 5.4, dpi = 300, bg = "white")
log_msg("PLOT 02", "Saved %s", fig1)

# --- Figure 2: Substrate Criteria & Combinations vs. Rosario ------------------
indiv <- fread(file.path(out_dir, "yeast_individual_criteria.tsv"))
combo <- fread(file.path(out_dir, "yeast_combination_benchmark.tsv"))

indiv[, col := fifelse(grepl("diag", label), "#94A3B8",
               fifelse(target == "SmallMol", "#0072B2", "#D55E00"))]
indiv[, label_f := factor(label, levels = rev(label))]

p_ind <- ggplot(indiv, aes(x = agreement_pct, y = label_f, fill = col)) +
  geom_col(width = 0.68) +
  scale_fill_identity() +
  geom_text(aes(label = sprintf("%.1f%% (%d/%d | R=%.1f%%)",
                                agreement_pct, n_matched, n_flagged, recall_pct)),
            hjust = -0.05, size = 3.3, fontface = "bold", color = "#1E272E") +
  scale_x_continuous(limits = c(0, 145), expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(
    title    = "Individual Structured Criteria: % Agreement with Rosario",
    subtitle = "Blue = SmallMol | Orange = Macro | Grey = GO binding (diagnostic only, excluded)",
    x = "Agreement with Rosario (%)", y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())

combo[, comb_f := factor(combination, levels = rev(combination))]
combo_long <- melt(combo, id.vars = c("comb_f", "n_sm_or_macro", "n_nonmetab_sep", "n_conflict", "gold_agree_pct"),
                   measure.vars = c("agreement_pct", "coverage_pct"),
                   variable.name = "metric", value.name = "pct")
combo_long[, metric := fifelse(metric == "agreement_pct", "Agreement (%)", "SM+Macro Coverage (%)")]
combo_long[, col := fifelse(metric == "Agreement (%)", "#0072B2", "#94A3B8")]

p_cmb <- ggplot(combo_long, aes(x = pct, y = comb_f, fill = col, group = metric)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  scale_fill_identity() +
  geom_text(aes(label = sprintf("%.1f%%", pct)),
            position = position_dodge(width = 0.72), hjust = -0.08, size = 3.4, fontface = "bold") +
  scale_x_continuous(limits = c(0, 118), expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(
    title    = "Combined Rules: Agreement (Blue) vs. SM+Macro Coverage (Grey)",
    subtitle = "n = 1,816 labeled yeast enzymes (Rhea RDF + ec2go + curated UniPathway)",
    x = "Percentage (%)", y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())

fig2 <- file.path(out_dir, "fig_yeast_substrate_benchmark.png")
ggsave(fig2, p_ind / p_cmb + plot_layout(heights = c(1.25, 0.95)),
       width = 11.8, height = 8.6, dpi = 300, bg = "white")
log_msg("PLOT 02", "Saved %s", fig2)
