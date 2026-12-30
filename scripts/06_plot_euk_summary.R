# ==============================================================================
# scripts/06_plot_euk_summary.R
#
# STEP 6 (VISUALIZATION ONLY):
# Reads ONLY the compact summary TSV tables produced by Steps 02-05 (instant!)
# and exports 3 high-contrast, publication-ready figures into output/06_figures/:
#   1. fig1_euk_evidence_availability.png
#   2. fig2_euk_substrate_classes.png
#   3. fig3_subtype_scopes_and_exact.png
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("/media/benjamin/DATA/GitHub/uniprot-substrate-finder/config.R")
source(file.path(ROOT_DIR, "R/helpers_io.R"))

ensure_dir(OUT_FIG)

# High-contrast colorblind-safe palette
COL_SM       <- "#0072B2"  # Gold  | SmallMol
COL_SM_LGT   <- "#80B1D3"  # Silver| SmallMol
COL_MAC      <- "#D55E00"  # Gold  | Macro
COL_MAC_LGT  <- "#FDB462"  # Silver| Macro
COL_NM       <- "#009E73"  # Gold  | NonMetabolic
COL_NM_LGT   <- "#8DD3C7"  # Silver| NonMetabolic
COL_CONF     <- "#E69F00"  # Conflict
COL_UNCL     <- "#CBD5E1"  # Unclassified
COL_DARK     <- "#1E272E"
COL_MUTED    <- "#475569"

fmt_num <- function(x) {
  ifelse(x >= 1e6, sprintf("%.2fM", x / 1e6),
  ifelse(x >= 1e3, sprintf("%.1fk", x / 1e3), format(x, big.mark = ",")))
}

theme_clean <- function(base_size = 12.5) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title         = element_text(face = "bold", size = base_size + 2, color = COL_DARK, margin = margin(b = 4)),
      plot.subtitle      = element_text(size = base_size - 1.5, color = COL_MUTED, margin = margin(b = 8)),
      plot.caption       = element_text(size = 8.5, color = "#64748B", hjust = 0),
      axis.title         = element_text(face = "bold", size = base_size - 0.5, color = COL_DARK),
      axis.text          = element_text(size = base_size - 1, color = COL_DARK),
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_blank(),
      plot.background    = element_rect(fill = "white", color = NA),
      panel.background   = element_rect(fill = "white", color = NA)
    )
}

# --- Figure 1: Evidence Availability Across 2.17M Eukaryotic Enzymes ----------
evid_sum <- fread(file.path(OUT_EVID, "step02_evidence_summary.tsv"))
meta_map <- data.table(
  feature = c("go_cat_macro", "go_cat_prot", "go_cat_dna", "go_cat_rna", "go_bp_sm",
              "ec_is_macro", "ec_is_sm", "ec_is_nonmetab", "ec_has_conflict",
              "rhea_is_macro", "rhea_is_sm", "rhea_is_nonmetab", "rhea_has_conflict",
              "path_is_sm", "path_is_macro"),
  source  = c(rep("1. GO DAG (GO.db)", 5),
              rep("2. EC (rules + ec2go + rhea2ec)", 4),
              rep("3. Rhea (RDF + rhea2go)", 4),
              rep("4. UniPathway (curated)", 2)),
  label   = c("MF: Macromol. catalysis (all)", "MF: Protein catalysis", "MF: DNA catalysis",
              "MF: RNA catalysis", "BP: Small-mol. metabolism",
              "EC: Macromolecule", "EC: SmallMol", "EC: NonMetabolic (3.6.4/5, 7.*)", "EC: Multi-EC conflict",
              "Rhea: Macromolecule", "Rhea: SmallMol", "Rhea: NonMetabolic (transport/NTP)", "Rhea: Multi-Rhea conflict",
              "Pathway: SmallMol", "Pathway: Macromolecule"),
  role    = c("Macro", "Macro", "Macro", "Macro", "SmallMol",
              "Macro", "SmallMol", "NonMetabolic", "Conflict",
              "Macro", "SmallMol", "NonMetabolic", "Conflict",
              "SmallMol", "Macro")
)
ev_plot <- merge(evid_sum, meta_map, by = "feature", all.x = TRUE)
ev_plot[, fill_col := fcase(
  role == "SmallMol",     COL_SM,
  role == "Macro",        COL_MAC,
  role == "NonMetabolic", COL_NM,
  default =               COL_CONF
)]
ev_plot[, label_f := factor(label, levels = rev(meta_map$label))]

p1 <- ggplot(ev_plot, aes(x = pct, y = label_f, fill = fill_col)) +
  geom_col(width = 0.70) +
  scale_fill_identity() +
  geom_text(aes(label = sprintf("%.1f%% (%s)", pct, fmt_num(n_pos))),
            hjust = -0.06, size = 3.5, fontface = "bold", color = COL_DARK) +
  scale_x_continuous(limits = c(0, 68), expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  facet_wrap(~ source, scales = "free_y", ncol = 1) +
  labs(
    title    = "Structured Substrate Evidence Availability Across Eukaryotes",
    subtitle = "Blue = SmallMol | Orange = Macro | Teal = NonMetabolic | Amber = Conflict (n = 2,167,033 enzymes)",
    x        = "% of Eukaryotic Reference Enzymes",
    y        = NULL,
    caption  = "UniProt 2026_01 (human reviewed-only) | Rhea RDF SPARQL + ec2go + Bioconductor GO.db + curated UniPathway"
  ) +
  theme_clean(12) +
  theme(strip.text = element_text(face = "bold", size = 11.5, hjust = 0, color = COL_DARK))

fig1 <- file.path(OUT_FIG, "fig1_euk_evidence_availability.png")
ggsave(fig1, p1, width = 10.8, height = 8.4, dpi = 300, bg = "white")
log_msg("STEP 06", "Saved %s", fig1)

# --- Figure 2: Classified sub_class x sub_tier + Support Patterns -------------
cls_sum <- fread(file.path(OUT_CLASS, "step03_class_summary.tsv"))
sup_sum <- fread(file.path(OUT_CLASS, "step03_support_patterns.tsv"))

cls_ord <- c("Unclassified", "Conflict", "NonMetabolic", "SmallMol", "Macro")
cls_sum[, sub_class_f := factor(sub_class, levels = cls_ord)]
cls_sum[, sub_tier_f  := factor(sub_tier, levels = c("Gold", "Silver", "Excluded", "Unclassified"))]
cls_sum[, fill_col := fcase(
  sub_class == "SmallMol"     & sub_tier == "Gold",   COL_SM,
  sub_class == "SmallMol",                            COL_SM_LGT,
  sub_class == "Macro"        & sub_tier == "Gold",   COL_MAC,
  sub_class == "Macro",                               COL_MAC_LGT,
  sub_class == "NonMetabolic" & sub_tier == "Gold",   COL_NM,
  sub_class == "NonMetabolic",                        COL_NM_LGT,
  sub_class == "Conflict",                            COL_CONF,
  default =                                           COL_UNCL
)]

cls_tot <- cls_sum[, .(n_tot = sum(n), pct_tot = sum(pct)), by = .(sub_class, sub_class_f)]
cls_gld <- cls_sum[sub_tier == "Gold", .(n_gold = sum(n)), by = sub_class]
cls_tot <- merge(cls_tot, cls_gld, by = "sub_class", all.x = TRUE)
cls_tot[is.na(n_gold), n_gold := 0L]
cls_tot[, lbl := fifelse(
  sub_class %chin% c("SmallMol", "Macro", "NonMetabolic"),
  sprintf("%s (%.1f%%)\nGold: %.1f%%", fmt_num(n_tot), pct_tot, 100 * n_gold / n_tot),
  sprintf("%s (%.1f%%)", fmt_num(n_tot), pct_tot)
)]

p2_left <- ggplot(cls_sum, aes(x = pct, y = sub_class_f, fill = fill_col, group = sub_tier_f)) +
  geom_col(width = 0.66, color = "white", linewidth = 0.5, position = position_stack(reverse = TRUE)) +
  scale_fill_identity() +
  geom_text(data = cls_tot, aes(x = pct_tot + 1.2, y = sub_class_f, label = lbl),
            inherit.aes = FALSE, hjust = 0, size = 3.6, fontface = "bold", color = COL_DARK, lineheight = 1.05) +
  scale_x_continuous(limits = c(0, 72), expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(
    title    = "Eukaryotic Substrate Classes & Tiers",
    subtitle = "Dark = Gold (>=2 concordant sources) | Light = Silver (1 source)",
    x = "% of Enzymes (n = 2.17M)", y = NULL
  ) +
  theme_clean(12)

sup_top <- sup_sum[sub_class %chin% c("SmallMol", "Macro"), head(.SD, 6), by = sub_class]
sup_top[, fill_col := fcase(
  sub_class == "SmallMol" & sub_tier == "Gold", COL_SM,
  sub_class == "SmallMol",                      COL_SM_LGT,
  sub_class == "Macro"    & sub_tier == "Gold", COL_MAC,
  default =                                     COL_MAC_LGT
)]
sup_top[, pat_ord := factor(paste(sub_class, sub_sources, sep = "___"),
                            levels = rev(paste(sub_class, sub_sources, sep = "___")))]

p2_right <- ggplot(sup_top, aes(x = pct_of_class, y = pat_ord, fill = fill_col)) +
  geom_col(width = 0.66) +
  scale_fill_identity() +
  scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
  geom_text(aes(label = sprintf("%.1f%% (%s)", pct_of_class, fmt_num(n))),
            hjust = -0.06, size = 3.4, fontface = "bold", color = COL_DARK) +
  scale_x_continuous(limits = c(0, max(sup_top$pct_of_class) + 28), expand = c(0, 0),
                     labels = function(x) paste0(x, "%")) +
  facet_wrap(~ sub_class, scales = "free_y", ncol = 1) +
  labs(
    title    = "Top Evidence Combinations per Class",
    subtitle = "Multi-source bars = Gold | Single-source bars = Silver",
    x = "% Within Assigned Class", y = NULL
  ) +
  theme_clean(12) +
  theme(strip.text = element_text(face = "bold", size = 11.5, hjust = 0))

fig2 <- file.path(OUT_FIG, "fig2_euk_substrate_classes.png")
ggsave(fig2, (p2_left | p2_right) + plot_layout(widths = c(1.05, 1.15)),
       width = 14.5, height = 7.4, dpi = 300, bg = "white")
log_msg("STEP 06", "Saved %s", fig2)

# --- Figure 3: Subtype Shares Across 3 Scopes + Exact Substrate Coverage ------
sc_dt <- fread(file.path(OUT_MASTER, "step05_subtype_distribution_by_scope.tsv"))
ex_dt <- fread(file.path(OUT_EXACT, "step04_exact_summary.tsv"))

sc_plot <- sc_dt[sub_class %chin% c("SmallMol", "Macro")]
sc_plot[, scope_lbl := fcase(
  scope == "All_Eukaryotes_HQ", "All Eukaryotes HQ",
  scope == "Human_Reviewed_HQ", "Human Reviewed HQ",
  default =                     "Yeast Reviewed HQ"
)]
sc_plot[, scope_lbl := factor(scope_lbl, levels = c("Yeast Reviewed HQ", "Human Reviewed HQ", "All Eukaryotes HQ"))]

sm_ord  <- rev(c("Lipid", "SmallMol_Other", "Carbohydrate", "AminoAcid", "Nucleotide", "Cofactor_Vit", "OrganicAcid"))
mac_ord <- rev(c("Protein", "RNA", "DNA", "Macro_Other", "Prot_NA", "DNA_RNA"))
sc_plot[, sub_type_f := factor(sub_type, levels = c(mac_ord, sm_ord))]

p3_left <- ggplot(sc_plot, aes(x = pct_within_subclass, y = sub_type_f, fill = scope_lbl)) +
  geom_col(position = position_dodge(width = 0.76), width = 0.68) +
  scale_fill_manual(values = c("All Eukaryotes HQ" = "#1F618D",
                               "Human Reviewed HQ" = "#D55E00",
                               "Yeast Reviewed HQ" = "#009E73"),
                    name = NULL) +
  facet_wrap(~ sub_class, scales = "free_y", ncol = 1) +
  scale_x_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.08))) +
  labs(
    title    = "Substrate Subtype Shares Across Scopes (HQ)",
    subtitle = "All 7 SmallMol chemical classes + 6 Macro subtypes",
    x = "% Within sub_class", y = NULL
  ) +
  theme_clean(11.8) +
  theme(legend.position = "top",
        strip.text = element_text(face = "bold", size = 11.5, hjust = 0))

ex_dt[, ev_f := factor(sub_evidence, levels = c("Exp", "Curated", "Automated"))]
ex_dt[, cls_f := factor(sub_class, levels = rev(c("SmallMol", "Macro", "NonMetabolic", "Conflict")))]

p3_right <- ggplot(ex_dt, aes(x = n_proteins, y = cls_f, fill = ev_f)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.4) +
  scale_fill_manual(values = c("Exp" = "#009E73", "Curated" = "#0072B2", "Automated" = "#94A3B8"),
                    name = "sub_evidence") +
  geom_text(data = ex_dt[, .(n_tot = sum(n_proteins),
                             pct_sm = round(100 * sum(n_with_main_sm) / sum(n_proteins), 1)),
                         by = cls_f],
            aes(x = n_tot + 25000, y = cls_f,
                label = sprintf("%s\n(%.1f%% ChEBI)", fmt_num(n_tot), pct_sm)),
            inherit.aes = FALSE, hjust = 0, size = 3.4, fontface = "bold", color = COL_DARK) +
  scale_x_continuous(labels = fmt_num, limits = c(0, 1.32e6), expand = c(0, 0)) +
  labs(
    title    = "Exact Substrate Molecules (Rhea-ChEBI)",
    subtitle = "n = 2,038,494 unique enzymes; currency/cofactors separated",
    x = "Number of Enzymes with Rhea ID", y = NULL
  ) +
  theme_clean(11.8) +
  theme(legend.position = "top")

fig3 <- file.path(OUT_FIG, "fig3_subtype_scopes_and_exact.png")
ggsave(fig3, (p3_left | p3_right) + plot_layout(widths = c(1.15, 1.0)),
       width = 14.8, height = 7.6, dpi = 300, bg = "white")
log_msg("STEP 06", "Saved %s", fig3)
log_msg("STEP 06", "Done.")
