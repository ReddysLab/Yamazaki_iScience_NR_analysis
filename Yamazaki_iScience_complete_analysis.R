#!/usr/bin/env Rscript

# Reproducible analysis script for:
# "Asymmetric Cross-Reactivity of Nuclear Receptors Reveals an Evolutionary
# Buffer Between Estrogen and Androgen Signaling"
#
# This script was consolidated from the original working analysis script,
# reviewer-response analyses, manuscript, and figure deck.
#
# Primary source-data classes:
# - Boltz/Boltz2 protein-ligand prediction outputs.
# - RNA expression-derived summaries/tables, including GTEx and CRPC support
#   data.
#
# Additional support inputs include AR docking pose files and structural
# visualization assets. The script generates the analysis-derived panels and
# source tables for Figure 1, Figure 2B, Figure 3, Figure 4, Figure 6B-G,
# Supplementary Figure 1, and Supplementary File 1 when the required input
# files are present.
#
# Non-R assets:
# - Figure 2A is a ChimeraX structural pose rendering and is referenced by this
#   script when present; Figure 2B and quantitative docking tables are generated.
# - Figure 5 is a conceptual schematic and is recorded in the output manifest.

suppressPackageStartupMessages({
  required_pkgs <- c(
    "dplyr", "tidyr", "purrr", "stringr", "readr", "readxl", "writexl",
    "ggplot2", "patchwork", "ggrepel", "scales", "tibble", "janitor", "forcats"
  )
  missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop(
      "Install missing packages before running: ",
      paste(missing_pkgs, collapse = ", "),
      call. = FALSE
    )
  }

  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(readr)
  library(readxl)
  library(writexl)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(tibble)
  library(janitor)
  library(forcats)
})

# -------------------------------------------------------------------------
# Configuration
# -------------------------------------------------------------------------

get_script_dir <- function() {
  cmd <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  script_path <- sub(file_arg, "", cmd[startsWith(cmd, file_arg)][1])
  if (length(script_path) == 0 || is.na(script_path) || !nzchar(script_path)) {
    return(getwd())
  }
  dirname(normalizePath(script_path, mustWork = FALSE))
}

parse_args <- function() {
  script_dir <- get_script_dir()
  package_root <- normalizePath(file.path(script_dir, ".."), mustWork = FALSE)
  default_project_dir <- file.path(package_root, "data", "source")
  default_out_dir <- file.path(package_root, "outputs")

  args <- commandArgs(trailingOnly = TRUE)
  cfg <- list(
    project_dir = Sys.getenv("NR_PROJECT_DIR", default_project_dir),
    out_dir = Sys.getenv("NR_OUT_DIR", default_out_dir),
    run_gtex = tolower(Sys.getenv("NR_RUN_GTEX", "false")) %in% c("1", "true", "yes"),
    run_crpc = tolower(Sys.getenv("NR_RUN_CRPC", "true")) %in% c("1", "true", "yes")
  )

  for (arg in args) {
    if (str_starts(arg, "--project_dir=")) cfg$project_dir <- str_remove(arg, "^--project_dir=")
    if (str_starts(arg, "--out_dir=")) cfg$out_dir <- str_remove(arg, "^--out_dir=")
    if (str_starts(arg, "--run_gtex=")) cfg$run_gtex <- str_remove(arg, "^--run_gtex=") %in% c("1", "true", "TRUE", "yes")
    if (str_starts(arg, "--run_crpc=")) cfg$run_crpc <- str_remove(arg, "^--run_crpc=") %in% c("1", "true", "TRUE", "yes")
  }
  cfg
}

cfg <- parse_args()
dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfg$out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfg$out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)

paths <- list(
  project_dir = cfg$project_dir,
  nhr_all = file.path(cfg$project_dir, "nhr_comprehensive_results.xlsx"),
  ar = file.path(cfg$project_dir, "AR_ligands.xlsx"),
  mtar = file.path(cfg$project_dir, "mtAR_ligands.xlsx"),
  ancsr1 = file.path(cfg$project_dir, "AncSR1_ligands.xlsx"),
  ancsr2 = file.path(cfg$project_dir, "AncSR2_ligands.xlsx"),
  affinity_shift = file.path(cfg$project_dir, "Affinity_change_mtAR.xlsx"),
  gtex_dir = file.path(cfg$project_dir, "Modeling", "GTEx"),
  gtex_occ_rank = file.path(cfg$project_dir, "Modeling", "GTEx", "Integrated_Occupancy_rankonly", "occ_tissue_long.rds"),
  gtex_summary_receptor = file.path(cfg$project_dir, "Modeling", "GTEx", "SummaryComparison", "NR3_receptor_TPM_summaries_byTissue_bySex.rds"),
  gtex_enzyme = file.path(cfg$project_dir, "Modeling", "GTEx", "Enzyme_heatmaps", "enzyme_TPM_byTissue_bySex.rds"),
  gtex_enzyme_fallback = file.path(cfg$project_dir, "Modeling", "virtual_endocrine", "enz_tbl_GTex_v11_medianTPM.rds"),
  crpc_xlsx = file.path(cfg$project_dir, "Modeling", "41467_2022_32701_MOESM7_ESM.xlsx"),
  crpc_source_data = file.path(cfg$project_dir, "Modeling", "NR3_CRPC_SD4_out", "CRPC_SD4_AR_occupancy", "CRPC_SD4_AR_occupancy_outputs.xlsx"),
  docking_features = file.path(cfg$project_dir, "PBDs", "ligand_features_AR_ESR1.csv"),
  docking_ar_estradiol = file.path(cfg$project_dir, "PBDs", "docked_AR_estradiol.pdbqt"),
  docking_ar_testosterone = file.path(cfg$project_dir, "PBDs", "docked_AR_testosterone.pdbqt"),
  docking_ar_dht = file.path(cfg$project_dir, "PBDs", "docked_AR_dht.pdbqt"),
  figure2_pose = file.path(cfg$project_dir, "Pose", "AR_testosterone_estradiol3.jpg")
)

input_role <- c(
  project_dir = "Package/project root for source inputs",
  nhr_all = "Main Boltz/Boltz2 nuclear receptor-ligand prediction table",
  ar = "AR Boltz/Boltz2 ligand prediction subset",
  mtar = "Mutant AR Boltz/Boltz2 ligand prediction subset",
  ancsr1 = "AncSR1 Boltz/Boltz2 ligand prediction subset",
  ancsr2 = "AncSR2 Boltz/Boltz2 ligand prediction subset",
  affinity_shift = "Boltz/Boltz2-derived WT-vs-mutant AR affinity comparison",
  gtex_dir = "GTEx RNA expression-derived directory",
  gtex_occ_rank = "GTEx-linked RNA expression-derived occupancy table",
  gtex_summary_receptor = "GTEx RNA expression receptor summary",
  gtex_enzyme = "GTEx RNA expression enzyme summary",
  gtex_enzyme_fallback = "Fallback GTEx RNA expression enzyme summary",
  crpc_xlsx = "Raw CRPC RNA expression support workbook retained for provenance",
  crpc_source_data = "CRPC RNA expression-derived AR occupancy source-data workbook",
  docking_features = "Docking/Boltz support ligand feature table",
  docking_ar_estradiol = "AR docking pose support file",
  docking_ar_testosterone = "AR docking pose support file",
  docking_ar_dht = "AR docking pose support file",
  figure2_pose = "Structural visualization support asset"
)

input_class <- c(
  project_dir = "analysis root",
  nhr_all = "Boltz/Boltz2 prediction output",
  ar = "Boltz/Boltz2 prediction output",
  mtar = "Boltz/Boltz2 prediction output",
  ancsr1 = "Boltz/Boltz2 prediction output",
  ancsr2 = "Boltz/Boltz2 prediction output",
  affinity_shift = "Boltz/Boltz2 prediction-derived table",
  gtex_dir = "RNA expression-derived data",
  gtex_occ_rank = "RNA expression-derived data",
  gtex_summary_receptor = "RNA expression-derived data",
  gtex_enzyme = "RNA expression-derived data",
  gtex_enzyme_fallback = "RNA expression-derived data",
  crpc_xlsx = "RNA expression source workbook",
  crpc_source_data = "RNA expression-derived data",
  docking_features = "Docking/Boltz support data",
  docking_ar_estradiol = "Docking support data",
  docking_ar_testosterone = "Docking support data",
  docking_ar_dht = "Docking support data",
  figure2_pose = "Structural visualization support asset"
)

check_inputs <- function(path_list) {
  tibble(
    input = names(path_list),
    source_class = unname(input_class[names(path_list)]),
    role = unname(input_role[names(path_list)]),
    path = unlist(path_list, use.names = FALSE)
  ) %>%
    mutate(exists = file.exists(path))
}

input_manifest <- check_inputs(paths)
write_csv(input_manifest, file.path(cfg$out_dir, "input_manifest.csv"))

must_exist <- c("nhr_all", "ar", "mtar", "ancsr1", "ancsr2", "affinity_shift")
missing_required <- input_manifest %>%
  filter(input %in% must_exist, !exists)
if (nrow(missing_required) > 0) {
  stop("Missing required input files:\n", paste(missing_required$path, collapse = "\n"), call. = FALSE)
}

theme_nr <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0),
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black"),
      legend.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey92", color = NA),
      strip.text = element_text(face = "bold")
    )
}

save_plot <- function(plot, filename, width, height, dpi = 300) {
  path <- file.path(cfg$out_dir, "figures", filename)
  ggsave(path, plot, width = width, height = height, dpi = dpi, bg = "white")
  invisible(path)
}

safe_label <- function(x) {
  x %>%
    str_replace_all("[^A-Za-z0-9]+", "_") %>%
    str_replace_all("^_|_$", "")
}

pic50 <- function(ic50_nm) -log10(as.numeric(ic50_nm))

first_existing <- function(df, candidates) {
  hit <- intersect(candidates, names(df))[1]
  if (is.na(hit)) {
    rep(NA_real_, nrow(df))
  } else {
    df[[hit]]
  }
}

coalesce_probability <- function(df) {
  df %>%
    mutate(
      probability = coalesce(
        suppressWarnings(as.numeric(first_existing(df, c("affinity_probability_binary", "affinity_probability_binary1", "affinity_probability_binary2")))),
        suppressWarnings(as.numeric(first_existing(df, c("confidence_score"))))
      ),
      ic50_nM = suppressWarnings(as.numeric(first_existing(df, c("affinity_pred_ic50_n_m", "affinity_pred_ic50_nm", "affinity_pred_value")))),
      pIC50 = pic50(ic50_nM)
    )
}

read_boltz_file <- function(path, receptor_override = NULL) {
  df <- read_excel(path) %>%
    clean_names() %>%
    coalesce_probability() %>%
    mutate(
      receptor = if (!is.null(receptor_override)) receptor_override else toupper(as.character(.data$gene_symbol)),
      receptor = case_when(
        is.na(receptor) | receptor == "" ~ as.character(.data$uniprot_id),
        TRUE ~ receptor
      ),
      receptor = case_when(
        receptor %in% c("P10275-T877A") ~ "AR_T877A",
        receptor %in% c("ANCSR1") ~ "AncSR1",
        receptor %in% c("ANCSR2") ~ "AncSR2",
        TRUE ~ receptor
      ),
      ligand_name = as.character(.data$ligand_name)
    ) %>%
    filter(!is.na(ligand_name), !is.na(ic50_nM), !is.na(probability))

  if (is.null(receptor_override) && "organism" %in% names(df) && any(df$organism == "Homo sapiens", na.rm = TRUE)) {
    df <- df %>% filter(.data$organism == "Homo sapiens")
  }
  df
}

modern_all <- read_boltz_file(paths$nhr_all)
ar_tbl <- read_boltz_file(paths$ar, "AR")
mtar_tbl <- read_boltz_file(paths$mtar, "AR_T877A")
ancsr1_tbl <- read_boltz_file(paths$ancsr1, "AncSR1")
ancsr2_tbl <- read_boltz_file(paths$ancsr2, "AncSR2")

all_affinity <- bind_rows(modern_all, mtar_tbl, ancsr1_tbl, ancsr2_tbl) %>%
  mutate(
    receptor = recode(
      receptor,
      "ESR1" = "ERa",
      "ESR2" = "ERb",
      "NR3C1" = "GR",
      "NR3C2" = "MR",
      "PGR" = "PR",
      "THRA" = "TRa",
      "THRB" = "TRb",
      .default = receptor
    )
  )

write_csv(
  all_affinity %>%
    select(receptor, ligand_name, ic50_nM, pIC50, probability, everything()),
  file.path(cfg$out_dir, "tables", "all_affinity_cleaned.csv")
)

# -------------------------------------------------------------------------
# Figure 1: Boltz-2 affinity rankings for selected receptors
# -------------------------------------------------------------------------

fig1_receptors <- tribble(
  ~panel, ~receptor, ~title, ~prob_threshold, ~top_n,
  "A", "ERa", "Predicted ERa-ligand affinity", 0.90, 12,
  "B", "ERb", "Predicted ERb-ligand affinity", 0.90, 12,
  "C", "VDR", "Predicted VDR-ligand affinity", 0.90, 12,
  "D", "TRa", "Predicted TRa-ligand affinity", 0.00, 12,
  "E", "TRb", "Predicted TRb-ligand affinity", 0.90, 12,
  "F", "AR", "Predicted AR-ligand affinity", 0.90, 12,
  "G", "PR", "Predicted PR-ligand affinity", 0.90, 12,
  "H", "GR", "Predicted GR-ligand affinity", 0.90, 12,
  "I", "MR", "Predicted MR-ligand affinity", 0.90, 12
)

plot_affinity_bar <- function(data, receptor, panel, title, prob_threshold = 0.90, top_n = 12) {
  plot_df <- data %>%
    filter(.data$receptor == !!receptor) %>%
    filter(.data$probability >= !!prob_threshold) %>%
    arrange(ic50_nM) %>%
    slice_head(n = top_n)

  if (nrow(plot_df) == 0) {
    plot_df <- data %>%
      filter(.data$receptor == !!receptor) %>%
      arrange(ic50_nM) %>%
      slice_head(n = top_n)
  }

  plot_df <- plot_df %>%
    mutate(ligand_name = fct_reorder(ligand_name, pIC50))

  ggplot(plot_df, aes(x = ligand_name, y = pIC50, fill = probability)) +
    geom_col(width = 0.78, color = "grey25", linewidth = 0.15) +
    coord_flip() +
    scale_fill_gradient(low = "#d8e7f4", high = "#164c73", limits = c(0, 1), oob = squish) +
    labs(
      title = paste0(panel, ". ", title),
      x = NULL,
      y = expression(pIC[50]~" = -log10(IC50 nM)"),
      fill = "Probability"
    ) +
    theme_nr()
}

fig1_plots <- pmap(
  fig1_receptors,
  function(panel, receptor, title, prob_threshold, top_n) {
    p <- plot_affinity_bar(all_affinity, receptor, panel, title, prob_threshold, top_n)
    save_plot(p, paste0("Figure1_", panel, "_", safe_label(receptor), "_affinity.png"), 5.2, 4.0)
    p
  }
)

fig1_combined <- wrap_plots(fig1_plots, ncol = 3, guides = "collect") +
  plot_annotation(title = "Figure 1. Boltz-2 predicts asymmetric estradiol affinities across the NR3 subfamily.")
save_plot(fig1_combined, "Figure1_combined_affinity_panels.png", 14, 11)

# -------------------------------------------------------------------------
# Figure 3: AR T877A mutation affinity shifts
# -------------------------------------------------------------------------

shift_raw <- read_excel(paths$affinity_shift) %>%
  clean_names()

delta_col <- names(shift_raw)[str_detect(names(shift_raw), "pic|delta|x_p_ic")]
delta_col <- delta_col[str_detect(delta_col, "mt|wt|delta|x_p_ic|pic50")][1]

shift_tbl <- shift_raw %>%
  mutate(
    ligand_name = as.character(.data$ligand_name),
    wt_ic50 = as.numeric(.data$wt_ar_affinity_pred_ic50_n_m),
    mt_ic50 = as.numeric(.data$mt_ar_affinity_pred_ic50_n_m),
    wt_prob = as.numeric(.data$wt_ar_affinity_probability_binary),
    mt_prob = as.numeric(.data$mt_ar_affinity_probability_binary),
    wt_pIC50 = pic50(wt_ic50),
    mt_pIC50 = pic50(mt_ic50),
    delta_pIC50 = if (!is.na(delta_col)) as.numeric(.data[[delta_col]]) else mt_pIC50 - wt_pIC50,
    max_prob = pmax(wt_prob, mt_prob, na.rm = TRUE)
  ) %>%
  filter(!is.na(ligand_name), !is.na(wt_ic50), !is.na(mt_ic50))

write_csv(shift_tbl, file.path(cfg$out_dir, "tables", "Figure3_AR_T877A_affinity_shift.csv"))

fig3a <- plot_affinity_bar(bind_rows(all_affinity, mtar_tbl), "AR_T877A", "A", "Predicted mutant AR(T877A)-ligand affinity", 0.93, 14)
save_plot(fig3a, "Figure3A_AR_T877A_affinity.png", 5.5, 4.3)

fig3b_df <- shift_tbl %>% filter(str_to_lower(ligand_name) == "estradiol")
fig3b <- fig3b_df %>%
  select(ligand_name, wt_ic50, mt_ic50) %>%
  pivot_longer(c(wt_ic50, mt_ic50), names_to = "receptor", values_to = "ic50_nM") %>%
  mutate(receptor = recode(receptor, wt_ic50 = "WT AR", mt_ic50 = "AR T877A")) %>%
  ggplot(aes(x = receptor, y = ic50_nM, fill = receptor)) +
  geom_col(width = 0.65, color = "grey25", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.2f nM", ic50_nM)), vjust = -0.35, size = 3.3) +
  scale_fill_manual(values = c("WT AR" = "#4f83b7", "AR T877A" = "#b74f6f")) +
  labs(title = "B. Predicted estradiol affinity", x = NULL, y = "Predicted IC50 (nM)") +
  coord_cartesian(ylim = c(0, max(fig3b_df$wt_ic50, fig3b_df$mt_ic50, na.rm = TRUE) * 1.25)) +
  guides(fill = "none") +
  theme_nr()
save_plot(fig3b, "Figure3B_AR_T877A_estradiol_ic50.png", 4.0, 4.0)

fig3c_df <- shift_tbl %>%
  filter(max_prob >= 0.90) %>%
  mutate(label_flag = abs(delta_pIC50) >= quantile(abs(delta_pIC50), 0.80, na.rm = TRUE))

fig3c <- ggplot(fig3c_df, aes(x = wt_ic50, y = mt_ic50, color = delta_pIC50)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45") +
  geom_point(size = 2.5, alpha = 0.9) +
  ggrepel::geom_text_repel(
    data = filter(fig3c_df, label_flag),
    aes(label = ligand_name),
    size = 3,
    max.overlaps = Inf
  ) +
  scale_x_log10(labels = label_number()) +
  scale_y_log10(labels = label_number()) +
  scale_color_gradient2(low = "#2c6da4", mid = "grey85", high = "#b83b4b", midpoint = 0) +
  labs(
    title = "C. Ligand affinity shift in mutant AR",
    x = "WT AR predicted IC50 (nM)",
    y = "AR T877A predicted IC50 (nM)",
    color = "Delta pIC50"
  ) +
  theme_nr()
save_plot(fig3c, "Figure3C_AR_T877A_WT_vs_mutant_scatter.png", 5.2, 4.5)

fig3_combined <- fig3a + fig3b + fig3c + plot_layout(widths = c(1.2, 0.9, 1.2))
save_plot(fig3_combined, "Figure3_combined_AR_T877A.png", 14, 4.8)

# -------------------------------------------------------------------------
# Figure 4: ancestral receptor affinity profiles and NR3 heatmap
# -------------------------------------------------------------------------

fig4b <- plot_affinity_bar(all_affinity, "AncSR1", "B", "Predicted AncSR1-ligand affinity", 0.874, 12)
fig4c <- plot_affinity_bar(all_affinity, "AncSR2", "C", "Predicted AncSR2-ligand affinity", 0.874, 12)
save_plot(fig4b, "Figure4B_AncSR1_affinity.png", 5.2, 4.0)
save_plot(fig4c, "Figure4C_AncSR2_affinity.png", 5.2, 4.0)

nr3_order <- c("AncSR1", "AncSR2", "ERa", "ERb", "AR", "PR", "GR", "MR")
ligand_order <- c(
  "Pregnenolone", "Progesterone", "17a-Hydroxyprogesterone",
  "Deoxycorticosterone", "Aldosterone", "Corticosterone", "Hydrocortisone",
  "Androstenedione", "Testosterone", "Dihydrotestosterone", "Estrone", "Estradiol"
)

fig4d_df <- all_affinity %>%
  filter(receptor %in% nr3_order, ligand_name %in% ligand_order) %>%
  group_by(receptor, ligand_name) %>%
  slice_max(order_by = probability, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    receptor = factor(receptor, levels = nr3_order),
    ligand_name = factor(ligand_name, levels = ligand_order)
  )

fig4d <- ggplot(fig4d_df, aes(x = ligand_name, y = receptor, fill = pIC50)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient(low = "#17324d", high = "#ffe27a", na.value = "grey90") +
  labs(
    title = "D. NR3 ancestral-to-modern steroid affinity landscape",
    x = NULL,
    y = NULL,
    fill = "pIC50"
  ) +
  theme_nr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(fig4d, "Figure4D_NR3_ancestral_modern_heatmap.png", 8.5, 4.2)

fig4_combined <- (fig4b + fig4c) / fig4d + plot_annotation(title = "Figure 4. Ancestral receptor analysis")
save_plot(fig4_combined, "Figure4_combined_ancestral_analysis.png", 11, 8)

# -------------------------------------------------------------------------
# Figure 6 and Supplementary Figure 1: endocrine occupancy / expression
# -------------------------------------------------------------------------

conc_df <- tribble(
  ~sex, ~phase, ~ligand_name, ~conc_nM, ~source,
  "Male", "Adult", "Testosterone", 21.5, "Framingham LC-MS/MS",
  "Male", "Adult", "Estradiol", 0.158, "Framingham LC-MS/MS",
  "Male", "Adult", "Estrone", 0.159, "Framingham LC-MS/MS",
  "Male", "Adult", "Hydrocortisone", 350.0, "Fanelli LC-MS/MS 8-10am",
  "Male", "Adult", "Corticosterone", 8.0, "Fanelli LC-MS/MS 8-10am",
  "Female", "Early_follicular", "Estradiol", 0.179, "Fanelli LC-MS/MS 8-10am",
  "Female", "Early_follicular", "Estrone", 0.149, "Fanelli LC-MS/MS 8-10am",
  "Female", "Early_follicular", "Testosterone", 0.691, "Fanelli LC-MS/MS 8-10am",
  "Female", "Early_follicular", "Dihydrotestosterone", 0.149, "Fanelli LC-MS/MS 8-10am",
  "Female", "Early_follicular", "Progesterone", 0.36, "Fanelli LC-MS/MS 8-10am",
  "Female", "Early_follicular", "Hydrocortisone", 300.3, "Fanelli LC-MS/MS 8-10am",
  "Female", "Early_follicular", "Corticosterone", 8.99, "Fanelli LC-MS/MS 8-10am",
  "Female", "Mid_luteal", "Estradiol", 0.373, "Fanelli LC-MS/MS 8-10am",
  "Female", "Mid_luteal", "Estrone", 0.238, "Fanelli LC-MS/MS 8-10am",
  "Female", "Mid_luteal", "Progesterone", 11.67, "Fanelli LC-MS/MS 8-10am",
  "Female", "Mid_luteal", "Hydrocortisone", 313.8, "Fanelli LC-MS/MS 8-10am",
  "Female", "Mid_luteal", "Corticosterone", 7.46, "Fanelli LC-MS/MS 8-10am"
)

vew_model_parameters <- tribble(
  ~parameter_group, ~parameter, ~value, ~unit, ~source_or_rationale, ~used_in,
  "Model identity", "Model name", "Virtual Endocrine World (VEW)", NA_character_, "Exploratory endocrine-context model used for manuscript Figure 6 and Supplementary Figure 1C", "Figure 6; Supplementary Figure 1C",
  "Model scope", "Interpretation", "Exploratory contextualization, not a quantitative physiological simulator", NA_character_, "Reviewer-response clarification; avoids overclaiming absolute in vivo occupancy", "Figure 6; Results/Discussion",
  "Boltz/Boltz2 affinity", "IC50", "affinity_pred_IC50_nM", "nM", "Boltz/Boltz2 receptor-ligand prediction output", "All receptor-ligand compatibility calculations",
  "Boltz/Boltz2 affinity", "Krel definition", "IC50(ligand, receptor) / minimum IC50(within receptor)", "unitless", "Rank-only normalization within each receptor; lower IC50 gives Krel = 1", "Figure6_rank_only_receptor_occupancy.csv",
  "Boltz/Boltz2 affinity", "Krel treatment in sensitivity analysis", "held fixed", NA_character_, "Krel is a receptor-ligand constant derived from Boltz/Boltz2 and is not varied in plasma sensitivity analysis", "Supplementary Figure 1C",
  "Plasma input", "Ligand concentration", "conc_nM", "nM", "Sex/phase-specific plasma steroid concentration inputs listed in plasma_concentrations_used.csv", "Figure 6 rank-only occupancy",
  "Rank-only drive", "Drive equation", "drive = conc_nM / Krel", "relative drive", "Combines ligand availability with fixed receptor-ligand compatibility", "Figure6_rank_only_receptor_occupancy.csv",
  "Rank-only occupancy", "Fraction equation", "frac_occ = drive / sum(drive within sex-phase-receptor)", "fraction", "Competitive normalization across modeled ligands for each receptor context", "Figure6_rank_only_receptor_occupancy.csv",
  "Figure 6B-D baseline", "Baseline source", "Displayed Figure 6B-D composition vectors", "fraction", "Baseline vectors are stored in SupplementaryFigure1C_VEW_baseline_occupancy.csv and normalized to sum to 1 within each context", "Figure 6B-D; Supplementary Figure 1C",
  "Sensitivity analysis", "Perturbed input", "conventional ligand availability", "fold-change", "Only the conventional ligand in each context is varied; other composition components are rescaled by competitive normalization", "Supplementary Figure 1C",
  "Sensitivity analysis", "Fold changes", "0.5, 1, 2", "x baseline", "Simple Krel-fixed one-at-a-time concentration sensitivity requested in reviewer response", "Supplementary Figure 1C",
  "Sensitivity analysis", "AR conventional ligand", "Testosterone", NA_character_, "Conventional AR ligand in male adult prostate context", "Supplementary Figure 1C",
  "Sensitivity analysis", "ERbeta conventional ligand", "Estradiol", NA_character_, "Conventional ERbeta ligand in early follicular ovary context", "Supplementary Figure 1C",
  "Sensitivity analysis", "PR conventional ligand", "Progesterone", NA_character_, "Conventional PR ligand in mid-luteal liver context", "Supplementary Figure 1C",
  "RNA expression", "GTEx receptor expression", "median TPM by tissue and sex", "TPM", "RNA expression-derived GTEx summary table", "Supplementary Figure 1A",
  "RNA expression", "GTEx enzyme expression", "median TPM by tissue and sex", "TPM", "RNA expression-derived GTEx steroidogenic enzyme summary table", "Supplementary Figure 1B",
  "CRPC context", "Tumor RNA expression source", "CRPC SD4 RNA-expression-derived AR occupancy source-data workbook", NA_character_, "Used to reproduce Figure 6F-G paired CRPC panels", "Figure 6F-G"
)

write_csv(conc_df, file.path(cfg$out_dir, "tables", "plasma_concentrations_used.csv"))
write_csv(vew_model_parameters, file.path(cfg$out_dir, "tables", "VEW_model_parameter_table.csv"))

compute_rank_only_occupancy <- function(affinity, concentration) {
  affinity %>%
    filter(receptor %in% c("AR", "ERa", "ERb", "PR", "GR", "MR")) %>%
    filter(ligand_name %in% concentration$ligand_name) %>%
    group_by(receptor) %>%
    mutate(krel = ic50_nM / min(ic50_nM, na.rm = TRUE)) %>%
    ungroup() %>%
    inner_join(concentration, by = "ligand_name", relationship = "many-to-many") %>%
    mutate(drive = conc_nM / krel) %>%
    group_by(sex, phase, receptor) %>%
    mutate(frac_occ = drive / sum(drive, na.rm = TRUE)) %>%
    ungroup()
}

occ_rank <- compute_rank_only_occupancy(all_affinity, conc_df)
write_csv(occ_rank, file.path(cfg$out_dir, "tables", "Figure6_rank_only_receptor_occupancy.csv"))

plot_occ_pie <- function(occ_df, receptor, sex, phase, title) {
  df <- occ_df %>%
    filter(.data$receptor == !!receptor, .data$sex == !!sex, .data$phase == !!phase) %>%
    arrange(desc(frac_occ)) %>%
    mutate(
      ligand_plot = if_else(frac_occ < 0.03, "Other", ligand_name)
    ) %>%
    group_by(ligand_plot) %>%
    summarise(frac_occ = sum(frac_occ), .groups = "drop") %>%
    arrange(desc(frac_occ)) %>%
    mutate(label = if_else(frac_occ >= 0.10, percent(frac_occ, accuracy = 1), ""))

  ggplot(df, aes(x = "", y = frac_occ, fill = ligand_plot)) +
    geom_col(width = 1, color = "white", linewidth = 0.3) +
    coord_polar(theta = "y") +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 3) +
    labs(title = title, fill = "Ligand") +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "right")
}

fig6b <- plot_occ_pie(occ_rank, "AR", "Male", "Adult", "B. AR occupancy: prostate, male adult proxy")
fig6c <- plot_occ_pie(occ_rank, "ERb", "Female", "Early_follicular", "C. ERb occupancy: ovary, early follicular proxy")
fig6d <- plot_occ_pie(occ_rank, "PR", "Female", "Mid_luteal", "D. PR occupancy: liver, mid-luteal proxy")
save_plot(fig6b, "Figure6B_AR_Male_Adult_occupancy_pie.png", 5.0, 4.0)
save_plot(fig6c, "Figure6C_ERb_Female_EarlyFollicular_occupancy_pie.png", 5.0, 4.0)
save_plot(fig6d, "Figure6D_PR_Female_MidLuteal_occupancy_pie.png", 5.0, 4.0)

make_testosterone_sweep <- function(affinity, base_conc, receptor = "AR") {
  t_sweep <- 10 ^ seq(log10(0.1), log10(80), length.out = 120)
  map_dfr(t_sweep, function(t_nm) {
    conc_i <- base_conc %>%
      filter(sex == "Male", phase == "Adult") %>%
      mutate(conc_nM = if_else(ligand_name == "Testosterone", t_nm, conc_nM))
    compute_rank_only_occupancy(affinity, conc_i) %>%
      filter(.data$receptor == !!receptor, sex == "Male", phase == "Adult") %>%
      mutate(testosterone_nM = t_nm)
  })
}

sweep_tbl <- make_testosterone_sweep(all_affinity, conc_df, "AR")
write_csv(sweep_tbl, file.path(cfg$out_dir, "tables", "Figure6E_AR_testosterone_sweep.csv"))

fig6e <- sweep_tbl %>%
  filter(frac_occ >= 0.01 | ligand_name %in% c("Testosterone", "Estradiol", "Dihydrotestosterone")) %>%
  ggplot(aes(x = testosterone_nM, y = frac_occ, color = ligand_name)) +
  annotate("rect", xmin = 0.1, xmax = 1, ymin = -Inf, ymax = Inf, alpha = 0.08, fill = "#b83b4b") +
  annotate("rect", xmin = 1, xmax = 8, ymin = -Inf, ymax = Inf, alpha = 0.08, fill = "#cc8a00") +
  annotate("rect", xmin = 8, xmax = 35, ymin = -Inf, ymax = Inf, alpha = 0.08, fill = "#2f8f5b") +
  geom_line(linewidth = 1) +
  scale_x_log10(breaks = c(0.1, 1, 8, 21.5, 35, 80), labels = label_number()) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(
    title = "E. AR occupancy across a testosterone sweep",
    x = "Plasma testosterone concentration (nM)",
    y = "Fractional AR occupancy",
    color = "Ligand"
  ) +
  theme_nr()
save_plot(fig6e, "Figure6E_AR_testosterone_sweep.png", 6.0, 4.2)

fig6_combined <- (fig6b + fig6c + fig6d) / fig6e +
  plot_annotation(title = "Figure 6. Physiologically constrained endocrine modeling")
save_plot(fig6_combined, "Figure6_combined_rank_only_endocrine_model.png", 12, 8)

# Optional: if the CRPC workbook and sheet structure are available, capture a
# reproducible placeholder table pointing readers to the data source. The
# full patient-specific code is kept optional because source sheet names differ
# between downloaded supplement versions.
if (cfg$run_crpc && file.exists(paths$crpc_xlsx)) {
  crpc_sheets <- excel_sheets(paths$crpc_xlsx)
  write_csv(tibble(sheet = crpc_sheets), file.path(cfg$out_dir, "tables", "CRPC_input_workbook_sheets.csv"))
}

normalize_expression_summary <- function(expr_tbl) {
  df <- as_tibble(expr_tbl)
  if (all(c("gene", "TPM_median") %in% names(df))) {
    return(df)
  }
  if (all(c("receptor_gene", "TPM_median") %in% names(df))) {
    return(df %>% mutate(gene = as.character(receptor_gene)))
  }
  if (!"gene" %in% names(df) && all(c("tissue", "sex") %in% names(df))) {
    value_cols <- setdiff(names(df), c("tissue", "sex", "n", "phase"))
    return(
      df %>%
        pivot_longer(all_of(value_cols), names_to = "gene", values_to = "TPM_median") %>%
        mutate(TPM_median = as.numeric(TPM_median))
    )
  }
  stop("Could not normalize expression table. Columns found: ", paste(names(df), collapse = ", "), call. = FALSE)
}

plot_expression_heatmap <- function(expr_tbl, genes, title, filename,
                                    palette = c(low = "grey96", high = "#1f6f5b"),
                                    preserve_tissue_labels = FALSE,
                                    fill_limits = c(0, NA),
                                    width = 9.5, height = 6.5) {
  plot_df <- expr_tbl %>%
    normalize_expression_summary() %>%
    filter(gene %in% genes) %>%
    mutate(
      tissue = if (preserve_tissue_labels) tissue else str_replace_all(tissue, "_", " "),
      gene = factor(gene, levels = genes)
    )

  tissue_order <- plot_df %>%
    group_by(tissue) %>%
    summarise(tissue_total = sum(TPM_median, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(tissue_total)) %>%
    pull(tissue)

  plot_df <- plot_df %>%
    mutate(tissue = factor(tissue, levels = rev(tissue_order)))

  p <- ggplot(plot_df, aes(x = gene, y = tissue, fill = log2(TPM_median + 1))) +
    geom_tile(color = "white", linewidth = 0.2) +
    facet_grid(. ~ sex) +
    scale_fill_gradient(
      low = palette[["low"]],
      high = palette[["high"]],
      limits = fill_limits,
      oob = scales::squish
    ) +
    labs(title = title, x = NULL, y = NULL, fill = "log2(TPM+1)") +
    theme_nr() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.spacing.x = grid::unit(0.5, "lines")
    )

  save_plot(p, filename, width, height)
  p
}

if (file.exists(paths$gtex_summary_receptor)) {
  rx_summ <- readRDS(paths$gtex_summary_receptor)

  supp1a <- plot_expression_heatmap(
    rx_summ,
    genes = c("AR", "ESR1", "ESR2", "PGR", "NR3C1", "NR3C2"),
    title = "Supplementary Figure 1A. Steroid receptor expression across GTEx tissues",
    filename = "SupplementaryFigure1A_NR3_receptor_expression_heatmap.png"
  )
} else {
  message("Skipping Supplementary Figure 1A: receptor GTEx summary RDS not found.")
}

if (file.exists(paths$gtex_enzyme) || file.exists(paths$gtex_enzyme_fallback)) {
  enzyme_source <- if (file.exists(paths$gtex_enzyme)) paths$gtex_enzyme else paths$gtex_enzyme_fallback
  enz_tbl <- readRDS(enzyme_source)
  steroid_enzyme_genes <- c(
    "CYP11A1", "HSD3B1", "HSD3B2", "CYP17A1", "HSD17B3", "AKR1C3",
    "SRD5A1", "SRD5A2", "SRD5A3", "CYP19A1", "HSD11B1", "HSD11B2",
    "CYP11B1", "CYP11B2", "SULT1E1", "SULT2A1", "STS"
  )
  enz_long <- normalize_expression_summary(enz_tbl) %>%
    filter(gene %in% steroid_enzyme_genes)

  write_csv(
    enz_long,
    file.path(cfg$out_dir, "tables", "SupplementaryFigure1B_steroidogenic_enzyme_expression_source.csv")
  )

  enzyme_highlights <- enz_long %>%
    group_by(gene) %>%
    arrange(desc(TPM_median), .by_group = TRUE) %>%
    slice_head(n = 6) %>%
    ungroup() %>%
    mutate(log2_TPM_plus1 = log2(TPM_median + 1)) %>%
    select(gene, tissue, sex, TPM_median, log2_TPM_plus1)

  write_csv(
    enzyme_highlights,
    file.path(cfg$out_dir, "tables", "SupplementaryFigure1B_top_tissues_by_enzyme.csv")
  )

  supp1b <- plot_expression_heatmap(
    enz_long,
    genes = steroid_enzyme_genes,
    title = "Steroid enzyme expression across tissues (median TPM)",
    filename = "SupplementaryFigure1B_steroidogenic_enzyme_expression_heatmap.png",
    palette = c(low = "grey98", high = "#8b000b"),
    preserve_tissue_labels = TRUE,
    fill_limits = c(0, 8),
    width = 13.5,
    height = 7.0
  )
} else {
  message("Skipping Supplementary Figure 1B: enzyme GTEx summary RDS not found.")
}

# -------------------------------------------------------------------------
# Figure 2B and docking source tables: AR docking pose centroid overlap
# -------------------------------------------------------------------------

parse_vina_scores <- function(path) {
  lines <- readLines(path, warn = FALSE)
  result_lines <- lines[str_detect(lines, "REMARK VINA RESULT")]
  if (length(result_lines) == 0) {
    return(tibble(file = path, model = integer(), vina_score_kcal_mol = numeric(), rmsd_lb = numeric(), rmsd_ub = numeric()))
  }
  tibble(raw = result_lines) %>%
    mutate(
      file = path,
      model = row_number(),
      nums = str_match(raw, "RESULT:\\s*([-0-9.]+)\\s+([-0-9.]+)\\s+([-0-9.]+)")
    ) %>%
    transmute(
      file,
      model,
      vina_score_kcal_mol = as.numeric(nums[, 2]),
      rmsd_lb = as.numeric(nums[, 3]),
      rmsd_ub = as.numeric(nums[, 4])
    )
}

docking_score_files <- c(
  paths$docking_ar_estradiol,
  paths$docking_ar_testosterone,
  paths$docking_ar_dht
) %>%
  keep(file.exists)

if (length(docking_score_files) > 0 && file.exists(paths$docking_features)) {
  vina_scores <- map_dfr(docking_score_files, parse_vina_scores) %>%
    mutate(
      file_stub = basename(file),
      receptor = "AR",
      ligand = case_when(
        str_detect(str_to_lower(file_stub), "estradiol") ~ "Estradiol",
        str_detect(str_to_lower(file_stub), "dht|dihydrotestosterone") ~ "Dihydrotestosterone",
        str_detect(str_to_lower(file_stub), "testosterone") ~ "Testosterone",
        TRUE ~ file_stub
      )
    )

  best_vina <- vina_scores %>%
    group_by(file, receptor, ligand) %>%
    slice_min(vina_score_kcal_mol, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(receptor, ligand, vina_score_kcal_mol)

  features_ar <- read_csv(paths$docking_features, show_col_types = FALSE) %>%
    filter(receptor == "AR") %>%
    mutate(
      ligand = recode(ligand, dht = "Dihydrotestosterone", estradiol = "Estradiol", testosterone = "Testosterone", .default = str_to_title(ligand)),
      ligand_group = case_when(
        ligand == "Estradiol" ~ "estrogen",
        ligand %in% c("Testosterone", "Dihydrotestosterone", "Androstenediol") ~ "androgen",
        TRUE ~ ligand_class
      )
    )

  target_docking_ligands <- c("Estradiol", "Testosterone", "Dihydrotestosterone")
  features_focus <- features_ar %>% filter(ligand %in% target_docking_ligands)

  pairwise_centroid <- expand_grid(
    ligand_1 = features_focus$ligand,
    ligand_2 = features_focus$ligand
  ) %>%
    filter(ligand_1 < ligand_2) %>%
    left_join(features_focus %>% select(ligand_1 = ligand, x1 = com_x, y1 = com_y, z1 = com_z), by = "ligand_1") %>%
    left_join(features_focus %>% select(ligand_2 = ligand, x2 = com_x, y2 = com_y, z2 = com_z), by = "ligand_2") %>%
    mutate(centroid_distance_A = sqrt((x1 - x2)^2 + (y1 - y2)^2 + (z1 - z2)^2)) %>%
    arrange(centroid_distance_A)

  ar_affinity_key <- ar_tbl %>%
    transmute(
      ligand = ligand_name,
      boltz_pred_ic50_nM = as.numeric(ic50_nM),
      boltz_probability = as.numeric(probability)
    ) %>%
    filter(ligand %in% c("Estradiol", "Testosterone", "Dihydrotestosterone", "Androstenediol")) %>%
    arrange(boltz_pred_ic50_nM)

  docking_summary <- features_focus %>%
    select(receptor, ligand, ligand_group, com_x, com_y, com_z, dist_res1, cont_res1) %>%
    left_join(best_vina %>% select(ligand, vina_score_kcal_mol), by = "ligand") %>%
    left_join(ar_affinity_key, by = "ligand") %>%
    arrange(match(ligand, target_docking_ligands))

  write_csv(vina_scores, file.path(cfg$out_dir, "tables", "Figure2B_all_vina_pose_scores.csv"))
  write_csv(best_vina, file.path(cfg$out_dir, "tables", "Figure2B_best_vina_scores.csv"))
  write_csv(features_ar, file.path(cfg$out_dir, "tables", "Figure2B_AR_ligand_pose_centroids.csv"))
  write_csv(pairwise_centroid, file.path(cfg$out_dir, "tables", "Figure2B_AR_key_ligand_centroid_distances.csv"))
  write_csv(docking_summary, file.path(cfg$out_dir, "tables", "Figure2B_AR_docking_boltz_summary.csv"))

  fig2b <- ggplot(features_focus, aes(x = com_x, y = com_y, color = ligand, shape = ligand_group)) +
    geom_point(size = 4) +
    geom_text(aes(label = ligand), nudge_x = 0.035, nudge_y = 0.08, hjust = 0, show.legend = FALSE, size = 3.5, check_overlap = FALSE) +
    coord_equal(clip = "off") +
    scale_x_continuous(expand = expansion(mult = c(0.12, 0.42))) +
    scale_y_continuous(expand = expansion(mult = 0.25)) +
    scale_color_manual(values = c("Estradiol" = "#b8336a", "Testosterone" = "#2c6da4", "Dihydrotestosterone" = "#3f8f5b")) +
    labs(
      title = "AR docking pose centroid overlap",
      subtitle = "Estradiol and androgen poses occupy the same AR docking region",
      x = "Ligand centroid x-coordinate (Angstrom)",
      y = "Ligand centroid y-coordinate (Angstrom)",
      color = "Ligand",
      shape = "Class"
    ) +
    theme_nr(10) +
    theme(plot.margin = margin(8, 20, 8, 8))

  save_plot(fig2b, "Figure2B_AR_docking_pose_centroid_overlap.png", 5.5, 4.5)
  ggsave(file.path(cfg$out_dir, "figures", "Figure2B_AR_docking_pose_centroid_overlap.pdf"), fig2b, width = 5.5, height = 4.5, bg = "white")

  write_xlsx(
    list(
      best_vina_scores = best_vina,
      ar_pose_centroids = features_ar,
      key_centroid_distances = pairwise_centroid,
      ar_boltz_affinity = ar_affinity_key,
      docking_summary = docking_summary
    ),
    file.path(cfg$out_dir, "Figure2B_docking_source_data.xlsx")
  )
} else {
  message("Skipping Figure 2B docking outputs: required docking PDBQT/features files not found.")
}

# -------------------------------------------------------------------------
# Figure 6F-G: CRPC SD4 AR occupancy outputs from source-data workbook
# -------------------------------------------------------------------------

ligand_colors <- c(
  "Estradiol" = "#cf2b2e",
  "Estrone" = "#e63939",
  "Estriol" = "#ff3131",
  "Dihydrotestosterone" = "#10245c",
  "Testosterone" = "#2b64ad",
  "Androstenedione" = "#3688e8",
  "Androstenediol" = "#58c5e6",
  "DHEA" = "#a7def5",
  "Aldosterone" = "#0d4a37",
  "Deoxycorticosterone" = "#1d8b43",
  "Cortisone" = "#7020a0",
  "Hydrocortisone" = "#9026b0",
  "Corticosterone" = "#b04bc0",
  "11-Deoxycortisol" = "#d8b5df",
  "Progesterone" = "#f35bad",
  "Other" = "#bfc7cc"
)

if (file.exists(paths$crpc_source_data)) {
  crpc_pair <- read_excel(paths$crpc_source_data, sheet = "Pair_E2_and_dAR")
  crpc_comp_long <- read_excel(paths$crpc_source_data, sheet = "Pair_AR_composition_long")
  crpc_comp_summary <- read_excel(paths$crpc_source_data, sheet = "Composition_summary")
  crpc_tests <- read_excel(paths$crpc_source_data, sheet = "Ligand_paired_tests")

  write_csv(crpc_pair, file.path(cfg$out_dir, "tables", "Figure6G_CRPC_pair_E2_and_dAR.csv"))
  write_csv(crpc_comp_long, file.path(cfg$out_dir, "tables", "Figure6FG_CRPC_AR_composition_long.csv"))
  write_csv(crpc_comp_summary, file.path(cfg$out_dir, "tables", "Figure6F_CRPC_composition_summary.csv"))
  write_csv(crpc_tests, file.path(cfg$out_dir, "tables", "Figure6F_CRPC_ligand_paired_tests.csv"))

  e2_stats <- crpc_pair %>%
    summarise(
      n = sum(!is.na(BL) & !is.na(PRO)),
      p_wilcoxon = wilcox.test(PRO, BL, paired = TRUE, exact = FALSE)$p.value,
      median_delta = median(PRO - BL, na.rm = TRUE)
    )
  write_csv(e2_stats, file.path(cfg$out_dir, "tables", "Figure6G_CRPC_E2_paired_statistics.csv"))

  fig6g <- crpc_pair %>%
    select(patient, BL, PRO) %>%
    pivot_longer(c(BL, PRO), names_to = "time", values_to = "estradiol_fraction") %>%
    mutate(time = factor(time, levels = c("BL", "PRO"))) %>%
    ggplot(aes(x = time, y = estradiol_fraction, group = patient)) +
    geom_line(color = "grey70", linewidth = 0.45) +
    geom_point(aes(color = time), size = 2.2, show.legend = FALSE) +
    stat_summary(aes(group = 1), fun = mean, geom = "line", linewidth = 1.4, color = "black") +
    stat_summary(aes(group = 1), fun = mean, geom = "point", size = 2.6, color = "black") +
    annotate(
      "text", x = 1.06, y = max(crpc_pair$PRO, crpc_pair$BL, na.rm = TRUE),
      hjust = 0, vjust = 1,
      label = paste0("n=", e2_stats$n, "\npaired Wilcoxon p=", signif(e2_stats$p_wilcoxon, 3), "\nmedian (PRO - BL)=", round(e2_stats$median_delta, 3)),
      size = 3
    ) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    scale_color_manual(values = c("BL" = "grey70", "PRO" = "#cf2b2e")) +
    labs(
      title = "Baseline vs progression (metastatic CRPC)",
      x = NULL,
      y = "AR occupancy by estradiol (fraction)"
    ) +
    theme_nr(10)
  save_plot(fig6g, "Figure6G_CRPC_AR_E2_paired.png", 4.6, 4.2)

  top_ligands_crpc <- crpc_comp_summary %>%
    group_by(ligand) %>%
    summarise(max_mean = max(mean, na.rm = TRUE), .groups = "drop") %>%
    slice_max(max_mean, n = 8, with_ties = FALSE) %>%
    pull(ligand)

  crpc_comp_plot <- crpc_comp_summary %>%
    filter(ligand %in% top_ligands_crpc) %>%
    mutate(
      time = factor(time, levels = c("BL", "PRO")),
      ligand = factor(ligand, levels = rev(top_ligands_crpc))
    )

  fig6f <- ggplot(crpc_comp_plot, aes(x = ligand, y = mean, fill = time)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "grey35", linewidth = 0.2) +
    geom_errorbar(aes(ymin = pmax(mean - sem, 0), ymax = mean + sem), position = position_dodge(width = 0.72), width = 0.2, linewidth = 0.25) +
    coord_flip() +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    scale_fill_manual(values = c("BL" = "grey70", "PRO" = "#cf2b2e")) +
    labs(
      title = "Change in AR ligand composition",
      x = NULL,
      y = "Mean fractional AR occupancy",
      fill = NULL
    ) +
    theme_nr(9)
  save_plot(fig6f, "Figure6F_CRPC_AR_composition_BL_vs_PRO.png", 5.4, 4.2)
} else {
  message("Skipping Figure 6F-G CRPC plots: CRPC source-data workbook not found.")
}

# -------------------------------------------------------------------------
# Supplementary Figure 1C: Figure 6-consistent VEW sensitivity analysis
# -------------------------------------------------------------------------

vew_baseline <- tribble(
  ~context_id, ~context_label, ~receptor, ~conventional_ligand, ~ligand_name, ~frac_occ, ~source_note,
  "AR_male_adult", "AR, male adult prostate", "AR", "Testosterone", "Estradiol", 0.17, "Displayed Figure 6B label",
  "AR_male_adult", "AR, male adult prostate", "AR", "Testosterone", "Dihydrotestosterone", 0.12, "Displayed Figure 6B label",
  "AR_male_adult", "AR, male adult prostate", "AR", "Testosterone", "Testosterone", 0.37, "Displayed Figure 6B label",
  "AR_male_adult", "AR, male adult prostate", "AR", "Testosterone", "Androstenedione", 0.08, "Displayed Figure 6B unlabeled slice",
  "AR_male_adult", "AR, male adult prostate", "AR", "Testosterone", "Androstenediol", 0.10, "Displayed Figure 6B unlabeled slice",
  "AR_male_adult", "AR, male adult prostate", "AR", "Testosterone", "DHEA", 0.05, "Displayed Figure 6B unlabeled slice",
  "AR_male_adult", "AR, male adult prostate", "AR", "Testosterone", "Cortisone", 0.11, "Displayed Figure 6B label",
  "ERb_female_early", "ERbeta, early follicular ovary", "ERb", "Estradiol", "Estradiol", 0.52, "Displayed Figure 6C label",
  "ERb_female_early", "ERbeta, early follicular ovary", "ERb", "Estradiol", "Estrone", 0.01, "Displayed Figure 6C unlabeled slice",
  "ERb_female_early", "ERbeta, early follicular ovary", "ERb", "Estradiol", "Estriol", 0.01, "Displayed Figure 6C unlabeled slice",
  "ERb_female_early", "ERbeta, early follicular ovary", "ERb", "Estradiol", "Dihydrotestosterone", 0.04, "Displayed Figure 6C unlabeled slice",
  "ERb_female_early", "ERbeta, early follicular ovary", "ERb", "Estradiol", "Testosterone", 0.08, "Displayed Figure 6C unlabeled slice",
  "ERb_female_early", "ERbeta, early follicular ovary", "ERb", "Estradiol", "Androstenedione", 0.04, "Displayed Figure 6C unlabeled slice",
  "ERb_female_early", "ERbeta, early follicular ovary", "ERb", "Estradiol", "Androstenediol", 0.15, "Displayed Figure 6C label",
  "ERb_female_early", "ERbeta, early follicular ovary", "ERb", "Estradiol", "DHEA", 0.11, "Displayed Figure 6C label",
  "ERb_female_early", "ERbeta, early follicular ovary", "ERb", "Estradiol", "Cortisone", 0.04, "Displayed Figure 6C unlabeled slice",
  "PR_female_luteal", "PR, mid-luteal liver", "PR", "Progesterone", "Progesterone", 0.47, "Displayed Figure 6D label",
  "PR_female_luteal", "PR, mid-luteal liver", "PR", "Progesterone", "DHEA", 0.17, "Displayed Figure 6D label",
  "PR_female_luteal", "PR, mid-luteal liver", "PR", "Progesterone", "Cortisone", 0.09, "Displayed Figure 6D unlabeled slice",
  "PR_female_luteal", "PR, mid-luteal liver", "PR", "Progesterone", "Testosterone", 0.08, "Displayed Figure 6D unlabeled slice",
  "PR_female_luteal", "PR, mid-luteal liver", "PR", "Progesterone", "Dihydrotestosterone", 0.07, "Displayed Figure 6D unlabeled slice",
  "PR_female_luteal", "PR, mid-luteal liver", "PR", "Progesterone", "Androstenedione", 0.07, "Displayed Figure 6D unlabeled slice",
  "PR_female_luteal", "PR, mid-luteal liver", "PR", "Progesterone", "Estradiol", 0.03, "Displayed Figure 6D unlabeled slice",
  "PR_female_luteal", "PR, mid-luteal liver", "PR", "Progesterone", "Estrone", 0.01, "Displayed Figure 6D unlabeled slice",
  "PR_female_luteal", "PR, mid-luteal liver", "PR", "Progesterone", "Hydrocortisone", 0.01, "Displayed Figure 6D unlabeled slice"
) %>%
  group_by(context_id) %>%
  mutate(frac_occ = frac_occ / sum(frac_occ)) %>%
  ungroup()

vew_context_parameters <- vew_baseline %>%
  group_by(context_id, context_label, receptor, conventional_ligand) %>%
  summarise(
    modeled_ligands = paste(ligand_name, collapse = "; "),
    baseline_conventional_ligand_fraction = frac_occ[ligand_name == conventional_ligand][1],
    baseline_top_ligand = ligand_name[which.max(frac_occ)],
    baseline_top_ligand_fraction = max(frac_occ),
    baseline_fraction_sum = sum(frac_occ),
    sensitivity_multipliers = "0.5x, 1x, 2x conventional ligand availability; Krel fixed",
    .groups = "drop"
  ) %>%
  mutate(
    tissue_context = case_when(
      context_id == "AR_male_adult" ~ "prostate",
      context_id == "ERb_female_early" ~ "ovary",
      context_id == "PR_female_luteal" ~ "liver",
      TRUE ~ NA_character_
    ),
    sex = case_when(
      context_id == "AR_male_adult" ~ "Male",
      context_id %in% c("ERb_female_early", "PR_female_luteal") ~ "Female",
      TRUE ~ NA_character_
    ),
    endocrine_phase = case_when(
      context_id == "AR_male_adult" ~ "Adult",
      context_id == "ERb_female_early" ~ "Early follicular",
      context_id == "PR_female_luteal" ~ "Mid luteal",
      TRUE ~ NA_character_
    )
  ) %>%
  select(
    context_id, context_label, receptor, tissue_context, sex, endocrine_phase,
    conventional_ligand, modeled_ligands, baseline_conventional_ligand_fraction,
    baseline_top_ligand, baseline_top_ligand_fraction, baseline_fraction_sum,
    sensitivity_multipliers
  )

vew_apply_multiplier <- function(df, perturbed_ligand, multiplier) {
  df %>%
    mutate(
      drive = frac_occ * if_else(ligand_name == perturbed_ligand, multiplier, 1),
      sensitivity_frac = drive / sum(drive)
    ) %>%
    select(-drive)
}

vew_composition_sensitivity <- vew_baseline %>%
  group_by(context_id) %>%
  group_modify(function(df, key) {
    conv <- unique(df$conventional_ligand)
    bind_rows(
      df %>% mutate(scenario = "Baseline", scenario_order = 2, multiplier = 1, sensitivity_frac = frac_occ),
      vew_apply_multiplier(df, conv, 0.5) %>% mutate(scenario = "0.5x", scenario_order = 1, multiplier = 0.5),
      vew_apply_multiplier(df, conv, 2) %>% mutate(scenario = "2x", scenario_order = 3, multiplier = 2)
    )
  }) %>%
  ungroup() %>%
  group_by(context_id, scenario, scenario_order) %>%
  mutate(rank_in_scenario = rank(desc(sensitivity_frac), ties.method = "first")) %>%
  ungroup()

vew_primary_sensitivity_summary <- vew_composition_sensitivity %>%
  filter(ligand_name == conventional_ligand) %>%
  group_by(context_id, context_label, conventional_ligand) %>%
  summarise(
    baseline_frac = sensitivity_frac[scenario == "Baseline"][1],
    min_frac = min(sensitivity_frac),
    max_frac = max(sensitivity_frac),
    .groups = "drop"
  )

write_csv(vew_baseline, file.path(cfg$out_dir, "tables", "SupplementaryFigure1C_VEW_baseline_occupancy.csv"))
write_csv(vew_context_parameters, file.path(cfg$out_dir, "tables", "VEW_context_parameter_table.csv"))
write_csv(vew_composition_sensitivity, file.path(cfg$out_dir, "tables", "SupplementaryFigure1C_VEW_composition_sensitivity.csv"))
write_csv(vew_primary_sensitivity_summary, file.path(cfg$out_dir, "tables", "SupplementaryFigure1C_VEW_primary_sensitivity_summary.csv"))

vew_plot_df <- vew_composition_sensitivity %>%
  mutate(
    context_label = factor(context_label, levels = c("AR, male adult prostate", "ERbeta, early follicular ovary", "PR, mid-luteal liver")),
    scenario = factor(scenario, levels = c("0.5x", "Baseline", "2x")),
    label = if_else(sensitivity_frac >= 0.08, percent(sensitivity_frac, accuracy = 1), "")
  )

vew_ligand_colors <- ligand_colors[names(ligand_colors) %in% unique(vew_plot_df$ligand_name)]
vew_plot_df <- vew_plot_df %>%
  mutate(ligand_name = factor(ligand_name, levels = names(vew_ligand_colors)))

supp1c <- ggplot(vew_plot_df, aes(x = scenario, y = sensitivity_frac, fill = ligand_name)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5), color = "white", fontface = "bold", size = 3.2) +
  facet_wrap(~context_label, ncol = 1) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = vew_ligand_colors, drop = FALSE, name = "Ligand") +
  guides(fill = guide_legend(ncol = 5, byrow = TRUE, override.aes = list(color = "#4A4A4A", linewidth = 0.25))) +
  labs(
    title = "VEW composition sensitivity",
    subtitle = "Baseline reproduces Figure 6B-D; conventional ligand availability varied at 0.5x and 2x.",
    x = NULL,
    y = "Fractional receptor occupancy"
  ) +
  theme_nr(11) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 9),
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "bottom",
    legend.text = element_text(size = 8.5),
    legend.title = element_text(face = "bold", size = 9.5),
    legend.key.size = grid::unit(0.42, "cm"),
    panel.spacing.y = grid::unit(0.6, "lines")
  )

save_plot(supp1c, "SupplementaryFigure1C_VEW_composition_sensitivity.png", 11.5, 8.8)
ggsave(file.path(cfg$out_dir, "figures", "SupplementaryFigure1C_VEW_composition_sensitivity.pdf"), supp1c, width = 11.5, height = 8.8, bg = "white")

write_xlsx(
  list(
    model_parameters = vew_model_parameters,
    context_parameters = vew_context_parameters,
    baseline_occupancy = vew_baseline,
    composition_sensitivity = vew_composition_sensitivity,
    primary_sensitivity_summary = vew_primary_sensitivity_summary
  ),
  file.path(cfg$out_dir, "SupplementaryFigure1C_VEW_sensitivity_source_data.xlsx")
)

# -------------------------------------------------------------------------
# Manuscript/deck figure manifest
# -------------------------------------------------------------------------

figure_manifest <- tribble(
  ~manuscript_item, ~script_output, ~status,
  "Figure 1A-I", "figures/Figure1_combined_affinity_panels.png", "generated",
  "Figure 2A", paths$figure2_pose, "external ChimeraX structural pose asset, referenced when present",
  "Figure 2B", "figures/Figure2B_AR_docking_pose_centroid_overlap.png", if (exists("fig2b")) "generated from docking pose centroid source data" else "skipped: docking source files missing",
  "Figure 3A-C", "figures/Figure3_combined_AR_T877A.png", "generated",
  "Figure 4A", "evolutionary/phylogeny schematic in PowerPoint deck", "external schematic, not an R analysis output",
  "Figure 4B-D", "figures/Figure4_combined_ancestral_analysis.png", "generated",
  "Figure 5A-C", "conceptual schematic in PowerPoint deck", "external schematic, not an R analysis output",
  "Figure 6A", "Virtual Endocrine World schematic in PowerPoint deck", "external schematic, not an R analysis output",
  "Figure 6B-E", "figures/Figure6_combined_rank_only_endocrine_model.png", "generated",
  "Figure 6F", "figures/Figure6F_CRPC_AR_composition_BL_vs_PRO.png", if (exists("fig6f")) "generated from CRPC SD4 source-data workbook" else "skipped: CRPC source-data workbook missing",
  "Figure 6G", "figures/Figure6G_CRPC_AR_E2_paired.png", if (exists("fig6g")) "generated from CRPC SD4 source-data workbook" else "skipped: CRPC source-data workbook missing",
  "Supplementary Figure 1A", "figures/SupplementaryFigure1A_NR3_receptor_expression_heatmap.png", if (exists("supp1a")) "generated" else "skipped: GTEx receptor summary missing",
  "Supplementary Figure 1B", "figures/SupplementaryFigure1B_steroidogenic_enzyme_expression_heatmap.png", if (exists("supp1b")) "generated" else "skipped: GTEx enzyme summary missing",
  "Supplementary Figure 1C", "figures/SupplementaryFigure1C_VEW_composition_sensitivity.png", "generated",
  "Supplementary File 1", "tables/all_affinity_cleaned.csv", "generated"
)

write_csv(figure_manifest, file.path(cfg$out_dir, "figure_manifest.csv"))

source_data_sheets <- list(
  input_manifest = input_manifest,
  figure_manifest = figure_manifest,
  all_affinity_cleaned = all_affinity %>% select(receptor, ligand_name, ic50_nM, pIC50, probability),
  figure3_t877a_shift = shift_tbl,
  figure6_occupancy = occ_rank,
  vew_model_parameters = vew_model_parameters,
  vew_context_parameters = vew_context_parameters,
  plasma_concentrations = conc_df,
  suppfig1c_vew_baseline = vew_baseline,
  suppfig1c_vew_sensitivity = vew_composition_sensitivity,
  suppfig1c_vew_summary = vew_primary_sensitivity_summary
)

if (exists("docking_summary")) {
  source_data_sheets$figure2b_docking_summary <- docking_summary
  source_data_sheets$figure2b_centroid_distances <- pairwise_centroid
  source_data_sheets$figure2b_vina_scores <- best_vina
}

if (exists("crpc_pair")) {
  source_data_sheets$figure6g_crpc_pair <- crpc_pair
  source_data_sheets$figure6f_crpc_composition <- crpc_comp_summary
  source_data_sheets$figure6f_crpc_tests <- crpc_tests
}

write_xlsx(source_data_sheets, file.path(cfg$out_dir, "analysis_source_data.xlsx"))

message("Done. Outputs written to: ", normalizePath(cfg$out_dir, mustWork = FALSE))
