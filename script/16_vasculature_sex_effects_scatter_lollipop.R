
## Vasculature — sex-effect scatter plots and lollipops
##
## Produces:
##   Fig 5E        — Sex-effect scatter: EC3
##   Fig 5F        — Sex-effect scatter: EC1
##   Fig 5EF       — Combined EC3 | EC1 (28 × 13 cm)
##
##   Suppl. Fig. 11C   — EC3 sex-concordant lollipop
##   Suppl. Fig. 11D   — EC3 sex-divergent lollipop
##   Suppl. Fig. 11CD  — EC3 paired panels (17 × 8 cm)
##   Suppl. Fig. 11E   — EC1 sex-concordant lollipop
##   Suppl. Fig. 11F   — EC1 sex-divergent lollipop
##   Suppl. Fig. 11EF  — EC1 paired panels (17 × 8 cm)
##
##   Suppl 12A-C   — PC  scatter + concordant + divergent lollipops
##   Suppl 12D-F   — VSMC scatter + concordant + divergent lollipops
##   Suppl 12G-I   — FLC scatter + concordant + divergent lollipops
##   Suppl 12      — All three rows assembled (17 × 22 cm)
##
## DE method: FindMarkers(KO vs WT, logfc.threshold = 0) per sex per cell type
##   — includes all genes for Spearman rho calculation.
##
## Classification (per manuscript Methods):
##   Sex-concordant : |delta| < 0.3, |fc_F| > 0.5, |fc_M| > 0.5,
##                    sign(fc_F) == sign(fc_M)
##   Sex-divergent  : top 30 genes by |delta log2FC|
##
## Input:  app_vasc6m_v2.RData  (from 14_vasculature_preprocessing.R)
## Output: figures/  (pdf + png per panel + assembled figures)
##         data/     (sex-effect tables, GO tables, Spearman summary)
##


# Clean environment =======================
rm(list = ls(all.names = TRUE))
gc()

options(
  max.print = .Machine$integer.max,
  scipen = 999,
  stringsAsFactors = FALSE,
  dplyr.summarise.inform = FALSE
)
set.seed(1)

# libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
  library(ggrastr)
  library(readr)
})


# Directories
setwd("~/Downloads/scRNA/mHPC_6m_2025/vasculature")
figures_dir <- "figures"
data_dir <- "data"


# ── Load data =======
load(file.path(data_dir, "app_vasc6m_v2.RData"))
DefaultAssay(app_vasc6m) <- "RNA"
app_vasc6m <- tryCatch(JoinLayers(app_vasc6m), error = function(e) app_vasc6m)

app_vasc6m$sex      <- factor(app_vasc6m$sex,      levels = c("M", "F"))
app_vasc6m$genotype <- factor(app_vasc6m$genotype, levels = c("WT", "KO"))
app_vasc6m$group    <- factor(app_vasc6m$group,    levels = c("M_WT", "M_KO", "F_WT", "F_KO"))
app_vasc6m$celltype <- factor(app_vasc6m$celltype,
                              levels = c("EC1", "EC2", "EC3", "EC4", "PC", "FLC", "VSMC"))

# ════════════════════════════════════════════════════════
## HELPER FUNCTIONS
# ════════════════════════════════════════════════════════

theme_ms <- function(base_size = 8) {
  theme_classic(base_size = base_size) +
    theme(
      text             = element_text(family = "Arial", colour = "black"),
      axis.text        = element_text(colour = "black"),
      plot.title       = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle    = element_text(size = base_size, colour = "grey25"),
      axis.title       = element_text(size = base_size),
      legend.title     = element_text(size = base_size - 1),
      legend.text      = element_text(size = base_size - 1),
      legend.key.size  = unit(0.32, "cm"),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", size = base_size),
      plot.margin      = margin(3, 3, 3, 3)
    )
}


# Save pdf + png
save_plot <- function(plot, stem, width, height, dir = figures_dir) {
  ggsave(file.path(dir, paste0(stem, ".pdf")),
         plot, device = cairo_pdf, width = width, height = height,
         units = "cm", dpi = 600)
  ggsave(file.path(dir, paste0(stem, ".png")),
         plot, width = width, height = height, units = "cm",
         dpi = 600, bg = "white")
}

# ── Sex-effect DE helper (matches 13_vasculature_manuscript_figures.R) ──────
run_celltype_sex_de <- function(obj, celltype_name, sex_value) {
  sub <- subset(obj, subset = celltype == celltype_name & sex == sex_value)
  Idents(sub) <- "genotype"
  # Check actual cells present, not factor levels — factor levels always include
  # both "WT" and "KO" even when one group has zero cells in the subset.
  n_ko <- sum(as.character(sub$genotype) == "KO")
  n_wt <- sum(as.character(sub$genotype) == "WT")
  if (n_ko == 0 || n_wt == 0) {
    message("    Skipping ", celltype_name, "-", sex_value,
            ": KO n=", n_ko, ", WT n=", n_wt)
    return(tibble(gene = character(), avg_log2FC = numeric(), p_val_adj = numeric()))
  }
  tryCatch(
    FindMarkers(sub, ident.1 = "KO", ident.2 = "WT", logfc.threshold = 0) %>%
      rownames_to_column("gene") %>%
      dplyr::select(gene, avg_log2FC, p_val_adj),
    error = function(e) {
      message("    FindMarkers failed for ", celltype_name, "-", sex_value,
              ": ", conditionMessage(e))
      tibble(gene = character(), avg_log2FC = numeric(), p_val_adj = numeric())
    }
  )
}

prepare_celltype_effects <- function(obj, celltype_name) {
  deg_F <- run_celltype_sex_de(obj, celltype_name, "F") %>%
    rename(fc_F = avg_log2FC, padj_F = p_val_adj)
  deg_M <- run_celltype_sex_de(obj, celltype_name, "M") %>%
    rename(fc_M = avg_log2FC, padj_M = p_val_adj)
  
  effects <- full_join(deg_F, deg_M, by = "gene") %>%
    mutate(
      celltype  = celltype_name,
      delta     = fc_F - fc_M,
      mean_fc   = rowMeans(cbind(fc_F, fc_M), na.rm = TRUE),
      abs_delta = abs(delta)
    )
  
  concordant_genes <- effects %>%
    filter(abs(delta) < 0.3, abs(fc_F) > 0.5, abs(fc_M) > 0.5,
           sign(fc_F) == sign(fc_M)) %>%
    arrange(desc(abs(mean_fc))) %>%
    pull(gene)
  
  divergent_genes <- effects %>%
    arrange(desc(abs_delta)) %>%
    slice_head(n = 30) %>%
    pull(gene)
  
  effects %>%
    mutate(
      class = case_when(
        gene %in% concordant_genes                  ~ "Sex-concordant",
        gene %in% divergent_genes & delta < 0       ~ "Male-biased divergent",
        gene %in% divergent_genes & delta > 0       ~ "Female-biased divergent",
        TRUE                                        ~ "Other"
      )
    )
}

## EC1 and EC3 sex-effect tables
## Load pre-computed CSVs from script 15 if present; recompute otherwise.
# ════════════════════════════════════════════════════════
message("Loading sex-effect tables for EC1 and EC3...")

load_or_compute_effects <- function(ct) {
  tbl_path <- file.path(data_dir, paste0(ct, "_sex_effects.csv"))
  if (file.exists(tbl_path)) {
    read_csv(tbl_path, show_col_types = FALSE)
  } else {
    message("  Table not found for ", ct, " — recomputing from Seurat object")
    prepare_celltype_effects(app_vasc6m, ct)
  }
}

effects_ec1  <- load_or_compute_effects("EC1")
effects_ec3  <- load_or_compute_effects("EC3")
effects_pc   <- load_or_compute_effects("PC")
effects_vsmc <- load_or_compute_effects("VSMC")
effects_flc  <- load_or_compute_effects("FLC")

# ── Lollipop plot functions ──────────────────────────────
# ── Lollipop theme —
theme_lollipop <- function() {
  theme_classic(base_size = 6) +
    theme(
      text            = element_text(family = "Arial", colour = "black"),
      axis.text.x     = element_text(size = 5, colour = "black"),
      axis.text.y     = element_text(size = 4.2, colour = "black"),
      axis.title      = element_text(size = 5.5, colour = "black"),
      plot.title      = element_text(face = "bold", hjust = 0.5, size = 6.2),
      legend.position = "none",
      plot.margin     = margin(3, 3, 3, 8)
    )
}

plot_concordant_lollipop <- function(effects, ct_label, n = 25) {
  d <- effects %>%
    filter(class == "Sex-concordant") %>%
    arrange(desc(abs(mean_fc))) %>%
    slice_head(n = n) %>%
    mutate(gene = reorder(gene, mean_fc))
  
  if (nrow(d) == 0)
    return(ggplot() + theme_void() + labs(title = paste0(ct_label, ": no concordant genes")))
  
  ggplot(d, aes(mean_fc, gene)) +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
    geom_segment(aes(x = 0, xend = mean_fc, yend = gene),
                 linewidth = 0.35, colour = "grey55") +
    geom_point(aes(fill = mean_fc > 0), shape = 21, size = 1.6,
               colour = "black", stroke = 0.18) +
    scale_fill_manual(
      values = c("TRUE" = "#2E7D32", "FALSE" = "#3D6FB6"),
      labels = c("TRUE" = "Concordant AppNL-G-F/Esr2KO-enriched",
                 "FALSE" = "Concordant AppNL-G-F-enriched")
    ) +
    theme_lollipop() +
    labs(x = "Mean log2FC", y = NULL, fill = NULL,
         title = paste0(ct_label, " sex-concordant"))
}

plot_divergent_lollipop <- function(effects, ct_label, n = 25) {
  d <- effects %>%
    filter(grepl("divergent", class)) %>%
    arrange(desc(abs_delta)) %>%
    slice_head(n = n) %>%
    mutate(gene = reorder(gene, delta))
  
  if (nrow(d) == 0)
    return(ggplot() + theme_void() + labs(title = paste0(ct_label, ": no divergent genes")))
  
  ggplot(d, aes(delta, gene)) +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
    geom_segment(aes(x = 0, xend = delta, yend = gene),
                 linewidth = 0.35, colour = "grey55") +
    geom_point(aes(fill = class), shape = 21, size = 1.6,
               colour = "black", stroke = 0.18) +
    scale_fill_manual(values = c(
      "Female-biased divergent" = "#D8902F",
      "Male-biased divergent"   = "#B33A3A"
    )) +
    theme_lollipop() +
    labs(x = "Delta log2FC", y = NULL, fill = NULL,
         title = paste0(ct_label, " sex-divergent"))
}

# ── Sex-effect scatter (for Suppl. Fig. 14) ─────────────
build_scatter_labels <- function(plot_df, n_div = 10, n_con = 8) {
  classified <- plot_df %>% filter(class != "Other", !is.na(fc_F), !is.na(fc_M))
  bind_rows(
    classified %>% filter(grepl("divergent", class)) %>%
      arrange(desc(abs_delta)) %>% slice_head(n = n_div),
    classified %>% filter(class == "Sex-concordant") %>%
      arrange(desc(abs(mean_fc))) %>% slice_head(n = n_con)
  ) %>% distinct(gene, .keep_all = TRUE)
}

plot_sex_scatter <- function(effects, ct_label) {
  d    <- effects %>% filter(!is.na(fc_F), !is.na(fc_M))
  rho  <- suppressWarnings(
    cor(d$fc_F, d$fc_M, use = "complete.obs", method = "spearman"))
  labs <- build_scatter_labels(d)
  
  ggplot(d, aes(fc_F, fc_M, colour = class)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey75") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey75") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                linewidth = 0.35, colour = "grey50") +
    rasterise(geom_point(alpha = 0.75, size = 0.9), dpi = 600) +
    geom_text_repel(data = labs, aes(label = gene), colour = "black",
                    size = 2.2, max.overlaps = Inf, min.segment.length = 0,
                    segment.size = 0.22, box.padding = 0.26) +
    scale_colour_manual(
      values = c("Sex-concordant"          = "#2E7D32",
                 "Male-biased divergent"   = "#B33A3A",
                 "Female-biased divergent" = "#D8902F",
                 "Other"                   = "#C9C9C9"),
      breaks = c("Sex-concordant", "Male-biased divergent",
                 "Female-biased divergent", "Other")
    ) +
    coord_equal() +
    theme_ms(base_size = 7) +
    theme(legend.position = "top") +
    labs(
      x        = "Female AppNL-G-F/Esr2KO vs AppNL-G-F (log2FC)",
      y        = "Male AppNL-G-F/Esr2KO vs AppNL-G-F (log2FC)",
      title    = paste0(ct_label, " vascular cells"),
      subtitle = paste0("Spearman ρ = ", round(rho, 2)),
      colour   = NULL
    )
}

## Fig. 5E — EC3 scatter (main figure) ============
## Fig. 5F — EC1 scatter (main figure) =========
# ════════════════════════════════════════════════════════
message("Building Fig. 5E/F (EC3, EC1 scatters)...")

fig5E <- plot_sex_scatter(effects_ec3, "EC3")
fig5F <- plot_sex_scatter(effects_ec1, "EC1")

save_plot(fig5E, "Fig5E_scatter_EC3", 14, 13)
save_plot(fig5F, "Fig5F_scatter_EC1", 14, 13)

fig5EF <- fig5E | fig5F
save_plot(fig5EF, "Fig5EF_scatter_EC3_EC1", 28, 13)



## Suppl. Fig. 11 C–F — EC3 and EC1 lollipops ===========
message("Building Suppl. Fig. 11 C–F (EC3 and EC1 lollipops)...")

p_ec3_con <- plot_concordant_lollipop(effects_ec3, "EC3", n = 22)
p_ec3_div <- plot_divergent_lollipop(effects_ec3,  "EC3", n = 22)
p_ec1_con <- plot_concordant_lollipop(effects_ec1, "EC1", n = 22)
p_ec1_div <- plot_divergent_lollipop(effects_ec1,  "EC1", n = 22)

save_plot(p_ec3_con, "SupplFig11C_EC3_concordant_lollipop", 8.5, 8)
save_plot(p_ec3_div, "SupplFig11D_EC3_divergent_lollipop",  8.5, 8)
save_plot(p_ec1_con, "SupplFig11E_EC1_concordant_lollipop", 8.5, 8)
save_plot(p_ec1_div, "SupplFig11F_EC1_divergent_lollipop",  8.5, 8)

# Paired panels for Illustrator editing
save_plot(p_ec3_con | p_ec3_div, "SupplFig11CD_EC3_lollipops", 17, 8)
save_plot(p_ec1_con | p_ec1_div, "SupplFig11EF_EC1_lollipops", 17, 8)

# ════════════════════════════════════════════════════════
## Assemble Suppl. Fig. 12
##   Each row: scatter | concordant lollipop | divergent lollipop
##   Row 1 (A–C): PC
##   Row 2 (D–F): VSMC
##   Row 3 (G–I): FLC
##
## Source: assemble_vascular_supp_fig11_12.R (confirmed manuscript)
##   17 × 22 cm
# ════════════════════════════════════════════════════════
message("Assembling Suppl. Fig. 12...")

make_celltype_row <- function(effects, ct_label) {
  plot_sex_scatter(effects, ct_label) |
    plot_concordant_lollipop(effects, ct_label, n = 22) |
    plot_divergent_lollipop(effects, ct_label, n = 22)
}

row_pc   <- make_celltype_row(effects_pc,   "PC")
row_vsmc <- make_celltype_row(effects_vsmc, "VSMC")
row_flc  <- make_celltype_row(effects_flc,  "FLC")

supp12 <- row_pc / row_vsmc / row_flc +
  plot_layout(heights = c(1, 1, 1), widths = c(1.05, 0.95, 0.95)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(family = "Arial", face = "bold", size = 9))
  )

save_plot(supp12, "SupplFig12_PC_VSMC_FLC_scatter_lollipops", 17, 22, dir = figures_dir)

# Individual rows for Illustrator editing
save_plot(row_pc,   "SupplFig12_row_PC",   17, 7, dir = figures_dir)
save_plot(row_vsmc, "SupplFig12_row_VSMC", 17, 7, dir = figures_dir)
save_plot(row_flc,  "SupplFig12_row_FLC",  17, 7, dir = figures_dir)

# ── Summary tables ───────────────────────────────────────
rho_supp12 <- bind_rows(lapply(
  list(EC1 = effects_ec1, EC3 = effects_ec3, PC = effects_pc, VSMC = effects_vsmc, FLC = effects_flc),
  function(eff) {
    d <- eff %>% filter(!is.na(fc_F), !is.na(fc_M))
    tibble(
      celltype         = unique(eff$celltype),
      genes_compared   = nrow(d),
      spearman_rho     = suppressWarnings(
        cor(d$fc_F, d$fc_M, use = "complete.obs", method = "spearman")),
      sex_concordant_n = sum(eff$class == "Sex-concordant", na.rm = TRUE),
      sex_divergent_n  = sum(grepl("divergent", eff$class), na.rm = TRUE)
    )
  }
))
write_csv(rho_supp12, file.path(data_dir, "supp12_spearman_summary.csv"))



message("Done. Outputs written to: ", normalizePath(figures_dir))
message("Fig. 5E/F:      ", file.path(figures_dir, "Fig5EF_scatter_EC3_EC1.pdf"))
message("Suppl. Fig. 11: ", file.path(figures_dir, "SupplFig11CD_EC3_lollipops.pdf"), " / ", file.path(figures_dir, "SupplFig11EF_EC1_lollipops.pdf"))
message("Suppl. Fig. 12: ", file.path(figures_dir, "SupplFig12_PC_VSMC_FLC_scatter_lollipops.pdf"))

