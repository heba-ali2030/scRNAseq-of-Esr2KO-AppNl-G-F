## Ttr — Fig. 6 and Supplemental Figs. 13–14
##
## Standalone. Loads three datasets directly.
##
## Produces:
##   Fig. 6A  — Ttr violin: astrocytes across groups
##   Fig. 6B  — Ttr violin: vascular cells across groups
##   Fig. 6C  — Ttr violin: all hippocampal cells across groups
##   Fig. 6G  — TTR-axis gene boxplots, expressing cells only
##              (Lrp2, Apoe, Clu, Irs2, Igf1; full hippocampus dataset)
##
##   Suppl. Fig. 13A  — Ttr UMAP: astrocytes (umap.harmony, faceted by group)
##   Suppl. Fig. 13B  — Ttr UMAP: vascular cells (umap, faceted by group)
##   Suppl. Fig. 13C  — Astrocyte %Ttr burden violin (% UMIs from Ttr)
##   Suppl. Fig. 13D  — Vascular %Ttr burden violin
##   Suppl. Fig. 13E  — Astrocyte %Ttr vs sequencing depth scatter
##   Suppl. Fig. 13F  — Vascular %Ttr vs sequencing depth scatter
##   Suppl. Fig. 13G  — Astrocyte pseudobulk Ttr CPM
##   Suppl. Fig. 13H  — Vascular pseudobulk Ttr CPM
##   Suppl. Fig. 13I  — Astrocyte CPnoTtr module score violin
##   Suppl. Fig. 13J  — Vascular CPnoTtr module score violin
##
##   Suppl. Fig. 14A  — Global hippocampus UMAP with Ttr expression (faceted by group)
##   Suppl. Fig. 14B  — % Ttr-positive cells per cell type barplot
##
## Suppl. 14C–F (TTR/CD31/GFAP staining, immunoreactivity) are external.
##
## Input:
##   astrocytes/data/app_astro6m_v2.RData  (from 12_astrocyte_preprocessing.R)
##   data/vasc/app_vasc6m_v2.RData     or  vasculature/data/app_vasc6m_v2.RData
##   lognorm_filtmtx.RData             (full hippocampal object: app_filtered)
##
## Output: figures/ttr/  (pdf + png per panel)


# ── Environment ───────────────────────────────────────────────────────────────
rm(list = ls(all.names = TRUE))
gc()

set.seed(1)

options(
  max.print              = .Machine$integer.max,
  scipen                 = 0,
  stringsAsFactors       = FALSE,
  dplyr.summarise.inform = FALSE
)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(patchwork)
  library(ggrastr)
  library(Matrix)
  library(readr)
})

# ── Directories ───────────────────────────────────────────────────────────────
# Root: set to the parent directory of astrocytes/ and vasculature/
setwd("~/Downloads/scRNA/mHPC_6m_2025")
root_dir    <- getwd()
figures_dir <- file.path(root_dir, "figures", "ttr")
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

# ── Load datasets ─────────────────────────────────────────────────────────────
# Astrocytes
astro_file <- Filter(file.exists, c(
  file.path(root_dir, "astrocytes", "data", "app_astro6m_v2.RData"),
  file.path(root_dir, "data", "app_astro6m_v2.RData")
))[1]
if (is.na(astro_file)) stop("Cannot find app_astro6m_v2.RData")
load(astro_file)                               # loads app_astro6m
if ("astro_state_v2" %in% colnames(app_astro6m@meta.data)) {
  # cluster-based states (script 12) and the M/F, WT/KO coding of this script
  g <- as.character(app_astro6m$group)
  app_astro6m$sex         <- ifelse(substr(g, 1, 1) == "M", "M", "F")
  app_astro6m$genotype    <- ifelse(grepl("KO", g), "KO", "WT")
  app_astro6m$astro_state <- as.character(app_astro6m$astro_state_v2)
}
message("Loaded astrocytes: ", astro_file)

# Vasculature
vasc_file <- Filter(file.exists, c(
  file.path(root_dir, "vasculature", "data", "app_vasc6m_v2.RData"),
  file.path(root_dir, "data", "app_vasc6m_v2.RData")
))[1]
if (is.na(vasc_file)) stop("Cannot find app_vasc6m_v2.RData")
load(vasc_file)                                # loads app_vasc6m
message("Loaded vasculature: ", vasc_file)

# Full hippocampus
full_file <- Filter(file.exists, c(
  file.path(root_dir, "lognorm_filtmtx.RData"),
  file.path(root_dir, "data", "lognorm_filtmtx.RData")
))[1]
if (is.na(full_file)) stop("Cannot find lognorm_filtmtx.RData")
load(full_file)                                # loads app_filtered
message("Loaded full hippocampus: ", full_file)

# ── Factor levels ─────────────────────────────────────────────────────────────
grp_levels <- c("M_WT", "M_KO", "F_WT", "F_KO")

for (obj_name in c("app_astro6m", "app_vasc6m", "app_filtered")) {
  obj <- get(obj_name)
  DefaultAssay(obj) <- "RNA"
  obj <- tryCatch(JoinLayers(obj), error = function(e) obj)
  obj$sex      <- factor(obj$sex,      levels = c("M", "F"))
  obj$genotype <- factor(obj$genotype, levels = c("WT", "KO"))
  obj$group    <- factor(obj$group,    levels = grp_levels)
  assign(obj_name, obj)
}
rm(obj)


# ════════════════════════════════════════════════════════════════════════════
## SHARED HELPERS
# ════════════════════════════════════════════════════════════════════════════

pal_group <- c(M_WT = "#2F5597", M_KO = "#B33A3A",
               F_WT  = "#4DBBD5", F_KO  = "#D8902F")

x_labels  <- c(M_WT = "M WT", M_KO = "M KO", F_WT = "F WT", F_KO = "F KO")

# Manuscript theme — consistent with scripts 13 and 15
theme_ms <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      text             = element_text(family = "Arial", colour = "black"),
      axis.text        = element_text(colour = "black"),
      plot.title       = element_text(face = "bold", size = base_size + 1, hjust = 0.5),
      plot.subtitle    = element_text(size = base_size - 1, colour = "grey35", hjust = 0.5),
      axis.title       = element_text(size = base_size),
      legend.title     = element_text(size = base_size - 1),
      legend.text      = element_text(size = base_size - 1),
      legend.key.size  = unit(0.32, "cm"),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", size = base_size),
      plot.margin      = margin(4, 4, 4, 4)
    )
}

save_plot <- function(plot, stem, width, height, dir = figures_dir) {
  ggsave(file.path(dir, paste0(stem, ".pdf")),
         plot, device = cairo_pdf, width = width, height = height,
         units = "cm", dpi = 600)
  ggsave(file.path(dir, paste0(stem, ".png")),
         plot, width = width, height = height,
         units = "cm", dpi = 600, bg = "white")
}


# ════════════════════════════════════════════════════════════════════════════
## Fig. 6A — Ttr violin: astrocytes
## Fig. 6B — Ttr violin: vascular cells
## Fig. 6C — Ttr violin: all hippocampal cells
##
## One panel each: VlnPlot coloured by group, pt.size = 0, no legend title.
# ════════════════════════════════════════════════════════════════════════════

make_ttr_vln <- function(obj, title, base_size = 10) {
  VlnPlot(obj, features = "Ttr", group.by = "group", pt.size = 0.3) +
    scale_fill_manual(values = pal_group,
                      labels = x_labels,
                      name   = NULL) +
    theme_ms(base_size = base_size) +
    theme(legend.position = "top",
          axis.text.x = element_text(angle = 30, hjust = 1)) +
    labs(x = NULL, y = "Normalised expression",
         title = bquote(italic("Ttr") ~ .(title)))
}

message("Building Fig. 6A/B/C (Ttr violin plots)...")

fig6A <- make_ttr_vln(app_astro6m,  "expression — astrocytes")
fig6B <- make_ttr_vln(app_vasc6m,   "expression — vascular cells")
fig6C <- make_ttr_vln(app_filtered, "expression — all hippocampal cells")

save_plot(fig6A, "Fig6A_Ttr_vln_astrocytes",   10, 9)
save_plot(fig6B, "Fig6B_Ttr_vln_vasculature",  10, 9)
save_plot(fig6C, "Fig6C_Ttr_vln_hippocampus",  10, 9)

# Combined panel for reference
fig6ABC <- fig6A | fig6B | fig6C
save_plot(fig6ABC, "Fig6ABC_Ttr_vln_combined", 30, 9)

message("Fig. 6A/B/C done.")


# ════════════════════════════════════════════════════════════════════════════
## Suppl. Fig. 13 — Ttr validation panels (astrocytes and vasculature)
##
## Panel letters:
##   A  — Ttr UMAP: astrocytes (umap.harmony, faceted by group)
##   B  — Ttr UMAP: vascular cells (umap, faceted by group)
##   C  — Astrocyte %Ttr burden violin (% UMIs from Ttr per cell)
##   D  — Vascular %Ttr burden violin
##   E  — Astrocyte %Ttr vs sequencing depth scatter
##   F  — Vascular %Ttr vs sequencing depth scatter
##   G  — Astrocyte pseudobulk Ttr CPM (aggregated across state × group)
##   H  — Vascular pseudobulk Ttr CPM (aggregated across celltype × group)
##   I  — Astrocyte CPnoTtr module score violin
##   J  — Vascular CPnoTtr module score violin
##
## CPnoTtr: choroid-plexus/ependymal module score *excluding* Ttr,
##   showing that Ttr-high cells do not co-express a broader CP program.
##   CP gene panel: Aqp1, Krt8, Krt18, Otx2, Foxj1, Lrp2, Kl
# ════════════════════════════════════════════════════════════════════════════

message("Building Suppl. Fig. 13 (Ttr validation panels)...")

cp_genes_full <- c("Aqp1", "Krt8", "Krt18", "Otx2", "Foxj1", "Lrp2", "Kl")

# ── Add percent_Ttr and CPnoTtr to each object ────────────────────────────────
add_ttr_metadata <- function(obj, cp_genes = cp_genes_full) {
  DefaultAssay(obj) <- "RNA"
  ttr_counts <- GetAssayData(obj, layer = "counts")["Ttr", ]
  obj$percent_Ttr <- 100 * (ttr_counts / pmax(obj$nCount_RNA, 1))
  
  cp_use <- intersect(cp_genes, rownames(obj))
  if (length(cp_use) >= 2) {
    obj <- AddModuleScore(obj, features = list(cp_use), name = "CPnoTtr", seed = 1)
  } else {
    warning("CP gene list too small after intersection; CPnoTtr not computed")
    obj$CPnoTtr1 <- NA_real_
  }
  obj
}

app_astro6m <- add_ttr_metadata(app_astro6m)
app_vasc6m  <- add_ttr_metadata(app_vasc6m)


# ════════════════════════════════════════════════════════════════════════════
## Suppl. 13A — Astrocyte Ttr UMAP (umap.harmony, faceted by group)
## Suppl. 13B — Vascular Ttr UMAP (umap, faceted by group)
##
## Custom ggplot with shared colour axis (0 – 99th pct), rasterised points.
# ════════════════════════════════════════════════════════════════════════════

make_ttr_umap <- function(obj, reduction, title) {
  emb <- as.data.frame(Embeddings(obj, reduction))
  colnames(emb) <- c("UMAP_1", "UMAP_2")
  df <- emb %>%
    mutate(
      group = factor(obj$group, levels = grp_levels),
      Ttr   = FetchData(obj, "Ttr")[, 1]
    )
  ttr_max <- quantile(df$Ttr, 0.99, na.rm = TRUE)
  xr <- diff(range(df$UMAP_1)); yr <- diff(range(df$UMAP_2))
  
  ggplot(df, aes(UMAP_1, UMAP_2)) +
    rasterise(geom_point(colour = "grey90", size = 0.2), dpi = 600) +
    rasterise(geom_point(aes(colour = Ttr),  size = 0.2), dpi = 600) +
    facet_wrap(~ group, nrow = 1,
               labeller = labeller(group = x_labels)) +
    scale_colour_gradient(
      low    = "grey92",
      high   = "firebrick3",
      limits = c(0, ttr_max),
      oob    = scales::squish,
      name   = expression(italic("Ttr"))
    ) +
    coord_fixed(ratio = yr / xr, expand = FALSE) +
    theme_ms(base_size = 9) +
    theme(
      legend.position = "right",
      axis.text  = element_blank(),
      axis.ticks = element_blank(),
      axis.line  = element_blank()
    ) +
    labs(title = title, x = "UMAP 1", y = "UMAP 2")
}

supp13A <- make_ttr_umap(
  app_astro6m, "umap.harmony",
  expression(italic("Ttr") ~ "expression — astrocytes")
)
supp13B <- make_ttr_umap(
  app_vasc6m, "umap",
  expression(italic("Ttr") ~ "expression — vascular cells")
)

save_plot(supp13A, "SupplFig13A_Astro_Ttr_UMAP",  22, 7)
save_plot(supp13B, "SupplFig13B_Vasc_Ttr_UMAP",   22, 7)


# ════════════════════════════════════════════════════════════════════════════
## Suppl. 13C–J — validation panels (function called on each object)
# ════════════════════════════════════════════════════════════════════════════

# Returns: list(burden, depth, pb, cpnone)
build_ttr_supp_panels <- function(obj, label, celltype_col, base_size = 9) {
  
  group_col <- "group"
  
  # ── C/D: %Ttr burden violin ───────────────────────────────────────────────
  p_burden <- VlnPlot(obj, features = "percent_Ttr",
                      group.by = group_col, pt.size = 0) +
    scale_fill_manual(values = pal_group, labels = x_labels, name = NULL) +
    theme_ms(base_size = base_size) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1)) +
    labs(x = NULL, y = "% UMIs from Ttr",
         title = paste0(label, " — Ttr burden (% UMIs)"))
  
  # ── E/F: %Ttr vs sequencing depth scatter ────────────────────────────────
  md <- obj@meta.data %>%
    mutate(group = factor(group, levels = grp_levels))
  
  p_depth <- ggplot(md, aes(nCount_RNA, percent_Ttr, colour = group)) +
    rasterise(geom_point(alpha = 0.25, size = 0.5), dpi = 600) +
    scale_y_continuous(trans = "log1p") +
    scale_colour_manual(values = pal_group, labels = x_labels, name = NULL) +
    theme_ms(base_size = base_size) +
    theme(legend.position = "top") +
    labs(x = "nCount_RNA", y = "% UMIs from Ttr (log1p)",
         title = paste0(label, " — Ttr burden vs sequencing depth"))
  
  # ── G/H: pseudobulk CPM barplot ──────────────────────────────────────────
  pb_counts <- AggregateExpression(
    obj, assays = "RNA",
    group.by = c(celltype_col, group_col),
    slot = "counts"
  )$RNA
  
  if ("Ttr" %in% rownames(pb_counts)) {
    pb_cpm <- sweep(pb_counts, 2, Matrix::colSums(pb_counts), FUN = "/") * 1e6
    df_pb  <- data.frame(
      sample  = colnames(pb_cpm),
      Ttr_CPM = as.numeric(pb_cpm["Ttr", ])
    ) %>%
      mutate(sample = reorder(sample, -Ttr_CPM))
    
    p_pb <- ggplot(df_pb, aes(sample, Ttr_CPM)) +
      geom_col(fill = "#3C5488") +
      theme_ms(base_size = base_size) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1,
                                       size = base_size - 2)) +
      labs(x = NULL, y = "Ttr (CPM)",
           title = paste0(label, " — Pseudobulk Ttr CPM"))
  } else {
    p_pb <- ggplot() + theme_void() +
      labs(title = paste0(label, ": Ttr absent from pseudobulk"))
  }
  
  # ── I/J: CPnoTtr module score violin ─────────────────────────────────────
  if (!all(is.na(obj$CPnoTtr1))) {
    p_cpnone <- VlnPlot(obj, features = "CPnoTtr1",
                        group.by = group_col, pt.size = 0) +
      scale_fill_manual(values = pal_group, labels = x_labels,
                        name = NULL, guide = "none") +
      theme_ms(base_size = base_size) +
      theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
      labs(x = NULL, y = "CPnoTtr module score",
           title = paste0(label, " — CP/ependymal program (excluding Ttr)"))
  } else {
    p_cpnone <- ggplot() + theme_void() +
      labs(title = paste0(label, ": CPnoTtr not available"))
  }
  
  list(burden = p_burden, depth = p_depth, pb = p_pb, cpnone = p_cpnone)
}

# Run for both cell types
astro_panels <- build_ttr_supp_panels(app_astro6m, "Astrocytes",
                                      celltype_col = "astro_state")
vasc_panels  <- build_ttr_supp_panels(app_vasc6m,  "Vascular cells",
                                      celltype_col = "celltype")

# ── Save individual panels ────────────────────────────────────────────────────
save_plot(astro_panels$burden,  "SupplFig13C_Astro_percentTtr_violin",  10, 8)
save_plot(vasc_panels$burden,   "SupplFig13D_Vasc_percentTtr_violin",   10, 8)
save_plot(astro_panels$depth,   "SupplFig13E_Astro_TtrBurden_vs_depth", 11, 8)
save_plot(vasc_panels$depth,    "SupplFig13F_Vasc_TtrBurden_vs_depth",  11, 8)
save_plot(astro_panels$pb,      "SupplFig13G_Astro_pseudobulk_CPM",     14, 8)
save_plot(vasc_panels$pb,       "SupplFig13H_Vasc_pseudobulk_CPM",      14, 8)
save_plot(astro_panels$cpnone,  "SupplFig13I_Astro_CPnoTtr",            10, 8)
save_plot(vasc_panels$cpnone,   "SupplFig13J_Vasc_CPnoTtr",             10, 8)

# ── Assembled Suppl. Fig. 13 (5 rows × 2 cols) ───────────────────────────────
supp13 <- (supp13A               | supp13B)              /
  (astro_panels$burden   | vasc_panels$burden)   /
  (astro_panels$depth    | vasc_panels$depth)    /
  (astro_panels$pb       | vasc_panels$pb)       /
  (astro_panels$cpnone   | vasc_panels$cpnone)   +
  plot_layout(heights = c(1, 1, 1, 1, 1)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(family = "Arial", face = "bold", size = 9))
  )

save_plot(supp13, "SupplFig13_Ttr_validation_assembled", 22, 40)
message("Suppl. Fig. 13 done.")


# ════════════════════════════════════════════════════════════════════════════
## Suppl. Fig. 14A — Global hippocampus UMAP with Ttr expression
##
## Custom ggplot UMAP with shared colour axis (0 – 99th percentile),
## faceted by group. Points rasterised at 600 dpi.
## Source: app_filtered (umap.harmony embedding).
# ════════════════════════════════════════════════════════════════════════════

message("Building Suppl. Fig. 14A (global Ttr UMAP)...")

emb_all <- as.data.frame(Embeddings(app_filtered, "umap.harmony"))
colnames(emb_all) <- c("UMAP_1", "UMAP_2")

df_umap <- emb_all %>%
  mutate(
    group = factor(app_filtered$group, levels = grp_levels),
    Ttr   = FetchData(app_filtered, "Ttr")[, 1]
  )

ttr_max <- quantile(df_umap$Ttr, 0.99, na.rm = TRUE)
xr      <- diff(range(df_umap$UMAP_1))
yr      <- diff(range(df_umap$UMAP_2))

suppFig14A <- ggplot(df_umap, aes(UMAP_1, UMAP_2)) +
  rasterise(geom_point(colour = "grey90", size = 0.2), dpi = 600) +
  rasterise(geom_point(aes(colour = Ttr),  size = 0.2), dpi = 600) +
  facet_wrap(~ group, nrow = 1,
             labeller = labeller(group = x_labels)) +
  scale_colour_gradient(
    low   = "grey92",
    high  = "firebrick3",
    limits = c(0, ttr_max),
    oob   = scales::squish,
    name  = expression(italic("Ttr"))
  ) +
  coord_fixed(ratio = yr / xr, expand = FALSE) +
  theme_ms(base_size = 9) +
  theme(
    legend.position = "right",
    axis.text       = element_blank(),
    axis.ticks      = element_blank(),
    axis.line       = element_blank()
  ) +
  labs(
    title = expression(italic("Ttr") ~ "expression across hippocampal cell types"),
    x = "UMAP 1", y = "UMAP 2"
  )

save_plot(suppFig14A, "SupplFig14A_Ttr_UMAP_all_cells", 22, 8)
message("Suppl. Fig. 14A done.")


# ════════════════════════════════════════════════════════════════════════════
## Suppl. Fig. 14B — % Ttr-positive cells per cell type, faceted by group
##
## Horizontal barplot: one panel per group (M_WT, M_KO, F_WT, F_KO).
## Each bar coloured by cell type using my_colors2 — same palette as UMAP.
## Cell types ordered by pooled % Ttr+ for consistent y-axis across facets.
# ════════════════════════════════════════════════════════════════════════════

message("Building Suppl. Fig. 14B (% Ttr+ per cell type per group)...")

# Cell-type colour palette (same as the atlas UMAP)
my_colors2 <- c(
  "Astro"  = "#e7298a",
  "Endo"   = "#7570b3",
  "Ependy" = "#1f78b4",
  "ExN"    = "#1b9e77",
  "Fibro"  = "#666666",
  "InN"    = "#66c2a5",
  "Micro"  = "#d95f02",
  "Mural"  = "#e6ab02",
  "Oligo"  = "#66a61e",
  "OPC"    = "#a6761d"
)

# % Ttr+ per cell type per group
df14b <- FetchData(app_filtered,
                   vars = c("Ttr", "cell_type_short", "group"))

pct_group <- aggregate(I(Ttr > 0) ~ cell_type_short + group,
                       data = df14b, mean)
names(pct_group)[3] <- "pct_pos"
pct_group$pct_pos   <- pct_group$pct_pos * 100
pct_group$group     <- factor(pct_group$group, levels = grp_levels)

# Fix y-axis order by pooled % Ttr+ — consistent across all four facets
ct_order_14b <- aggregate(pct_pos ~ cell_type_short, pct_group, mean)
ct_order_14b <- ct_order_14b[order(ct_order_14b$pct_pos), "cell_type_short"]
pct_group$cell_type_short <- factor(pct_group$cell_type_short,
                                    levels = ct_order_14b)

group_labels <- c(M_WT = "M AppNL-G-F",     M_KO = "M AppNL-G-F/Esr2KO",
                  F_WT = "F AppNL-G-F",     F_KO = "F AppNL-G-F/Esr2KO")

suppFig14B <- ggplot(pct_group,
                     aes(x = cell_type_short, y = pct_pos,
                         fill = cell_type_short)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = my_colors2, guide = "none") +
  coord_flip() +
  facet_wrap(~ group, nrow = 2,
             labeller = labeller(group = group_labels)) +
  theme_ms(base_size = 9) +
  theme(
    strip.text    = element_text(size = 8, face = "bold"),
    panel.spacing = unit(0.5, "cm")
  ) +
  labs(x = NULL, y = "% Ttr-positive cells",
       title = expression("Fraction of " * italic("Ttr") *
                            "-positive cells per hippocampal cell type"))

save_plot(suppFig14B, "SupplFig14B_TtrPos_per_celltype_by_group", 24, 20)

# Save table
write_csv(pct_group, file.path(figures_dir, "SupplFig14B_TtrPos_per_celltype.csv"))
message("Suppl. Fig. 14B done.")

# ── Summary ───────────────────────────────────────────────────────────────────
message("\nDone. All outputs written to: ", normalizePath(figures_dir))
message("  Fig. 6A:       Fig6A_Ttr_vln_astrocytes.pdf")
message("  Fig. 6B:       Fig6B_Ttr_vln_vasculature.pdf")
message("  Fig. 6C:       Fig6C_Ttr_vln_hippocampus.pdf")
message("  Fig. 6G:       Fig6G_TTR_axis_boxplots.pdf")
message("  Suppl. 13:     SupplFig13_Ttr_validation_assembled.pdf")
message("  Suppl. 14A:    SupplFig14A_Ttr_UMAP_all_cells.pdf")
message("  Suppl. 14B:    SupplFig14B_TtrPos_per_celltype.pdf")





# ════════════════════════════════════════════════════════════════════════════
## Fig. 6G — TTR-axis genes (Lrp2, Apoe, Clu, Irs2, Igf1), expressing cells only
##
## Boxplot + jittered cells, expressing cells only (expr > 0), all hippocampal
## cells (RNA "data" layer). Descriptive: each group is one pooled library.
## Ttr is shown as violins in Fig. 6A-C.
# ════════════════════════════════════════════════════════════════════════════

message("Building Fig. 6G...")

have_ggh4x <- requireNamespace("ggh4x", quietly = TRUE)
if (!have_ggh4x)
  message("  ggh4x not installed; using simple 'M WT / M KO / ...' x labels.")

genesG <- c("Lrp2", "Apoe", "Clu", "Irs2", "Igf1")

# group colours for panel G
pal_G <- c(M_WT = "#83c7bd",   # M AppNL-G-F        (light teal)
            M_KO = "#2e6173",   # M AppNL-G-F/Esr2KO (dark teal)
            F_WT = "#d78c49",   # F AppNL-G-F        (orange)
            F_KO = "#89351f")   # F AppNL-G-F/Esr2KO (dark red)

df_G <- FetchData(app_filtered, vars = c(genesG, "group")) %>%
  pivot_longer(all_of(genesG), names_to = "gene", values_to = "expr") %>%
  filter(expr > 0) %>%                                   # exp > 0 only
  mutate(gene  = factor(gene,  levels = genesG),
         group = factor(group, levels = grp_levels))

fig6G <- ggplot(df_G, aes(group, expr, fill = group)) +
  rasterise(geom_jitter(width = 0.13, size = 0.28, alpha = 0.22,
                        colour = "grey30"), dpi = 600) +
  geom_boxplot(outlier.shape = NA, width = 0.60, linewidth = 0.3,
               colour = "grey20", alpha = 0.95) +
  facet_wrap(~ gene, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = pal_G, guide = "none") +
  labs(x = NULL, y = "Normalized expression (exp > 0 only)") +
  theme_ms(base_size = 9) +
  theme(strip.text = element_text(face = "italic", size = 11),
        panel.spacing = unit(2, "pt"))

if (have_ggh4x) {
  # Male/Female bracketed over WT/KO
  fig6G <- fig6G +
    scale_x_discrete(
      labels = c(M_WT = "Male WT", M_KO = "Male KO",
                 F_WT = "Female WT", F_KO = "Female KO"),
      guide  = ggh4x::guide_axis_nested(delim = " ")
    ) +
    theme(ggh4x.axis.nestline = element_line(linewidth = 0.4),
          axis.text.x = element_text(size = 8))
} else {
  fig6G <- fig6G +
    scale_x_discrete(labels = c(M_WT = "M WT", M_KO = "M KO",
                                F_WT = "F WT", F_KO = "F KO")) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8))
}

save_plot(fig6G, "Fig6G_TTR_axis_boxplots", 8, 22)
message("Fig. 6G done.")
