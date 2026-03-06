############################################################
## 07 - Main and supplementary figures
##
## Inputs:
##  - data/lognorm_filtmtx.RData
##  - data/app_merged_filt.RDS
##  - data/filt_seu_dblt_filt_mtx.RDS
##  - object doublets_summary_consensus must exist or be loaded/recreated
##
## Outputs:
##  - figures/Fig3B_UMAP_annotation.pdf
##  - figures/Fig3C_FeaturePlots.pdf
##  - figures/Fig3D_DotPlot.pdf
##  - figures/Fig3E_CelltypeComposition2.pdf
##  - figures/SupplFig5A_QC_before_filtering.pdf
##  - figures/SupplFig5B_QC_after_filtering.pdf
##  - figures/SupplFig5C_consensus_doublets.pdf
##  - figures/SupplFig5D_UMAP_before_integration.pdf
##  - figures/SupplFig5E_Harmony_group.pdf
##  - figures/SupplFig5F_Harmony_split.pdf
##  - figures/SupplFig6A_SingleR_UMAP.pdf
##  - figures/SupplFig6B_Heatmap2.pdf
##  - figures/SupplFig6B_Heatmap.tiff
############################################################

# 0) Housekeeping ==========================================
rm(list = ls(all.names = TRUE))
gc()
options(max.print = .Machine$integer.max, scipen = 999, stringsAsFactors = FALSE)
set.seed(1)

# 1) Paths ==================================================
setwd("~/Downloads/scRNA/mHPC_6m_2025")
working_dir <- getwd()

figures_dir <- file.path(working_dir, "figures")
data_dir    <- file.path(working_dir, "data")

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(data_dir,    showWarnings = FALSE, recursive = TRUE)

# 2) Libraries =============================================
library(tidyverse)
library(Seurat)
library(patchwork)
library(ggrastr)
library(viridis)



# 3) Colors and theme ======================================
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

theme_pub <- function() {
  theme_bw(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 16, face = "bold"),
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 12),
      strip.text = element_text(size = 14, face = "bold"),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
    )
}


raster_DimPlot <- function(p, dpi = 300) {
  p$layers[[1]] <- rasterise(p$layers[[1]], dpi = dpi)
  p
}


# 4) Load processed object =================================
load(file.path(data_dir, "lognorm_filtmtx.RData"))

celltype_order <- c(
  "Astro", "Endo", "Ependy", "ExN", "Fibro",
  "InN", "Micro", "Mural", "Oligo", "OPC"
)

app_filtered$cell_type_short <- factor(
  app_filtered$cell_type_short,
  levels = celltype_order
)

Idents(app_filtered) <- app_filtered$cell_type_short

# 5) Fig. 3B - Annotated UMAP ==============================
umap_plot <- rasterise(
  DimPlot(
    app_filtered,
    reduction = "umap.harmony",
    group.by = "cell_type_short",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.3,
    alpha = 0.85
  ),
  dpi = 600
) +
  scale_color_manual(values = my_colors2) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(title = "Cell type annotation")

ggsave(
  file.path(figures_dir, "Fig3B_UMAP_annotation.pdf"),
  plot = umap_plot,
  device = cairo_pdf,
  width = 12,
  height = 14,
  units = "cm",
  dpi = 600
)

# 6) Fig. 3C - Feature plots ===============================
top_genes <- tibble(
  cluster = celltype_order,
  gene = c(
    "Gfap", "Flt1", "Otx2", "Camk2a", "Apod",
    "Gad1", "C1qa", "Rgs5", "Mbp", "Pdgfra"
  )
)

feature_plots <- lapply(seq_len(nrow(top_genes)), function(i) {
  FeaturePlot(
    app_filtered,
    features = top_genes$gene[i],
    reduction = "umap.harmony",
    cols = c("grey90", my_colors2[[top_genes$cluster[i]]]),
    pt.size = 0.4
  ) +
    labs(
      title = bquote(.(top_genes$cluster[i]) ~ "-" ~ italic(.(top_genes$gene[i])))
    ) +
    theme_void(base_size = 10) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
      legend.position = "none"
    )
})

pC <- wrap_plots(feature_plots, ncol = 5) +
  plot_annotation(
    title = "Top expressed genes for each cell type",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 16,
        margin = margin(b = 6)
      )
    )
  )

ggsave(
  file.path(figures_dir, "Fig3C_FeaturePlots.pdf"),
  plot = pC,
  device = cairo_pdf,
  width = 30,
  height = 20,
  units = "cm",
  dpi = 600
)

# 7) Fig. 3D - Dot plot ====================================
markers.to.plot <- c(
  "Aqp4","Gfap","Slc1a2",
  "Pecam1","Cldn5","Cdh5",
  "Foxj1","Dynlrb2","Pifo",
  "Slc17a7","Camk2a","Grin1",
  "Col1a1","Dcn","Lum",
  "Gad1","Gad2","Slc32a1",
  "P2ry12","Cx3cr1","Csf1r",
  "Acta2","Pdgfrb","Rgs5",
  "Mbp","Plp1","Mog",
  "Cspg4","Pdgfra","Olig2"
)

dotplot <- DotPlot(
  app_filtered,
  features = markers.to.plot,
  split.by = "group",
  dot.scale = 6,
  cols = c("blue", "green", "orange", "red")
) +
  RotatedAxis() +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  ) +
  labs(
    x = "Markers",
    y = "Cell types",
    title = "Known marker validation across groups"
  )

ggsave(
  file.path(figures_dir, "Fig3D_DotPlot.pdf"),
  plot = dotplot,
  device = cairo_pdf,
  width = 30,
  height = 20,
  units = "cm",
  dpi = 300
)

# 8) Fig. 3E - Cell type composition =======================
group_order <- c("M_WT", "M_KO", "F_WT", "F_KO")

app_df <- data.frame(
  cell_type = app_filtered$cell_type_short,
  group = app_filtered$group
) %>%
  dplyr::group_by(group, cell_type) %>%
  dplyr::summarise(N = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(group) %>%
  dplyr::mutate(Percent = N / sum(N) * 100) %>%
  dplyr::ungroup()

app_df$group <- factor(app_df$group, levels = group_order)
app_df$cell_type <- factor(app_df$cell_type, levels = names(my_colors2))

plots <- split(app_df[order(app_df$group, app_df$cell_type), ], app_df$group)

plots <- lapply(plots, function(df) {
  
  legend_labels <- paste0(round(df$Percent, 1), "% - ", as.character(df$cell_type))
  names(legend_labels) <- as.character(df$cell_type)
  
  ggplot(df, aes(x = 2, y = Percent, fill = cell_type)) +
    geom_bar(stat = "identity", width = 1, color = "white") +
    coord_polar(theta = "y") +
    xlim(0.5, 2.5) +
    scale_fill_manual(
      values = my_colors2,
      breaks = as.character(df$cell_type),
      labels = legend_labels[as.character(df$cell_type)],
      name = "Cell type",
      drop = FALSE
    ) +
    labs(title = paste("Group:", unique(df$group))) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
      legend.title = element_text(face = "bold", size = 11),
      legend.text = element_text(size = 9),
      legend.position = "right"
    )
})

pE <- patchwork::wrap_plots(plots, nrow = 2) +
  patchwork::plot_annotation(title = "Cell type composition per group")

ggsave(
  file.path(figures_dir, "Fig3E_CelltypeComposition2.pdf"),
  plot = pE,
  device = cairo_pdf,
  width = 30,
  height = 20,
  units = "cm",
  dpi = 300
)


# Supplemental figures
# 9) Suppl. Fig. 5A - QC before filtering ==================
app_merged <- readRDS(file.path(data_dir, "app_merged_filt.RDS"))

df <- app_merged@meta.data
Idents(app_merged) <- "group"
df$Identity <- Idents(app_merged)

p5A <- ggplot(df, aes(x = nCount_RNA, y = nFeature_RNA, color = percent.mt)) +
  rasterise(
    geom_point(size = 0.5, alpha = 0.6),
    dpi = 300
  ) +
  scale_color_viridis_c(limits = c(0, 20), oob = scales::squish) +
  facet_wrap(~Identity, scales = "free") +
  labs(
    title = "QC scatter per group before filtering",
    x = "Total UMIs (nCount_RNA)",
    y = "Detected genes (nFeature_RNA)",
    color = "% Mito"
  ) +
  theme_pub()

ggsave(
  file.path(figures_dir, "SupplFig5A_QC_before_filtering.pdf"),
  plot = p5A,
  width = 10,
  height = 8,
  units = "in",
  dpi = 300,
  device = cairo_pdf
)

# 10) Suppl. Fig. 5B - QC after filtering ==================
app_filtered <- readRDS(file.path(data_dir, "filt_seu_dblt_filt_mtx.RDS"))

df <- app_filtered@meta.data
Idents(app_filtered) <- "group"
df$Identity <- Idents(app_filtered)

p5B <- ggplot(df, aes(x = nCount_RNA, y = nFeature_RNA, color = percent.mt)) +
  rasterise(
    geom_point(size = 0.5, alpha = 0.6),
    dpi = 300
  ) +
  scale_color_viridis_c(limits = c(0, 20), oob = scales::squish) +
  facet_wrap(~Identity, scales = "free") +
  labs(
    title = "QC scatter per group after filtering",
    x = "Total UMIs (nCount_RNA)",
    y = "Detected genes (nFeature_RNA)",
    color = "% Mito"
  ) +
  theme_pub()

ggsave(
  file.path(figures_dir, "SupplFig5B_QC_after_filtering.pdf"),
  plot = p5B,
  width = 10,
  height = 8,
  units = "in",
  dpi = 300,
  device = cairo_pdf
)


# 11) Suppl. Fig. 5C - Consensus doublets ==================
doublets_summary_consensus <- read.delim(
  file.path(data_dir, "filt_doublet_consensus_summary.txt"),
  header = TRUE
)

p5C <- ggplot(
  doublets_summary_consensus,
  aes(x = group, y = percent, fill = doublet_consensus)
) +
  geom_col(color = "black", width = 0.75) +
  geom_text(
    aes(label = paste0(percent, "%")),
    position = position_stack(vjust = 0.5),
    size = 4,
    color = "white"
  ) +
  scale_fill_manual(values = c(
    "singlet" = "#4daf4a",
    "doublet" = "#e41a1c",
    "DFsinglet_SCDBLdoublet" = "#377eb8",
    "DFdoublet_SCDBLsinglet" = "#984ea3"
  )) +
  labs(
    title = "Consensus doublet detection",
    y = "Percentage of cells",
    x = "Group",
    fill = "Consensus call"
  ) +
  theme_pub()

ggsave(
  file.path(figures_dir, "SupplFig5C_consensus_doublets.pdf"),
  plot = p5C,
  width = 10,
  height = 8,
  units = "in",
  dpi = 300,
  device = cairo_pdf
)

# 12) Suppl. Fig. 5D-F - UMAP integration ==================
library(ggrastr)
library(patchwork)

raster_DimPlot <- function(p, dpi = 300) {
  p$layers[[1]] <- rasterise(p$layers[[1]], dpi = dpi)
  p
}

load(file.path(data_dir, "lognorm_filtmtx.RData"))

## Supplemental Fig. 5D 
Idents(app_filtered) <- "seurat_clusters"

p_clusters <- DimPlot(
  app_filtered,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE
) + ggtitle("Clusters")

p_group <- DimPlot(
  app_filtered,
  reduction = "umap",
  group.by = "group"
) + ggtitle("Group")

p_sex <- DimPlot(
  app_filtered,
  reduction = "umap",
  group.by = "sex"
) + ggtitle("Sex")

p_genotype <- DimPlot(
  app_filtered,
  reduction = "umap",
  group.by = "genotype"
) + ggtitle("Genotype")

# rasterize point layers
p_clusters <- raster_DimPlot(p_clusters)
p_group    <- raster_DimPlot(p_group)
p_sex      <- raster_DimPlot(p_sex)
p_genotype <- raster_DimPlot(p_genotype)

# Combine into 2x2 layout with explicit spacing
p5D <- (p_clusters | p_group) / (p_sex | p_genotype) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title = "UMAP before integration",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 18,
        margin = margin(b = 12)
      )
    )
  )

# Save — larger canvas for 4 panels
ggsave(
  file.path(figures_dir, "SupplFig5D_UMAP_before_integration.pdf"),
  plot = p5D,
  width = 36,     # increased width
  height = 36,    # increased height
  units = "cm",
  dpi = 300,
  device = cairo_pdf
)


## Supplemental Fig. 5E

p_harmony_group <- DimPlot(
  app_filtered,
  reduction = "umap.harmony",
  group.by = "group",
  label = FALSE
) + ggtitle("Harmony integration: group")

p_harmony_group <- raster_DimPlot(p_harmony_group)

ggsave(
  file.path(figures_dir, "SupplFig5E_Harmony_group.pdf"),
  plot = p_harmony_group,
  width = 25,
  height = 12,
  units = "cm",
  dpi = 300,
  device = cairo_pdf
)


## Supplemental Fig. 5F
Idents(app_filtered) <- "seurat_clusters"
p_harmony_split <- DimPlot(
  app_filtered,
  reduction = "umap.harmony",
  split.by = "group",
  label = FALSE
) + ggtitle("Harmony integration: split by group")

# rasterize points

p_harmony_split <- rasterise(p_harmony_split, dpi = 300)

ggsave(
  file.path(figures_dir, "SupplFig5F_Harmony_split.pdf"),
  plot = p_harmony_split,
  width = 25,
  height = 12,
  units = "cm",
  dpi = 300,
  device = cairo_pdf
)



# 13) Suppl. Fig. 6A - SingleR UMAP ========================

p6A <- DimPlot(
  app_filtered,
  reduction = "umap.harmony",
  group.by = "singleR.labels",
  label = FALSE,
  pt.size = 0.8
) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(title = "Cell type labels using SingleR")


# rasterize 
p6A$layers[[1]] <- rasterise(
  p6A$layers[[1]],
  dpi = 300
)


ggsave(
  file.path(figures_dir, "SupplFig6A_SingleR_UMAP.pdf"),
  plot = p6A,
  width = 30,
  height = 20,
  units = "cm",
  dpi = 300,
  device = cairo_pdf
)


# 14) Suppl. Fig. 6B - Heatmap =============================
# Heatmap of known markers after decideing labels=========
library(Seurat)
library(dplyr)
library(ggplot2)

Idents(app_filtered) <- "cell_type_short"

DefaultAssay(app_filtered) <- "RNA"

cluster_markers <- FindAllMarkers(
  app_filtered,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

top10 <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

# IMPORTANT: intersect against RNA features, not rownames(object) generically
gene_panel <- intersect(top10$gene, rownames(app_filtered[["RNA"]]))

# 2) Create a separate object for heatmap to avoid overwriting scale.data in the main object
obj_hm <- subset(app_filtered, downsample = 100)
DefaultAssay(obj_hm) <- "RNA"

# Scale ONLY the genes you will plot
obj_hm <- ScaleData(obj_hm, features = gene_panel, verbose = FALSE)

# 3) Plot
p6B <- DoHeatmap(
  obj_hm,
  features = gene_panel,
  assay = "RNA"
) +
  scale_fill_viridis_c(option = "magma") +   # message about replacing scale is expected
  labs(title = "Top marker genes per cell type") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    legend.position = "right"
  )

p6B

# raster
library(ggrastr)

# p6B_raster <- rasterise(p6B,dpi = 300)


ggsave(
  file.path(figures_dir, "SupplFig6B_Heatmap2.pdf"),
  plot = p6B,
  device = cairo_pdf,
  width = 44,
  height = 44,
  units = "in",
  dpi = 300
)

# tiff format
ggsave(
  file.path(figures_dir, "SupplFig6B_Heatmap.tiff"),
  plot = p6B,
  device = "tiff",
  width = 44,
  height = 48,
  units = "in",
  dpi = 300,
  compression = "lzw"
)







