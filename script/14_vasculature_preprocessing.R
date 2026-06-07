## Vasculature subset — preprocessing and cell-type annotation
## This script takes the vascular subset produced by
## 06_subset_cell_types.R (app_vasc6m.RData) and generates
## the analysis-ready object (app_vasc6m_v2.RData) used by
## 15_vasculature_DEGs_and_figures.R.
##
## Steps
##   1.  QC safeguard check
##   2.  Additional mt% filtering (≤15%)
##   3.  Normalisation, variable features, scaling (regress % mt)
##   4.  PCA with automatic PC selection
##   5.  Initial clustering + UMAP → save v1 (checkpoint)
##   6.  FindAllMarkers → identify and remove contaminants
##       (cluster 1 = neurons, cluster 7 = immune/macrophages)
##   7.  Re-process clean cells: variable features, scaling, PCA,
##       FindNeighbors, FindClusters (res 0.6), UMAP
##       NOTE: no Harmony integration for vasculature — PCA-based
##       embedding used directly (batch effects minimal after QC)
##   8.  Cell-type annotation by manual cluster relabelling
##       (EC1, PC, EC2, EC3, FLC, EC4, VSMC)
##   9.  Verification DE:
##       (a) FindAllMarkers per annotated cell type → Table S1
##  10.  Save app_vasc6m_v2.RData
##
## Input:  app_vasc6m.RData   (from 06_subset_cell_types.R)
## Output: app_vasc6m_v2.RData
##         tables/cluster_markers_initial.csv
##         tables/celltype_markers.csv
##   Suppl. Fig. 10A — QC metrics before filtering
##   Suppl. Fig. 10B — QC metrics before filtering
##   Suppl. Fig. 10C — Contaminant marker FeaturePlots
##   Suppl. Fig. 10D — Identity marker FeaturePlots (post-cleaning)

## Canonical markers used for annotation:
##   EC:   Pecam1, Cldn5
##   PC:   Pdgfrb, Rgs5
##   VSMC: Acta2, Myh11
##   FLC:  Pdgfra, Col1a1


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

# Directories
setwd("~/Downloads/scRNA/mHPC_6m_2025/vasculature")
figures_dir <- "figures"
data_dir <- "data"

# libraries 
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(readr)
  library(ggrastr)   
})


# Save helper (pdf + png) — used for Suppl. Fig. 10A–D
save_plot <- function(plot, stem, width, height, dir = figures_dir) {
  ggsave(file.path(dir, paste0(stem, ".pdf")),
         plot, device = cairo_pdf, width = width, height = height,
         units = "cm", dpi = 600)
  ggsave(file.path(dir, paste0(stem, ".png")),
         plot, width = width, height = height, units = "cm",
         dpi = 600, bg = "white")
}

# Load vasculature subset (already QC-filtered upstream) =======
load(file.path(data_dir, "app_vasc6m.RData"))

# QC check and reclustering ==========
# QC filtering was performed on the full dataset prior to vasculature subsetting.
stopifnot(
  all(app_vasc6m$nFeature_RNA > 0),
  all(app_vasc6m$nCount_RNA > 0)
)
message("Cell counts per group (before mt% filter):")
print(table(app_vasc6m$group))
# M_WT M_KO F_WT F_KO 
# 291  444  362  477 

## 1. QC diagnostics =========
qc_feats <- c(
  "nFeature_RNA", "nCount_RNA",
  "percent.mt", "percent.rp",
  "percent.hb", "percent.plat"
)


## Suppl. Fig. 10A — QC metrics before mt% filtering ========
supp10A <- VlnPlot(app_vasc6m,
                   features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                   group.by = "group", pt.size = 0.3, ncol = 3) +
  plot_annotation(title = "Vasculature — QC metrics(Before filtering",
                  theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))

save_plot(supp10A, "SupplFig10A_QC_metrics_before", 24, 18)

# Additional mitochondrial gene filtering  
## Vascular cells from KO groups show higher mt% than
## astrocytes; threshold set at 15% 
## "filtered to retain those with ≤15% mitochondrial
## gene expression").

app_vasc6m <- subset(app_vasc6m, subset = percent.mt < 15)

message("Cell counts per group (after mt% filter):")
print(table(app_vasc6m$group))
# M_WT M_KO F_WT F_KO 
# 240  359  337  412


## Suppl. Fig. 10B — QC metrics after mt% filtering ========
supp10B <- VlnPlot(app_vasc6m,
                   features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                   group.by = "group", pt.size = 0.3, ncol = 3) +
  plot_annotation(title = "Vasculature — QC metrics(After filtering)",
                  theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))

save_plot(supp10B, "SupplFig10B_QC_metrics_after", 24, 18)


## 2. Normalization  ===========
app_vasc6m[["RNA"]] <- split(app_vasc6m[["RNA"]], f = app_vasc6m$group)

app_vasc6m <- NormalizeData(app_vasc6m,
                            normalization.method = "LogNormalize",
                            scale.factor = 10000)


## 2. High variable features  ===========
app_vasc6m <- FindVariableFeatures(app_vasc6m)


# Identifying the 10 most highly variable genes 
top10_var <- head(VariableFeatures(app_vasc6m), 10)
top10_var

## 5. Scaling (regress mitochondrial %) + PCA  ======================
app_vasc6m <- ScaleData(app_vasc6m,
                        features        = VariableFeatures(app_vasc6m),
                        vars.to.regress = "percent.mt",
                        verbose         = FALSE)

## 6. PCA & PC selection  =============
# Automatic determination of pcs
# bring the data to the first few principal components
app_vasc6m <- RunPCA(app_vasc6m, verbose = FALSE)

# Determine percent of variation associated with each PC
pct <- app_vasc6m[["pca"]]@stdev / sum(app_vasc6m[["pca"]]@stdev) * 100
# Calculate cumulative percents for each PC
cumu <- cumsum(pct)
# Determine which PC exhibits cumulative percent greater than 90% and % variation associated with the PC as less than 5
co1 <- which(cumu > 90 & pct < 5)[1]
co1
#The first metric returns PC41 as the PC matching these requirements. 
#Lets check the second metric, which identifies the PC where the percent change in variation between consecutive PCs is less than 0.1%:
# Determine the difference between variation of PC and subsequent PC
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
# last point where change of % of variation is more than 0.1%.
co2
# Minimum of the two calculations
pcs <- min(co1, co2)

pcs_use <- 1:pcs
message("Using PCs: ", max(pcs_use))


## 7. Initial clustering =================
app_vasc6m <- FindNeighbors(app_vasc6m, dims = pcs_use)
app_vasc6m <- FindClusters(app_vasc6m, resolution = 0.6)  # intentionally high

### Run non linear dimensional reduction (UMAP/tSNE) =======
# pcs no is 9
app_vasc6m <- RunUMAP(app_vasc6m, dims = pcs_use)
DimPlot(app_vasc6m, reduction = "umap", label = TRUE, split.by = "group")

save(app_vasc6m, file= file.path(data_dir, "app_vasc6m_v1.RData"))
message("Checkpoint saved: app_vasc6m_v1.RData")

## 8. Inspect cluster markers and remove contaminants =======
app_vasc6m <- JoinLayers(app_vasc6m)
Idents(app_vasc6m) <- "seurat_clusters"

cluster_markers_initial <- FindAllMarkers(
  app_vasc6m,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write_csv(
  cluster_markers_initial %>% arrange(cluster, desc(avg_log2FC)),
  file.path(data_dir, "cluster_markers_initial.csv")
)

cluster_markers_initial %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 10) %>%
  print(n = 80)

# Contaminant clusters confirmed by marker expression:
#   Cluster 1 — Neurons           (Syp, Syn1, Gabrb1, Slc12a5)
#   Cluster 7 — Immune/macrophage  (Cd68, Lyz2, Aif1, Ccl6)
#
# Vascular identity confirmed in remaining clusters
#   EC:   Pecam1, Cldn5, Ptprb
#   PC:   Pdgfrb, Rgs5, Kcnj8, Abcc9
#   VSMC: Acta2, Myh11, Tagln
#   FLC:  Col1a1, Lama1, Dcn

contaminant_clusters <- c(1, 7)
# cluster 1 === Neuron
FeaturePlot(app_vasc6m, features = c("Syp", "Syn1","Gabrb1","Slc12a5"),
            reduction = "umap", label = T,
            ncol = 3
)

# cluster 7=== immune / macrophage contamination
FeaturePlot(app_vasc6m, features = c("Cd68","Lyz2","Aif1","Ccl6"),
            reduction = "umap",
            ncol = 3, split.by = "group"
)

message("Removing clusters: ", paste(contaminant_clusters, collapse = ", "))
DimPlot(app_vasc6m, reduction = "umap", split.by = "group")

## Suppl. Fig. 10C — Contaminant marker FeaturePlots =======
contam_markers <-c(
  # Neuronal
  "Gabrb1","Slc12a5",
  # immune
  "Cd68","Lyz2",
  #CP
  "Klk8", "Foxj1"
)

supp10C <- rasterise(
  FeaturePlot(app_vasc6m, features = contam_markers,
              reduction = "umap", ncol = 3, pt.size = 0.3),
  dpi = 600
  ) +
  plot_annotation(title = "Identification of contaminating cell populations",
                  theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))


save_plot(supp10C, "SupplFig10C_ContaminantMarkers", 28, 20)


# subset clean data 
app_vasc6m <- subset(app_vasc6m,
                     subset = !seurat_clusters %in% contaminant_clusters)

## 9. Re-process clean cells =======
## NOTE: Harmony integration was assessed but not applied
## for vasculature — batch effects between groups were
## minimal after QC filtering, and PCA-based clustering
## preserved biologically meaningful EC heterogeneity
## (including EC2/EC4 as genotype-restricted subclusters).

app_vasc6m[["RNA"]] <- split(app_vasc6m[["RNA"]], f = app_vasc6m$group)

app_vasc6m <- FindVariableFeatures(app_vasc6m,
                                   selection.method = "vst",
                                   nfeatures = 2000)

app_vasc6m <- ScaleData(app_vasc6m,
                        features        = VariableFeatures(app_vasc6m),
                        vars.to.regress = "percent.mt",
                        verbose         = FALSE)

app_vasc6m <- RunPCA(app_vasc6m, verbose = FALSE)
app_vasc6m <- FindNeighbors(app_vasc6m, dims = pcs_use)
app_vasc6m <- FindClusters(app_vasc6m, resolution = 0.6)  # intentionally high

### Run non linear dimensional reduction (UMAP/tSNE) =======
# pcs no is 9
app_vasc6m <- RunUMAP(app_vasc6m, dims = pcs_use) 
DimPlot(app_vasc6m, reduction = "umap", label = TRUE)
DimPlot(app_vasc6m, reduction = "umap", label = TRUE, split.by = "group")

app_vasc6m <- JoinLayers(app_vasc6m)  

# Integration  ...... NO need for integration 

## Suppl. Fig. 10D — Vascular Identity using known markers =======
vasc_markers <-c("Pecam1", "Cldn5",
                   "Pdgfrb", "Rgs5",
                   "Pdgfra", "Col1a1",
                   "Acta2", "Myh11")

supp10D <- rasterise(
  FeaturePlot(app_vasc6m, features = vasc_markers,
              reduction = "umap", ncol = 4, pt.size = 0.3),
  dpi = 600
) +
  plot_annotation(title = "Vascular identity using known markers after cleaning",
                  theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))


save_plot(supp10D, "SupplFig10D_VascularMarkers", 28, 20)


## 10. Cell-type annotation =========
cluster_markers <- FindAllMarkers(app_vasc6m, 
                                  only.pos = TRUE, 
                                  min.pct = 0.25, 
                                  logfc.threshold = 0.25)

table(cluster_markers$cluster)

cluster_markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC) %>% print(n = 80)

# markers of cluster 2 are stress related 
# Immediate early genes (Jun, Fos), Heat-shock proteins (Hspa1a, Hspa1b, Hspb1),
#Stress/adaptive genes (Ccn1, Tmsb10) ...... a reactive / adaptive transcriptional state

cluster_markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)  %>% 
  print(n = 40)-> top10

top10_genes <- top10$gene

# Plot heatmap
DoHeatmap(object = app_vasc6m, features = top10_genes, size = 3) +
  theme(axis.text.y = element_text(size = 6))

## Manual assignment based on cluster marker expression
## and canonical vascular identity genes 
## Cluster identity confirmed by:
##   Cluster 0 → EC1   (Pecam1+, Cldn5+, arterial signature)
##   Cluster 1 → PC    (Pdgfrb+, Rgs5+, Abcc9+)
##   Cluster 2 → EC2   (stress/adaptive markers: Hspa1a, Jun, Ccn1;
##                       present predominantly in WT groups)
##   Cluster 3 → EC3   (venous EC: Pecam1+, lower Cldn5)
##   Cluster 4 → FLC   (Col1a1+, Lama1+, Dcn+)
##   Cluster 5 → EC4   (tip/angiogenic EC signature;
##                       present predominantly in WT groups)
##   Cluster 6 → VSMC  (Acta2+, Myh11+, Tagln+)
##
## EC2 and EC4 are enriched in AppNL-G-F WT animals and
## largely absent in Esr2KO — their biology is assessed
## by DE against the remaining EC subclusters within
## WT samples 

# Relabel clusters 
Idents(app_vasc6m) <- "seurat_clusters"

labels <- c(
  "EC1",        # cluster 0
  "PC",         # cluster 1
  "EC2",        # cluster 2
  "EC3",        # cluster 3
  "FLC",        # cluster 4
  "EC4",        # cluster 5
  "VSMC"        # cluster 6
)

names(labels) <- levels(app_vasc6m)

app_vasc6m <- RenameIdents(app_vasc6m,labels)

# Save to metadata
app_vasc6m$celltype <- Idents(app_vasc6m)

app_vasc6m$group    <- factor(app_vasc6m$group,
                              levels = c("M_WT", "M_KO", "F_WT", "F_KO"))
app_vasc6m$sex      <- factor(app_vasc6m$sex,      levels = c("M", "F"))
app_vasc6m$genotype <- factor(app_vasc6m$genotype, levels = c("WT", "KO"))

message("Cell counts per annotated cell type:") 
print(table(app_vasc6m$celltype, app_vasc6m$group))


# save clean vasc =======
save(app_vasc6m, file= file.path(data_dir, "app_vasc6m_v2.RData")) 







