
## Astrocyte preprocessing — clean script
##
## Steps:
##   1.  QC safeguard (no additional filtering after subsetting)
##   2.  Normalization, variable features, scaling (regress % mt)
##   3.  PCA with automatic PC selection
##   4.  Initial clustering + UMAP → save v1 (checkpoint)
##   5.  FindAllMarkers → identify and remove contaminants
##       (cluster 3 = neurons, cluster 6 = ependymal, cluster 7 = oligo)
##   6.  Re-process clean cells
##   7.  Harmony integration → FindNeighbors, FindClusters (res 0.2),
##       UMAP on harmony embedding
##   8.  Astrocyte state annotation via module scores
##       (homeostatic vs reactive)
##   9.  Proportion plot (Suppl Fig 8E)
##  10.  Save app_astro6m_v2.RData
##
## Input:  app_astro6m.RData  (astrocyte subset from full pipeline)
## Output: app_astro6m_v2.RData  (used by 02_astrocyte_manuscript_figures.R)
##         figures/SupplFig_S1_QC_ViolinPlots.pdf
##         figures/SupplFig_S2_Contaminants_PreRemoval.pdf
##         figures/SupplFig_S3_AstroMarkers_PostRemoval.pdf
##         figures/SupplFig_S4_ClusterMarkers_Heatmap.pdf
##         figures/SupplFig_S5_StateProportions.pdf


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
setwd("~/Downloads/scRNA/mHPC_6m_2025/astrocytes")
figures_dir <- "figures"
data_dir <- "data"

# Libraries
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(cluster)
options(scipen = 0)


# Load astrocyte subset (already QC-filtered upstream) =======
load(file.path(data_dir, "app_astro6m.RData"))

## 1. QC safeguard (no additional filtering) =========
# QC filtering was performed on the full dataset prior to astrocyte subsetting.
# No additional QC filtering is applied here to avoid sex/genotype-dependent bias.
stopifnot(
  all(app_astro6m$nFeature_RNA > 0),
  all(app_astro6m$nCount_RNA > 0)
)

table(app_astro6m$group)
# M_WT M_KO F_WT F_KO
# 406 1007  292  762

qc_feats <- c(
  "nFeature_RNA", "nCount_RNA",
  "percent.mt", "percent.rp",
  "percent.hb", "percent.plat"
)

# Suppl Fig 8A — QC violin plots per group
p_qc <- VlnPlot(
  app_astro6m,
  features = qc_feats,
  group.by = "group",
  pt.size = 0,
  ncol = 3
) + plot_annotation(title = "Astrocytes – QC metrics (no additional filtering)")

ggsave(
  file.path(figures_dir, "SupplFig_S1_QC_ViolinPlots.pdf"),
  plot = p_qc,
  device = cairo_pdf,
  width = 30,
  height = 16,
  units = "cm"
)


## 2. Normalization =========
app_astro6m[["RNA"]] <- split(app_astro6m[["RNA"]], f = app_astro6m$group)

app_astro6m <- NormalizeData(
  app_astro6m,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)


## 3. Variable features =========
app_astro6m <- FindVariableFeatures(
  app_astro6m,
  selection.method = "vst",
  nfeatures = 2000
)

# Identifying the 10 most highly variable genes 
top10_var <- head(VariableFeatures(app_astro6m), 10)
top10_var

## 4. Scaling (regress mitochondrial %) + PCA =========
app_astro6m <- ScaleData(
  app_astro6m,
  features = VariableFeatures(app_astro6m),
  vars.to.regress = c("percent.mt"),
  verbose = FALSE
)

app_astro6m <- RunPCA(app_astro6m, verbose = FALSE)

# Automatic PC selection (two criteria, take minimum)
# bring the data to the first few principal components
app_astro6m <- RunPCA(app_astro6m, verbose = FALSE)

# Determine percent of variation associated with each PC
pct <- app_astro6m[["pca"]]@stdev / sum(app_astro6m[["pca"]]@stdev) * 100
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


## 5. Initial clustering + UMAP (checkpoint save) =========
# High resolution intentionally used to over-cluster and expose contaminants;
# final resolution (0.2 on Harmony) is applied after contaminant removal.
app_astro6m <- FindNeighbors(app_astro6m, dims = pcs_use)
app_astro6m <- FindClusters(app_astro6m, resolution = 0.6)
app_astro6m <- RunUMAP(app_astro6m, dims = pcs_use)

DimPlot(app_astro6m, reduction = "umap", label = TRUE)

save(app_astro6m, file = file.path(data_dir, "app_astro6m_v1.RData"))
message("Checkpoint saved: app_astro6m_v1.RData")


## 6. Identify and remove contaminant clusters =========
app_astro6m <- JoinLayers(app_astro6m)
Idents(app_astro6m) <- "seurat_clusters"

cluster_markers <- FindAllMarkers(
  app_astro6m,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

cluster_markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 10) %>%
  print(n = 80)

# Contaminant clusters confirmed by marker expression:
#   Cluster 3 — Neurons    (Slc17a7, Grin2a, Camk2b, Syp, Atp1a3)
#   Cluster 6 — Ependymal  (Dnah6, Dnah12, Hydin, Cfap65, Ccdc153, Ak7)
#   Cluster 7 — Oligo/OPC  (Mog, Mag, Cldn11, Ugt8a, Myrf, Opalin)

# Suppl Fig 8B/C — contaminant marker feature plots
p_neuron <- FeaturePlot(app_astro6m,
                        features = c("Slc17a7", "Grin2a", "Camk2b", "Syp", "Atp1a3"),
                        reduction = "umap", ncol = 3)

p_ependymal <- FeaturePlot(app_astro6m,
                           features = c("Dnah6", "Dnah12", "Hydin", "Cfap65", "Ccdc153", "Ak7"),
                           reduction = "umap", ncol = 3)

p_oligo <- FeaturePlot(app_astro6m,
                       features = c("Mog", "Mag", "Cldn11", "Ugt8a", "Myrf", "Opalin"),
                       reduction = "umap", ncol = 3)

p_astro_markers <- FeaturePlot(app_astro6m,
                               features = c("Aldh1l1", "Slc1a3", "Glul", "Aqp4", "Gfap"),
                               reduction = "umap", ncol = 3)

(p_neuron / p_ependymal) + plot_annotation(title = "Contaminant cluster markers")

ggsave(
  file.path(figures_dir, "SupplFig_S2_Contaminants_PreRemoval.pdf"),
  device = cairo_pdf, width = 30, height = 22, units = "cm"
)

ggsave(
  file.path(figures_dir, "SupplFig_S3_AstroMarkers_PostRemoval.pdf"),
  plot = p_astro_markers,
  device = cairo_pdf, width = 22, height = 16, units = "cm"
)

# Remove contaminant clusters
app_astro6m <- subset(app_astro6m, subset = !seurat_clusters %in% c(3, 6, 7))

## 7. Recompute embedding after contaminant removal =========
app_astro6m <- FindVariableFeatures(app_astro6m)

app_astro6m <- ScaleData(
  app_astro6m,
  features = VariableFeatures(app_astro6m),
  vars.to.regress = c("percent.mt"),
  verbose = FALSE
)

app_astro6m <- RunPCA(app_astro6m, verbose = FALSE)
app_astro6m <- FindNeighbors(app_astro6m, dims = pcs_use)
app_astro6m <- FindClusters(app_astro6m, resolution = 0.6)  # intentionally high
DimPlot(app_astro6m, reduction = "umap", label = TRUE)

### Run non linear dimensional reduction (UMAP/tSNE) =======
# pcs no is 10 
app_astro6m <- RunUMAP(app_astro6m, dims = pcs_use)
DimPlot(app_astro6m, reduction = "umap", label = TRUE, split.by = "group")

# Recompute PC selection on clean subset # used 10 as before not 7
##pct  <- app_astro6m[["pca"]]@stdev / sum(app_astro6m[["pca"]]@stdev) * 100
##cumu <- cumsum(pct)
##co1  <- which(cumu > 90 & pct < 5)[1]
##co2  <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
##pcs  <- min(co1, co2)
##pcs_use <- 1:pcs
##message("PCs after contaminant removal: ", max(pcs_use))


## 8. Harmony integration =========
# integration 
app_astro6m[["harmony"]] <- NULL
app_astro6m[["RNA"]] <- split(app_astro6m[["RNA"]], f = app_astro6m$group)


app_astro6m <- IntegrateLayers(object = app_astro6m, method = HarmonyIntegration, orig.reduction = "pca",
                               new.reduction = 'harmony', verbose = FALSE)

app_astro6m[["harmony"]]
DimPlot(app_astro6m , reduction = "harmony", label = T, repel = T, split.by = "group") + ggtitle("Unsupervised clustering")

app_astro6m <- FindNeighbors(app_astro6m, reduction = "harmony", dims = pcs_use)
app_astro6m <- FindClusters(app_astro6m, resolution = 0.2, cluster.name = "harmony_clusters")
app_astro6m  <- RunUMAP(app_astro6m , reduction = "harmony", dims = pcs_use, reduction.name = "umap.harmony")


DimPlot(app_astro6m, reduction = "umap.harmony", split.by = "group", label = T)


# Post-integration contamination check
app_astro6m <- JoinLayers(app_astro6m)

FeaturePlot(
  app_astro6m,
  features = c(
    "Aldh1l1", "Slc1a3", "Glul", "Aqp4",  # astrocyte
    "Cx3cr1", "P2ry12",                     # microglia
    "Mog", "Plp1",                          # oligodendrocyte
    "Pecam1", "Kdr"                         # endothelial
  ),
  reduction = "umap.harmony",
  ncol = 4
)

## 9. Astrocyte state annotation (module score method) =========
homeo_genes <- c("Aldh1l1", "Slc1a2", "Slc1a3", "Glul", "Aqp4", "Kcnj10")
reactive_genes <- c("Gfap", "Cd44", "A2m", "Serpina3n")


app_astro6m <- AddModuleScore(
  app_astro6m,
  features = list(homeo_genes, reactive_genes),
  name = c("Homeo", "React")
)


# AddModuleScore appends a numeric index: Homeo1, React2
app_astro6m$astro_state <- ifelse(
  app_astro6m$React2 > app_astro6m$Homeo1,
  "Reactive",
  "Homeostatic"
)


app_astro6m$astro_state <- factor(app_astro6m$astro_state,
                                  levels = c("Homeostatic", "Reactive"))

Idents(app_astro6m) <- "astro_state"
DimPlot(app_astro6m, reduction = "umap.harmony", split.by = "group")

message("State assignments:")
print(table(app_astro6m$astro_state, app_astro6m$group))



## 10. Save analysis-ready object =========
save(app_astro6m, file = file.path(data_dir, "app_astro6m_v2.RData"))
message("Done. app_astro6m_v2.RData saved.")
