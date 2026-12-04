############################################################
## 04 - Harmony integration (Seurat v5 IntegrateLayers)
##
## Input:
##  - data/lognorm_filtmtx.RData   (contains app_filtered)
##
## Output:
##  - data/lognorm_filtmtx.RData   (updated: includes harmony + umap.harmony + harmony_clusters)
############################################################

# 0) Housekeeping ==========================================
rm(list = ls(all.names = TRUE))
gc()
options(stringsAsFactors = FALSE, scipen = 999, dplyr.summarise.inform = FALSE)
set.seed(1)

# 1) Libraries =============================================
library(Seurat)
library(ggplot2)
library(patchwork)

# 2) Paths ==================================================
setwd("~/Downloads/scRNA/mHPC_6m_2025")
working_dir <- getwd()

data_dir    <- file.path(working_dir, "data")
figures_dir <- file.path(working_dir, "figures")

dir.create(data_dir,    showWarnings = FALSE, recursive = TRUE)
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

# 3) Load object ===========================================
load(file = file.path(data_dir, "lognorm_filtmtx.RData"))

DefaultAssay(app_filtered) <- "RNA"

# 4) Prepare layers for integration ========================
# Split the RNA assay by group (required for IntegrateLayers workflow)
app_filtered[["RNA"]] <- split(app_filtered[["RNA"]], f = app_filtered$group)

# 5) Harmony integration ===================================
app_filtered <- IntegrateLayers(
  object = app_filtered,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  verbose = FALSE
)

DimPlot(app_filtered, reduction = "harmony", label = TRUE, repel = TRUE, split.by = "group") +
  ggtitle("Unsupervised clustering")

# 6) Graph clustering in harmony space ======================
app_filtered <- FindNeighbors(app_filtered, reduction = "harmony", dims = 1:30)
app_filtered <- FindClusters(app_filtered, resolution = 0.3, cluster.name = "harmony_clusters")

# 7) UMAP in harmony space =================================
app_filtered <- RunUMAP(
  app_filtered,
  reduction = "harmony",
  dims = 1:30,
  reduction.name = "umap.harmony"
)

DimPlot(app_filtered, reduction = "umap.harmony", split.by = "group", combine = FALSE)
DimPlot(app_filtered, reduction = "umap.harmony")


# 8) Compare unintegrated vs harmony embeddings =============
Idents(app_filtered) <- "seurat_clusters"
app_p1 <- DimPlot(app_filtered, reduction = "umap", group.by = "group")
app_p2 <- DimPlot(app_filtered, reduction = "umap", split.by = "group", label = FALSE, repel = TRUE)
app_p3 <- DimPlot(app_filtered, reduction = "umap.harmony", group.by = "group")
app_p4 <- DimPlot(app_filtered, reduction = "umap.harmony", split.by = "group", label = FALSE, combine = TRUE)

p1 <- app_p1 / app_p2
p2 <- app_p3 / app_p4
p1
p2

# 9) Save ===================================================
# Overwrites the same file; now includes harmony reductions and harmony clusters
save(app_filtered, file = file.path(data_dir, "lognorm_filtmtx.RData"))








