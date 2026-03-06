############################################################
## 06 - Subset cell type compartments
##
## Creates Seurat objects for major compartments:
## vascular, endothelial, mural, microglia, astrocytes,
## oligodendrocytes/OPC, neurons, ependymal, and
## combined glia+vascular.
##
## Input:
##  - data/lognorm_filtmtx.RData
##
## Output:
##  - data/app_vasc6m.RData
##  - data/app_endo6m.RData
##  - data/app_mur6m.RData
##  - data/app_micro6m.RData
##  - data/app_astro6m.RData
##  - data/app_oligo6m.RData
##  - data/app_neu6m.RData
##  - data/app_epend6m.RData
##  - data/app_gliavasc6m.RData
############################################################
# 0) Housekeeping ==========================================
rm(list = ls(all.names = TRUE))
gc()
options(stringsAsFactors = FALSE, scipen = 999, dplyr.summarise.inform = FALSE)
set.seed(1)

# 1) Libraries =============================================
library(Seurat)
library(tidyverse)
library(patchwork)
library(ggplot2)

library(SingleCellExperiment)
library(SingleR)
library(celldex)

library(HGNChelper)
library(openxlsx)
library(plyr)
library(dplyr)

# 2) Paths ==================================================
setwd("~/Downloads/scRNA/mHPC_6m_2025")
working_dir <- getwd()

data_dir    <- file.path(working_dir, "data")
figures_dir <- file.path(working_dir, "figures")

dir.create(data_dir,    showWarnings = FALSE, recursive = TRUE)
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

# 3) Load object ===========================================
load(file.path(data_dir, "lognorm_filtmtx.RData"))
unique(app_filtered@meta.data$cell_type_short)
app_filtered$cell_type_short

# 4) Subset cell types ===========================================
## Vascular cells =============================================
subset_vasc <- c("Endo", "Fibro", "Mural")

app_vasc6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_vasc
)

Idents(app_vasc6m) <- "sctype_classification"
DimPlot(app_vasc6m, reduction = "umap.harmony")
save(app_vasc6m, file = file.path(data_dir, "app_vasc6m.RData"))


## Endothelial cells =============================================

subset_endo <- c("Endo")

app_endo6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_endo
)
Idents(app_endo6m) <- "sctype_classification"
DimPlot(app_endo6m, reduction = "umap.harmony", split.by = "group")

save(app_endo6m, file = file.path(data_dir, "app_endo6m.RData"))

## Mural cells =============================================

subset_mur <- c("Mural")
app_mur6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_mur
)

Idents(app_mur6m) <- "sctype_classification"
DimPlot(app_mur6m, reduction = "umap.harmony", split.by = "group")

save(app_mur6m, file = file.path(data_dir, "app_mur6m.RData"))


## Microglial cells =============================================

subset_micro <- c("Micro")
app_micro6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_micro
)
Idents(app_micro6m) <- "sctype_classification"
DimPlot(app_micro6m, reduction = "umap.harmony")

save(app_micro6m, file = file.path(data_dir, "app_micro6m.RData"))

## Astrocytes =============================================

subset_astro <- c("Astro")

app_astro6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_astro
)

Idents(app_astro6m) <- "sctype_classification"
DimPlot(app_astro6m, reduction = "umap.harmony")

save(app_astro6m, file = file.path(data_dir, "app_astro6m.RData"))


## Oligodendrocytes + OPC =============================================

subset_oligo <- c("Oligo", "OPC")

app_oligo6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_oligo
)

Idents(app_oligo6m) <- "sctype_classification"
DimPlot(app_oligo6m, reduction = "umap.harmony")

save(app_oligo6m, file = file.path(data_dir, "app_oligo6m.RData"))

## Neurons =============================================

subset_neu <- c("ExN", "InN")

app_neu6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_neu
)

Idents(app_neu6m) <- "sctype_classification"
DimPlot(app_neu6m, reduction = "umap.harmony", split.by = "group")

save(app_neu6m, file = file.path(data_dir, "app_neu6m.RData"))


## Ependymal =============================================

subset_epend <- c("Ependy")

app_epend6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_epend
)

Idents(app_epend6m) <- "sctype_classification"
DimPlot(app_epend6m, reduction = "umap.harmony", split.by = "group")

save(app_epend6m, file = file.path(data_dir, "app_epend6m.RData"))



## Glia + vascular (non-neuronal compartment) =============================================
subset_gliavasc <- c(
  "Astro", "Micro", "Oligo", "OPC",
  "Endo", "Mural"
)

app_gliavasc6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_gliavasc
)

Idents(app_gliavasc6m) <- "sctype_classification"
DimPlot(app_gliavasc6m, reduction = "umap.harmony", split.by = "group")

save(app_gliavasc6m, file = file.path(data_dir, "app_gliavasc6m.RData"))



