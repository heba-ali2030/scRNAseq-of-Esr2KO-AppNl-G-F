# 07_cellchat_prepare_per_group.R

# CELL CELL COMMUNICATION using CellChat2 for each group
## source: https://www.nature.com/articles/s41596-024-01045-4 

# 0) Setup ================================================

# load data
setwd("~/Downloads/scRNA/mHPC_6m_2025")
working_dir <- getwd()
data_dir <- file.path(working_dir, "data")
load(file.path(data_dir, "lognorm_filtmtx.RData"))

# Set working directory for CellChat
setwd("~/Downloads/scRNA/mHPC_6m_2025/cellchat")
working_dir <- getwd()

# Define short aliases for commonly used directories
figures_dir <- file.path(getwd(), "figures")
data_dir <- file.path(getwd(), "data")

library(CellChat)
library(Seurat)
library(patchwork)  # For visualization layout

# CellChat for each group separately =======================

## Set identities by group ====
Idents(app_filtered) <- "group"
unique(Idents(app_filtered))

## select L-R interaction database for mouse =======
CellChatDB <- CellChatDB.mouse
showDatabaseCategory(CellChatDB)
dplyr::glimpse(CellChatDB$interaction)

## select the L-R pairs from the selected CellChatDB database for cell-cell communication analysis ========
## A: if we need a specific subset of the database
# CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")

## B: if we need all except nonprotein signaling
CellChatDB.use <- subsetDB(CellChatDB)

## C: if we need all
# CellChatDB.use <- CellChatDB

# 1) MWT ===================================================

## Subset by group =====
mwt <- subset(app_filtered, subset = group == "M_WT")

# Data input and preprocession =========
## step 1: prepare input data ===========
mwt$samples <- mwt$group
## obtain normalized data matrix
data.input <- mwt[["RNA"]]@layers$data
## generate a data frame with row names containing cell meta data
labels <- Seurat::Idents(mwt)
meta <- data.frame(labels = labels, row.names = names(labels))

## step 2: create cell chat object ===========
# make sure to choose cell types
cellchat_mwt <- createCellChat(object = mwt, group.by = "cell_type_short", assay = "RNA")

## step 3: optional add metadata info====

## step4: select L-R interaction database for mouse=======
## already defined above

## step 5: select the L-R pairs from the selected CellChatDB database for cell-cell communication analysis ========
## already defined above

## step6: set the selected database and then subset the expression data matrix using genes relevant to the selected L-R pairs ======
cellchat_mwt@DB <- CellChatDB.use
cellchat_mwt <- subsetData(cellchat_mwt)

## step7: identify over expressed ligands or receptors in each cell group to infer the cell state-specific communications =======
# future::plan("multisession", workers = 4)
cellchat_mwt <- identifyOverExpressedGenes(cellchat_mwt)

## step8: for each overexpressed ligand & receptor identified in step 6, identify over-expressed L-R interactions if either =======
# its associated ligand or receptor is over expressed
cellchat_mwt <- identifyOverExpressedInteractions(cellchat_mwt)

## step 9: optional, smooth the data when analyzing scRNA seq with shallow depth =======
# the smoothed data could help to reduce the dropout effects of signaling genes particularly
# for possible zero expression of subunits of ligand or receptors.
# Use a built in protein-protein interaction (PPI) network to smooth the data

# cellchat_mwt <- smoothData(cellchat_mwt, adj = PPI.mouse) # will check my data first so haven't run it

# Inference of cell-cell communication networks ==========

## step10: optional check the average expression of signaling genes of interest to determine a proper value of "trim" ======
# when well known signaling events in the studied biological process are not predicted

computeAveExpr(cellchat_mwt, features = c("CXCL12", "CXCR4"), type = "triMean")
computeAveExpr(cellchat_mwt, features = c("CXCL12", "CXCR4"), type = "truncatedMean", trim = 0.1) # produce more interactions based on trim value

## step11: infer cell-cell communication at L-R pair level (Critical step) =======
# options(future.globals.maxSize = 4 * 1024^3)
cellchat_mwt <- computeCommunProb(cellchat_mwt, type = "triMean", trim = NULL, raw.use = TRUE)
# triMean ---- fewer but stronger interactions
# trim --- the fraction 0.25 of observations to be trimmed from each end before the mean is computed
# raw.use --- either raw data (data.signaling) or smoothed one (data.smooth), FALSE if we need the smoothed data

## step 12: filter the cell-cell communication based on the number of cells in each group ====
# default is 10
cellchat_mwt <- filterCommunication(cellchat_mwt, min.cells = 10)

## step13: infer cell-cell communication at a signaling pathway level ======
# CellChat computes the communication probability at the signaling pathway level by summarizing the communication probabilities
# of all L-R pairs associated with each signaling pathway.
# Note that the inferred intercellular communication network of
# each L-R pair and each signaling pathway is stored in the slots ‘cellchat_mwt@net’ and ‘cellchat_mwt@netP’, respectively.
cellchat_mwt <- computeCommunProbPathway(cellchat_mwt)

## step 14: calculate the aggregated cell-cell communication network ====
# it counts the number of links or summarizes the communication probability across all the cell groups
# or a subset of cell groups

## A: calculating across all the cell groups (number of edges)
cellchat_mwt <- aggregateNet(cellchat_mwt)

## B: perform calculation across a subset of cell groups ... I will try it later
# sources.use = c("FBN1+ FIB","APOE+ FIB","Inflam. FIB")
# targets.use = c("LC","Inflam. DC","cDC2","CD40LG+ TC")
# cellchat_mwt <- aggregateNet(cellchat_mwt, sources.use = sources.use, targets.use = targets.use)

## step 15: export the CellChat object together with the inferred cell-cell communication networks ====
# save them as a .rds file.
saveRDS(cellchat_mwt, file = file.path(data_dir, "cellchat_mwt.rds"))
cellchat_mwt <- readRDS(file = file.path(data_dir, "cellchat_mwt.rds"))

# Visualization of cell-cell communication networks ==========
## access all the signaling pathways showing significant communications
pathways.show.all <- cellchat_mwt@netP$pathways

# 2) MKO ===================================================

mko <- subset(app_filtered, subset = group == "M_KO")

mko$samples <- mko$group
data.input <- mko[["RNA"]]@layers$data
labels <- Seurat::Idents(mko)
meta <- data.frame(labels = labels, row.names = names(labels))

cellchat_mko <- createCellChat(object = mko, group.by = "cell_type_short", assay = "RNA")
cellchat_mko@DB <- CellChatDB.use
cellchat_mko <- subsetData(cellchat_mko)
cellchat_mko <- identifyOverExpressedGenes(cellchat_mko)
cellchat_mko <- identifyOverExpressedInteractions(cellchat_mko)

# cellchat_mko <- smoothData(cellchat_mko, adj = PPI.mouse) # will check my data first so haven't run it
cellchat_mko <- computeCommunProb(cellchat_mko, type = "triMean", trim = NULL, raw.use = TRUE)
cellchat_mko <- filterCommunication(cellchat_mko, min.cells = 10)
cellchat_mko <- computeCommunProbPathway(cellchat_mko)
cellchat_mko <- aggregateNet(cellchat_mko)

saveRDS(cellchat_mko, file = file.path(data_dir, "cellchat_mko.rds"))
cellchat_mko <- readRDS(file = file.path(data_dir, "cellchat_mko.rds"))

pathways.show.all <- cellchat_mko@netP$pathways

# 3) FWT ===================================================

fwt <- subset(app_filtered, subset = group == "F_WT")

fwt$samples <- fwt$group
data.input <- fwt[["RNA"]]@layers$data
labels <- Seurat::Idents(fwt)
meta <- data.frame(labels = labels, row.names = names(labels))

cellchat_fwt <- createCellChat(object = fwt, group.by = "cell_type_short", assay = "RNA")
cellchat_fwt@DB <- CellChatDB.use
cellchat_fwt <- subsetData(cellchat_fwt)
cellchat_fwt <- identifyOverExpressedGenes(cellchat_fwt)
cellchat_fwt <- identifyOverExpressedInteractions(cellchat_fwt)

# cellchat_fwt <- smoothData(cellchat_fwt, adj = PPI.mouse) # will check my data first so haven't run it
cellchat_fwt <- computeCommunProb(cellchat_fwt, type = "triMean", trim = NULL, raw.use = TRUE)
cellchat_fwt <- filterCommunication(cellchat_fwt, min.cells = 10)
cellchat_fwt <- computeCommunProbPathway(cellchat_fwt)
cellchat_fwt <- aggregateNet(cellchat_fwt)

saveRDS(cellchat_fwt, file = file.path(data_dir, "cellchat_fwt.rds"))
cellchat_fwt <- readRDS(file = file.path(data_dir, "cellchat_fwt.rds"))

pathways.show.all <- cellchat_fwt@netP$pathways

# 4) FKO ===================================================
fko <- subset(app_filtered, subset = group == "F_KO")

fko$samples <- fko$group
data.input <- fko[["RNA"]]@layers$data
labels <- Seurat::Idents(fko)
meta <- data.frame(labels = labels, row.names = names(labels))

cellchat_fko <- createCellChat(object = fko, group.by = "cell_type_short", assay = "RNA")
cellchat_fko@DB <- CellChatDB.use
cellchat_fko <- subsetData(cellchat_fko)
cellchat_fko <- identifyOverExpressedGenes(cellchat_fko)
cellchat_fko <- identifyOverExpressedInteractions(cellchat_fko)

# cellchat_fko <- smoothData(cellchat_fko, adj = PPI.mouse) # will check my data first so haven't run it

cellchat_fko <- computeCommunProb(cellchat_fko, type = "triMean", trim = NULL, raw.use = TRUE)
cellchat_fko <- filterCommunication(cellchat_fko, min.cells = 10)
cellchat_fko <- computeCommunProbPathway(cellchat_fko)
cellchat_fko <- aggregateNet(cellchat_fko)

saveRDS(cellchat_fko, file = file.path(data_dir, "cellchat_fko.rds"))
cellchat_fko <- readRDS(file = file.path(data_dir, "cellchat_fko.rds"))

pathways.show.all <- cellchat_fko@netP$pathways


