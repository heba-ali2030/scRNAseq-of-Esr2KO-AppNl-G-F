
# 10_cellchat_merge_compare_female.R

# CELL CELL COMMUNICATION using CellChat2 for Female AppNLGF (FKO vs FWT)
## source: https://www.nature.com/articles/s41596-024-01045-4

# 0) Setup ================================================

# Set working directory for cellchat_male
setwd("~/Downloads/scRNA/mHPC_6m_2025/cellchat")
working_dir <- getwd()

# Define short aliases for commonly used directories
figures_dir <- file.path(getwd(), "figures")
data_dir <- file.path(getwd(), "data")

library(CellChat)
library(Seurat)
library(patchwork)  # For visualization layout
library(ggplot2)

# 1) Load and merge CellChat objects =======================

# Procedure 1: CellChat for each group separately (done) =============
# Procedure 2: comparative analysis of cell–cell communication from pairs of scRNA-seq datasets ========
## Load the CellChat object of each dataset and merge them
## 1. Generate a CellChat object for each dataset from mko (or mwt) condition, as discussed in Procedure 1, Steps 1–15. ====

cellchat_fwt <- readRDS(file = file.path(data_dir,"cellchat_fwt.rds"))
cellchat_fko <- readRDS(file = file.path(data_dir,"cellchat_fko.rds"))

## 2. (Optional) If the CellChat objects are obtained using the earlier version (<1.6.0), update by running the function ‘updateCellChat’. ====

## 3. Merge multiple CellChat objects for comparison analysis.=====
object.list_female <- list(FWT = cellchat_fwt, FKO = cellchat_fko) 
cellchat_female <- mergeCellChat(object.list_female, add.names = names(object.list_female))  

# An object of class CellChat created from a merged object with multiple datasets 
# 1031 signaling genes.
# 16538 cells. 
# CellChat analysis of single cell RNA-seq data! 

## 4. Export the merged CellChat object and the list of the two separate objects as .RData or .rds files for later use=====
save(object.list_female, file = file.path(data_dir,"cellchat_object.list_NLGF_female.RData"))
save(cellchat_female, file = file.path(data_dir,"cellchat_merged_NLGF_female.RData"))

# 
load(file= file.path(data_dir,"cellchat_object.list_NLGF_female.RData"))
load(file = file.path(data_dir,"cellchat_merged_NLGF_female.RData"))

# Identify altered interactions and cell populations ======
#  CellChat employs a top-down approach (that is, starting with the big picture and then refining it in greater detail on the signaling mechanisms) 
# to identify signaling changes at different levels, including altered interactions, cell populations, signaling pathways and L–R pairs. 

# 5. Establish whether the cell–cell communication is enhanced or not by comparing the total number of interactions =====
ptm = Sys.time()
## (A) Comparing the total number of interactions  
gg1 <- compareInteractions(cellchat_female, show.legend = F, group = c(1,2)) 
gg1  

## (B) Comparing the total interaction strength  
gg2 <- compareInteractions(cellchat_female, show.legend = F, group = c(1,2), measure = "weight") 
gg2

gg1+gg2


# 6. Identify substantially altered interactions between cell populations (2datsets) ======
#by comparing the number of interactions and interaction strength among different cell populations. 
# Visualize differential interactions with a circle plot (option A) or a heat map (option B). Options A and B are recommended when working with pairwise datasets.
# If comparing more than two datasets, use Option C to generate multiple circle plots showing the number of interactions or interaction strength per dataset. 
# Alternatively, examine the differential number of interactions or interaction strength among coarse cell types by aggregating the cell–cell communications based on the defined cell groups (option D). 

##(A) Circle plot showing the differential number of interactions or interaction strengths among different cell populations across two datasets 
## (i) Examine the differential number of interactions  

par(mfrow = c(1,2), xpd = T)

netVisual_diffInteraction(cellchat_female, weight.scale = T, arrow.size = 0.1)  
##(ii) Examine the differential interaction strengths  
netVisual_diffInteraction(cellchat_female, weight.scale = T, measure = "weight", arrow.size = 0.1)

## (B) Heat map showing the differential number of interactions or interaction strengths among different cell populations across two datasets 
#(i) Examine the differential number of interactions 
gg1 <- netVisual_heatmap(cellchat_female)  
# (ii) Examine the differential interaction strengths  
gg2 <- netVisual_heatmap(cellchat_female, measure = "weight")

gg1+gg2


#7. Circle plot showing the number of interactions or interaction strengths among different cell populations across multiple datasets =======
## (i) Compute the maximum number of cells per cell group and the maximum number of interactions across all datasets

weight.max <- getMaxWeight(object.list_female, attribute = c("idents","count"))

##(ii) Examine the number of interactions between any two cell populations in each dataset  
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list_female)) {
  netVisual_circle(object.list_female[[i]]@net$count, weight.scale = T, label.edge = F,
                   edge.weight.max = weight.max[2], 
                   edge.width.max = 12, arrow.size = 0.1, 
                   title.name = paste0("Number of interactions - ", names(object.list_female)[i])) }


# 8. Circle plot showing the differential number of interactions or interaction strengths among coarse cell types  ===
## To simplify the complicated network and gain insights into the cell–cell communication at the cell type level, 
#CellChat aggregates the cell–cell communication based on the defined cell groups. 

##(i) Categorize the cell populations into three major cell types  

# Define your coarse grouping for the 9 cell types
group.cellType <- factor(c("Glial",           # 1. Astrocytes
                           "Vascular",        # 2. Endothelial cells
                           "Glial",           # 3. Ependymal cells
                           "Vascular",        # 4. Fibroblast-like cells
                           "Immune",          # 5. Microglia
                           "Vascular",        # 6. Mural cells
                           "Neural",          # 7. Neurons
                           "Glial",           # 8. Oligodendrocytes
                           "Glial"),          # 9. OPCs
                         levels = c("Glial", "Neural", "Immune", "Vascular"))

# same celltypes not aggregated!

group.cellType <- factor(c("Astro", 
                           "Endo", 
                           "Ependy",
                           "ExN",
                           "Fibro", 
                           "InN",
                           "Micro", 
                           "Mural", 
                           "Oligo", 
                           "OPC"),
                         levels = c("Astro", "Endo", "Ependy","ExN","Fibro", 
                                    "InN","Micro", "Mural", "Oligo","OPC"))


## (ii) Remerge the list of CellChat objects based on the defined major cell types  
object.list_female <- lapply(object.list_female, function(x) {
  mergeInteractions(x, group.cellType)}) 
cellchat_female <- mergeCellChat(object.list_female, add.names = names(object.list_female))

##(iii) Examine the number of interactions between any two major cell types in each dataset  
weight.max <- getMaxWeight(object.list_female, slot.name = c("idents", "net", "net"),
                           attribute = c("idents","count", "count.merged")) 

par(mfrow = c(1,2), xpd=TRUE) 
for (i in 1:length(object.list_female)) { 
  netVisual_circle(object.list_female[[i]]@net$count.merged, weight.scale = T, 
                   label.edge= T, edge.weight.max = weight.max[3], 
                   edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list_female)[i])) }



tiff("compareInteractions_loose_fwtko.tiff", width = 10, height = 30, units = "cm", res = 300, compression = "lzw")
par(mfrow = c(2,1), xpd=TRUE) 
for (i in 1:length(object.list_female)) { 
  netVisual_circle(object.list_female[[i]]@net$count.merged, weight.scale = T, 
                   label.edge= T, edge.weight.max = weight.max[3], 
                   edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list_female)[i])) }

dev.off()



## (iv) Examine the differential number of interactions between any two cell types  
netVisual_diffInteraction(cellchat_female, weight.scale = T, measure = "count.merged", label.edge = T)  

## (v) Examine the differential interaction strengths between any two cell types  
netVisual_diffInteraction(cellchat_female, weight.scale = T, measure = "weight.merged", label.edge = T)


#9. Compare major sources and targets in a 2D space. ======

# or identify the signaling changes of specific cell populations by following option B.  
## (A) Identify cell populations with notable changes in sending or receiving signals between different datasets 
## (i) Compute the maximum and minimum number of interactions across all datasets  
num.link <- sapply(object.list_female, function(x) {rowSums(x@ net$count) 
  + colSums(x@net$count)-diag(x@net$count)}) 
weight.MinMax <- c(min(num.link), max(num.link))  

##(ii) Visualize the number of outgoing and incoming interactions of each cell population in a 2D space. 
## See Step 23 in Procedure 1 for the detailed description of the important parameters of ‘netAnalysis_signalingRole_scatter’  
gg <- list() 

# Compute centrality scores for each CellChat object
object.list_female <- lapply(object.list_female, netAnalysis_computeCentrality)

for (i in 1:length(object.list_female)) { 
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list_female[[i]], 
                                               title = names(object.list_female)[i], 
                                               weight.MinMax = weight.MinMax) } 


p10 <- patchwork::wrap_plots(plots = gg) 

## (B) Identify the signaling changes of specific cell populations  

gg1 <- netAnalysis_signalingChanges_scatter(cellchat_female, idents.use = "Endo", signaling.exclude = "NULL") # doesn't work

# to remove the outliers (most significant and away from others) to see the rest 
netAnalysis_signalingChanges_scatter(cellchat_female, idents.use = "Endothelial cells", signaling.exclude = c("IGF", "ApoE", "PTN"))  # to visualize other pathways



# It give error and asked to compute centrality so I have done this approach
cellchat_fko <- netAnalysis_computeCentrality(cellchat_fko, slot.name = "netP")
cellchat_fwt <- netAnalysis_computeCentrality(cellchat_fwt, slot.name = "netP")

object.list_female <- list(FWT = cellchat_fwt, FKO = cellchat_fko) 

cellchat_female <- mergeCellChat(object.list_female, add.names = names(object.list_female))  
netAnalysis_signalingChanges_scatter(cellchat_female, idents.use = "Endo", signaling.exclude = "NULL") # Obvious changes 
netAnalysis_signalingChanges_scatter(cellchat_female, idents.use = "Mural", signaling.exclude = "NULL")

netAnalysis_signalingChanges_scatter(cellchat_female, idents.use = "OPC", signaling.exclude = "NULL")
netAnalysis_signalingChanges_scatter(cellchat_female, idents.use = "Astro", signaling.exclude = "NULL")
netAnalysis_signalingChanges_scatter(cellchat_female, idents.use = "Micro", signaling.exclude = "NULL")
netAnalysis_signalingChanges_scatter(cellchat_female, idents.use = "ExN", signaling.exclude = "NULL")

netAnalysis_signalingChanges_scatter(cellchat_female, idents.use = "InN", signaling.exclude = "NULL")


#function to directly save them

# Define the cell types you want
celltypes <- c("Endo", 
               "Mural", 
               "OPC", 
               "Astro", 
               "Micro", 
               "ExN",
               "InN")

# Loop over each cell type and save scatter plots
for (ct in celltypes) {
  p <- netAnalysis_signalingChanges_scatter(cellchat_female, 
                                            idents.use = ct, 
                                            signaling.exclude = "NULL")
  
  # Save each plot with the cell type in filename
  filename <- paste0("signalingChanges_F_scatter_", gsub(" ", "_", ct), ".tiff")
  ggsave(filename, plot = p, width = 30, height = 20, units = "cm", dpi = 300, compression = "lzw")
}



# Identify altered signaling with distinct network architecture =======


## 10. Identify signaling pathways with larger cell–cell communication network differences across different conditions 
# based on the functional or structure similarity. 
##(i) Compute the functional similarity between any pair of inferred networks  
load(file = file.path(data_dir,"cellchat_merged_NLGF_FWT_FKO.RData"))
load(file = file.path(data_dir,"cellchat_object.list_NLGF_FWT_FKO.RData"))

cellchat_female <- computeNetSimilarityPairwise(cellchat_female, type = "functional")
##(ii) Perform joint manifold learning of inferred communication networks across different conditions  
cellchat_female <- netEmbedding(cellchat_female, type = "functional")  
##(iii) Perform joint clustering of inferred communication networks across different conditions  
cellchat_female <- netClustering(cellchat_female, type = "functional")  
## (iv) Visualize inferred communication networks in a 2D space
p1 <- netVisual_embeddingPairwise(cellchat_female, type = "functional", label.size = 3.5)

ggsave("FunctionalEmbedding_fwtko.tiff", plot = p1,
       width = 30, height = 26, units = "cm", dpi = 300, compression = "lzw")


## (v) (Optional) Zoom in each group of signaling pathways in a 2D space 
p2 <- netVisual_embeddingPairwiseZoomIn(cellchat_female, type = "functional", nCol = 2)
ggsave("FunctionalEmbedding_zoomin_fwtko.tiff", plot = p2,
       width = 30, height = 26, units = "cm", dpi = 300, compression = "lzw")


##(vi) Compute and visualize the pathway distance in the learned joint manifold  
p3 <- rankSimilarity(cellchat_female, slot.name = "netP", type = "functional", comparison1 = NULL, comparison2 = c(1,2))

ggsave("RankSimilarity_functional_fwtko.tiff", plot = p3,
       width = 15, height = 15, units = "cm", dpi = 300, compression = "lzw")


# structural
cellchat_female <- computeNetSimilarityPairwise(cellchat_female, type = "structural")
cellchat_female <- netEmbedding(cellchat_female, type = "structural")
cellchat_female <- netClustering(cellchat_female, type = "structural")
# Visualization in 2D-space
p1 <- netVisual_embeddingPairwise(cellchat_female, type = "structural", label.size = 3.5)
ggsave("StructuralEmbedding_fwtko.tiff", plot = p1,
       width = 30, height = 26, units = "cm", dpi = 300, compression = "lzw")

p2 <- netVisual_embeddingPairwiseZoomIn(cellchat_female, type = "structural", nCol = 2)

ggsave("StructuralEmbedding_zoomin_fwtko.tiff", plot = p2,
       width = 30, height = 26, units = "cm", dpi = 300, compression = "lzw")

p3 <- rankSimilarity(cellchat_female, slot.name = "netP", type = "structural", comparison1 = NULL, comparison2 = c(1,2))
ggsave("RankSimilarity_structural_fwtko.tiff", plot = p3,
       width = 15, height = 15, units = "cm", dpi = 300, compression = "lzw")


# Identify altered signaling with distinct interaction strength =======

## 11. By comparing the information flow/interaction strength of each signaling pathway, 
# CellChat identifies signaling pathways that: (1) turn off, (2) decrease, (3) turn on or (4) increase, 
#by changing their information flow at one condition as compared with another condition.

## A) Compare the overall information flow of each signaling pathway or L–R pair  
## (i) Compare the information flow for each signaling pathway using a stacked bar chart  
rankNet(cellchat_female, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, 
        stacked = T, do.stat = FALSE)  

##(ii) Compare the information flow for each signaling pathway by performing a paired Wilcoxon test  
gg1 <- rankNet(cellchat_female, mode = "comparison", measure = "weight", stacked = T, do.stat = TRUE) 

##(iii) Compare the information flow for each L–R pair by performing a paired Wilcoxon test
rankNet(cellchat_female, slot.name = "net", mode = "comparison", measure = "weight", stacked = T, do.stat = TRUE)

ggsave("rankNet_comparison_stacked_fwtko.tiff", plot = gg1, 
       width = 16, height = 16, units = "cm", dpi = 300, 
       compression = "lzw")


##(iv) Compare the information flow for each signaling pathway using a grouped bar chart  
gg2 <- rankNet(cellchat_female, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL,
               stacked = F, do.stat = T)

ggsave("rankNet_comparison_bar_fwtko.tiff", plot = gg2, 
       width = 16, height = 16, units = "cm", dpi = 300, 
       compression = "lzw")  

gg1 + gg2

## (B) Compare outgoing (or incoming) signaling patterns associated with each cell population  
##The above ‘rankNet’ analysis summarizes the information from the outgoing and incoming signaling together. 
## CellChat can also compare the outgoing (or incoming) signaling pattern between two datasets, 
# allowing to identify signaling pathways/L–R that exhibit different signaling patterns. 
##(i) Load the required R package for generating heat map plots  
library(ComplexHeatmap)  

##(ii) Combine all the identified signaling pathways from different datasets 
pathway.union <- union(object.list_female[[1]]@netP$pathways, object.list_female[[2]]@netP$pathways)

## (iii) Assign the contribution of signaling pathways to each cell group within each dataset in terms of outgoing interaction strengths 
ht1_all = netAnalysis_signalingRole_heatmap(object.list_female[[1]], pattern = "all", 
                                            signaling = pathway.union, title = names(object.list_female)[1],
                                            width = 15, height = 17) 

ht2_all = netAnalysis_signalingRole_heatmap(object.list_female[[2]], pattern = "all",
                                            signaling = pathway.union, title = names(object.list_female)[2], 
                                            width = 15, height = 17)  

##(iv) Compare the heat map plots side by side for different datasets  
tiff("SignalingRole_all_fwtko.tiff", width = 14, height = 10, units = "in", res = 300, compression = "lzw")
draw(ht1_all + ht2_all, ht_gap = unit(0.5, "cm"))
dev.off()


# incoming
ht1_in = netAnalysis_signalingRole_heatmap(object.list_female[[1]], pattern = "incoming", 
                                           signaling = pathway.union, title = names(object.list_female)[1], 
                                           width = 15, height = 17, color.heatmap = "GnBu")
ht2_in = netAnalysis_signalingRole_heatmap(object.list_female[[2]], pattern = "incoming", 
                                           signaling = pathway.union, title = names(object.list_female)[2],
                                           width = 15, height = 17, color.heatmap = "GnBu")

# Draw side-by-side

tiff("SignalingRole_Incoming_fwtko.tiff", width = 14, height = 10, units = "in", res = 300, compression = "lzw")
draw(ht1_in + ht2_in, ht_gap = unit(0.5, "cm"))
dev.off()

# outgoing

ht1_out = netAnalysis_signalingRole_heatmap(object.list_female[[1]], pattern = "outgoing", 
                                            signaling = pathway.union, title = names(object.list_female)[1], 
                                            width = 15, height = 17, color.heatmap = "OrRd")
ht2_out = netAnalysis_signalingRole_heatmap(object.list_female[[2]], pattern = "outgoing", 
                                            signaling = pathway.union, title = names(object.list_female)[2],
                                            width = 15, height = 17, color.heatmap = "OrRd")


tiff("SignalingRole_Outgoing_fwtko.tiff", width = 14, height = 10, units = "in", res = 300, compression = "lzw")
draw(ht1_out + ht2_out, ht_gap = unit(0.5, "cm"))
dev.off()


## 12. Identify dysfunctional signaling =======
##(A) Identify dysfunctional signaling by comparing the communication probabilities. 
## (i) Compare the communication probabilities mediated by L–R pairs from certain cell groups to other cell groups 
netVisual_bubble(cellchat_female, sources.use =c(1:9), targets.use = c(1:9), comparison = c(1, 2), angle.x = 45) 


## (ii) Identify the up-regulated (that is, increased) L–R pairs in the second dataset compared with the first dataset 

gg1 <- netVisual_bubble(cellchat_female, sources.use =c(1:9), targets.use = c(1:9), comparison = c(1, 2),
                        max.dataset = 2, title.name = "Increased signaling in MKO", angle.x = 45, remove.isolate = T) 

##(iii) Identify the down-regulated (i.e., decreased) L–R pairs in the second dataset compared with the first dataset 
gg2 <- netVisual_bubble(cellchat_female, sources.use =c(1:9), targets.use = c(1:9), comparison = c(1, 2),
                        max.dataset = 1, title.name = "Decreased signaling in MKO", angle.x = 45, remove.isolate = T)

gg1+gg2

# to access the L_R pairs shown in the bubble plot
signaling.FKO_increased <- gg1$data


## (B) Identify dysfunctional signaling by using differential expression analysis. 
##CellChat performs differential expression analysis between two biological conditions (that is, FKO and FWT) for each cell group, 
##and then obtains the up-regulated and downregulated interactions based on the fold change of ligands 
## in the sender cells and receptors in the receiver cells. Such analysis can be done as follows: 

##(i) Define a positive dataset (that is, the dataset with positive fold change against the other dataset) 
## and a variable name used for storing the results of differential expression analysis  

pos.dataset = "FKO" 
features.name = paste0(pos.dataset, ".merged")

## (ii) Perform differential expression analysis for each cell group  
cellchat_female <- identifyOverExpressedGenes(cellchat_female, group.dataset = "datasets", 
                                              pos.dataset = pos.dataset, features.name = features.name, 
                                              only.pos = FALSE, thresh.pc = 0.25, thresh.fc = 0.5, group.DE.combined = FALSE)  # To perform DEA between conditions by ignoring cell group information, users can set group.DE.combined = TRUE in identifyOverExpressedGenes for CellChat v2.1.1.






## (iv) Map the results of differential expression analysis onto the inferred cell–cell communications
##to easily subset the L–R pairs of interest  

net <- netMappingDEG(cellchat_female, features.name = features.name, variable.all = T) 

## (v) Extract the L–R pairs with upregulated ligands in FKO 
net.up <- subsetCommunication(cellchat_female, net = net, datasets = "FKO",
                              ligand.logFC = 0.25, receptor.logFC = NULL) 


##(vi) Extract the L–R pairs with upregulated ligands and upregulated recetptors in FWT, that is,downregulated in FKO
net.down <- subsetCommunication(cellchat_female, net = net, datasets = "FWT",ligand.logFC = -0.25, receptor.logFC = NULL)

## (vii) (Optional) Perform further deconvolution to obtain the individual signaling genes  ...done
gene.up <- extractGeneSubsetFromPair(net.up, cellchat_female)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat_female) 

## (viii) (Optional) Find all the significant outgoing/incoming/both signaling according to the customized features ...not done
## and cell groups of interest  
df <- findEnrichedSignaling(object.list_female[[2]], features = c("App", "Apoe", "Nrxn", "Notch"), 
                            idents = c("Endothelial cells", "Mural cells", "Astrocytes", "Microglia"), 
                            pattern ="outgoing")



# 13. Visualize the upregulated signaling events identified from the above Step 12B(v) =======
# and downregulated signaling events identified from the above Step 12B(vi) 
## using a bubble plot (option A), chord diagram (option B) or wordcloud (option C). 

##The bubble plot is useful to compare the interaction strengths between pairs of cell groups across multiple datasets in the same plot,
##the chord diagram is useful to show the interactions and the associated ligands/receptors in one dataset, 
##and the wordcloud is useful to highlight the ligands of the dysfunctional signaling in one dataset. 

##(A) Visualize dysfunctional signaling using a bubble plot 
##(i) Find all L–R pairs with upregulated signaling strength in the second dataset  
pairLR.use.up = net.up[, "interaction_name", drop = F] 


##(ii) Visualize the upregulated signaling in the second dataset  
gg1 <- netVisual_bubble(cellchat_female, pairLR.use = pairLR.use.up, sources.use = c(1, 2,8),
                        targets.use = c(1:10), comparison = c(1, 2), angle.x = 90, 
                        remove.isolate = T,title.name = paste0("Up-regulated signaling in ",
                                                               names(object.list_female)[2]))

##(iii) Find all L–R pairs with downregulated signaling strength in the second dataset 
pairLR.use.down = net.down[, "interaction_name", drop = F]


## (iv) Visualize the downregulated signaling in the second dataset 
gg2 <- netVisual_bubble(cellchat_female, pairLR.use = pairLR.use.down, 
                        sources.use = c(1, 2, 8), targets.use = c(1:10), comparison = c(1, 2), 
                        angle.x = 90, remove.isolate = T,title.name = paste0("Down-regulated signaling in ", 
                                                                             names(object.list_female)[2]))  

## (v) Visualize both the upregulated and downregulated signaling in the second dataset  
gg1 + gg2



# See which ligands/receptors are contributing in up vs down
head(net.up$interaction_name)
head(net.down$interaction_name)

# Check for overlap ...
intersect(net.up$interaction_name, net.down$interaction_name)
# Heatmap of interaction strength for overlapping L-R pairs
# First, define the overlapping pairs
overlap_pairs <- intersect(net.up$interaction_name, net.down$interaction_name)

# Heatmap for only overlapping L-R pairs
netVisual_heatmap(cellchat_female,
                  signaling = unique(overlap_pairs),
                  measure = "weight")


## (B) Visualize dysfunctional signaling using a chord diagram 
# (i) Visualize the upregulated signaling in the second dataset  

par(mfrow = c(1,2), xpd= T)
netVisual_chord_gene(object.list_female[[2]], sources.use = 2, 
                     targets.use = c(1:9), slot.name = 'netP', 
                     net = net.up, lab.cex = 0.8, small.gap = 3.5, 
                     title.name = paste0("Up-regulated signaling in ", names(object.list_female)[2])) 

# (ii) Visualize the downregulated signaling in the second dataset  
netVisual_chord_gene(object.list_female[[1]], sources.use = 2, 
                     targets.use = c(1:9), 
                     slot.name = 'netP', net = net.down, lab.cex = 0.8, 
                     small.gap = 3.5, title.name = paste0("Down-regulated signaling in ",
                                                          names(object.list_female)[2]))  


## (C) Visualize dysfunctional signaling using a wordcloud plot 
##(i) Visualize the enriched ligands in the second dataset  
library(wordcloud)
computeEnrichmentScore(net.up, species = 'mouse')  

##(ii) Visualize the enriched ligands in the first dataset  
computeEnrichmentScore(net.down, species = 'mouse')

# Visually compare inferred cell–cell communication networks ==
## (A) Visualize inferred cell–cell communication networks using circle plots  
## (i) Compute the maximum interaction strength of a signaling pathway across all datasets  
pathways.show <- c("NRXN")
weight.max <- getMaxWeight(object.list_female, slot.name = c("netP"), attribute = pathways.show)  

## (ii) Visually compare the inferred cell–cell communication network between different datasets 
par(mfrow = c(1,2), xpd=TRUE) 
for (i in 1:length(object.list_female)) { 
  netVisual_aggregate(object.list_female[[i]], signaling = pathways.show, layout = "circle",
                      edge.weight.max = weight.max[1], edge.width.max = 10,
                      signaling.name = paste(pathways.show, names(object.list_female)[i])) }




## (B) Visualize inferred cell–cell communication networks using heat map plots  
##(i) Generate a heat map plot of the inferred cell–cell communication network from each dataset  
pathways.show <- c("APP") 
par(mfrow = c(1,2), xpd=TRUE) 
ht <- list()
for (i in 1:length(object.list_female)) {
  ht[[i]] <- netVisual_heatmap(object.list_female[[i]], 
                               signaling = pathways.show, 
                               color.heatmap = "Reds",
                               title.name = paste(pathways.show, "signaling ",names(object.list_female)[i])) 
}  

## (ii) Compare the heat map plots side by side for different datasets  
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))

## 15. Plot the gene expression distribution of signaling genes related to L–R pairs or 
##signaling pathway using the Seurat wrapper function ‘plotGeneExpression’.

##(i) (Optional) Specify the order of the datasets to appear in the plot  
cellchat_female@meta$datasets = factor(cellchat_female@meta$datasets, levels = c("FWT", "FKO")) 
##(ii) Generate a violin plot to compare the gene expression distribution across different datasets 

plotGeneExpression(cellchat_female, signaling = "ApoE", 
                   split.by = "datasets", colors.ggplot = T, 
                   type = "violin") 


## 16. Export the merged CellChat object and the list of the two separate objects as .RData or .rds files.  

save(object.list_female, file = file.path(data_dir,"cellchat_object.list_NLGF_FWT_FKO.RData"))
save(cellchat_female, file = file.path(data_dir,"cellchat_merged_NLGF_FWT_FKO.RData"))



cellchat_fwtko <- cellchat_female
object.list_fwtko <- object.list_female








# Additional Code Blocks=========
## (A) Extract and Save Up/Downregulated LR Tables
# Save up/downregulated L-R pairs for further filtering
write.csv(net.up, file = "CellChat_FKO_vs_FWT_upregulated_LR.csv")
write.csv(net.down, file = "CellChat_FKO_vs_FWT_downregulated_LR.csv")

# Save contributing genes
write.csv(gene.up, file = "CellChat_FKO_vs_FWT_upregulated_genes.csv")
write.csv(gene.down, file = "CellChat_FKO_vs_FWT_downregulated_genes.csv")




library(CellChat)
library(patchwork)
library(ggplot2)

# Your AD + ERβ candidate pathways
pathways.AD <- c("APP", "ApoE", "TGFb", "VEGF", "PDGF", 
                 "NOTCH", "CCL", "CSF", "NRXN", "PSAP")


# 1. Rank all pathways by information flow ==================================

rank.all <- rankNet(cellchat_female, mode = "comparison", stacked = TRUE, do.stat = TRUE)
ggsave("Main_Figure_Pathway_Ranking.tiff", plot = rank.all,
       width = 16, height = 12, units = "cm", dpi = 300)

# Export ranked table
res <- rankNet(cellchat_female, mode = "comparison", do.stat = TRUE, return.data = TRUE)

df.rank <- res$signaling.contribution
str(df.rank)
write.csv(df.rank, "Pathway_InfoFlow_Ranking_female.csv", row.names = FALSE)



# 3. Heatmap for vascular pathways (VEGF, PDGF) ==================================
p.heat <- netVisual_heatmap(cellchat_female, signaling = c("VEGF","PDGF"))
ggsave("Main_Figure_VEGF_PDGF_heatmap.tiff", plot = p.heat,
       width = 20, height = 18, units = "cm", dpi = 300)


# 7. Export all LR pair tables for reproducibility ==================================
write.csv(cellchat_female@netP$FWT$pathways, "FWT_All_Pathway_Scores.csv")
write.csv(cellchat_female@netP$FKO$pathways, "FKO_All_Pathway_Scores.csv")

write.csv(cellchat_female@net$FWT$prob, "FWT_All_LRpairs_Prob.csv")
write.csv(cellchat_female@net$FKO$prob, "FKO_All_LRpairs_Prob.csv")


write.csv(cellchat_female@net$FWT$weight, "FWT_All_LRpairs_Weight.csv")
write.csv(cellchat_female@net$FKO$weight, "FKO_All_LRpairs_Weight.csv")










