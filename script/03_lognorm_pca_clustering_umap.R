############################################################
## 03 - LogNormalize + HVGs + PCA + clustering + UMAP
##
## Input:
##  - data/filt_seu_dblt_filt_mtx.RDS  (consensus singlets)
##
## Output:
##  - data/lognorm_filtmtx.RData
##  - figures/variablefeatureplot.png
############################################################

# 0) Options ===============================================
options(future.globals.maxSize = 1000 * 1024^2)  # 1 GB (for future-based steps, if used later)

# 1) Housekeeping ==========================================
rm(list = ls(all.names = TRUE))
gc()
options(stringsAsFactors = FALSE, scipen = 999, dplyr.summarise.inform = FALSE)
set.seed(1)

# 2) Libraries =============================================
library(tidyverse)
library(Seurat)
library(patchwork)
library(cluster)

# 3) Paths ==================================================
setwd("~/Downloads/scRNA/mHPC_6m_2025")
working_dir <- getwd()

figures_dir <- file.path(working_dir, "figures")
data_dir    <- file.path(working_dir, "data")

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(data_dir,    showWarnings = FALSE, recursive = TRUE)

# 4) Load input object =====================================
app_filtered <- readRDS(file.path(data_dir, "filt_seu_dblt_filt_mtx.RDS"))
app_filtered
# 20948 features across 35703 samples

# Seurat v5 safety: collapse multiple layers into a single layer
# (avoids errors in downstream functions that assume single layers)
if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  DefaultAssay(app_filtered) <- "RNA"
  app_filtered <- JoinLayers(app_filtered)
}

# 5) (Optional) Filter technical genes =====================
# NOTE: Not common to do (Don't do).
FILTER_TECH_GENES <- FALSE

if (FILTER_TECH_GENES) {
  app_filtered <- app_filtered[!grepl("Malat1", rownames(app_filtered)), ]
  app_filtered <- app_filtered[!grepl("^mt-", rownames(app_filtered)), ]
  app_filtered <- app_filtered[!grepl("^Rp[sl]", rownames(app_filtered)), ]
  app_filtered <- app_filtered[!grepl("^Hb[^(p)]", rownames(app_filtered)), ]
  app_filtered <- app_filtered[!grepl("^Ndu", rownames(app_filtered)), ]
  app_filtered <- app_filtered[!grepl("^Cox", rownames(app_filtered)), ]
  app_filtered <- app_filtered[!grepl("^Uqcr[1-10]", rownames(app_filtered)), ]
}

# 6) Normalization =========================================
# normalize gene expression in each cell/ total and then *scale factor and then log transform the results
app_filtered <- NormalizeData(
  app_filtered,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)


# 7) Highly variable features ==============================
app_filtered <- FindVariableFeatures(
  app_filtered,
  selection.method = "vst",
  nfeatures = 2000
)

# Identifying the 10 most highly variable genes 
top10_var <- head(VariableFeatures(app_filtered), 10)
top10_var

# Variable feature plot  with and without labels 
plot_var1 <- VariableFeaturePlot(app_filtered)
plot_var2 <- LabelPoints(plot = plot_var1, points = top10_var, repel = FALSE, xnudge = 0, ynudge = 0) ## it doesn't work with repel = TRUE 

png(file.path(figures_dir, "variablefeatureplot.png"), width = 1200, height = 900, res = 150)
print(plot_var1 + plot_var2)
dev.off()

Idents(app_filtered) <- "group"
VlnPlot(app_filtered, features = top10_var, ncol = 5)


# 8) Scaling ===============================================
# linear transformation of each gene 
# Default ScaleData() uses VariableFeatures(app_filtered)
app_filtered <- ScaleData(app_filtered) # # 2000 identified variable features


# we can run it on all variable features if it is small dataset
#all.genes <- rownames(app_filtered)
#app_filtered <- ScaleData(app_filtered, features = all.genes) # it gives vector memory exhausted for all genes

# app_filtered@assays[["RNA"]]@layers$scale.data # to check if it has been scaled!
if (interactive()) View(app_filtered@commands) # here we can check if all commands are done!


# 9) PCA ====================================================
# Linear dimensional reduction
# bring the data to the first few principal components
app_filtered <- RunPCA(app_filtered)

# deafualt settings: app_filtered <-  RunPCA (app_filtered, npcs = 50,
#                          features = VariableFeatures(app_filtered,
#                          ndims.print = 1:5, nfeatures.print = 30)

print(app_filtered[["pca"]], dims = 1:5, nfeatures = 5)

DimPlot(app_filtered, reduction = "pca", dims = c(1, 2))
DimPlot(app_filtered, reduction = "pca", dims = c(1, 10))
DimPlot(app_filtered, reduction = "pca", dims = c(1, 20))

DimHeatmap(app_filtered, dims = 1, cells = 500, balanced = TRUE)
VizDimLoadings(app_filtered, dims = 1:2, reduction = "pca")

## determine the dimensionality of the data
# choose only statistically significant PC which capture the majority of the signal
## in the downstream analysis

ElbowPlot(app_filtered)
ElbowPlot(app_filtered, ndims = 50, reduction = "pca")
# 12 PC but I will use all 20


# 10) Quantitative PC selection =============================
#Do not choose the number of cluster manually from the Elbow plot, but use the following automated approach:
# https://hbctraining.github.io/scRNA-seq/lessons/elbow_plot_metric.html#:~:text=View%20on%20GitHub-,Elbow%20plot%3A%20quantitative%20approach,the%20majority%20of%20the%20variation.
#"A more quantitative approach may be a bit more reliable.
# We can calculate where the principal components start to elbow by taking the larger value of:
#The point where the principal components only contribute 5% of standard deviation and the principal components 
#cumulatively contribute 90% of the standard deviation.
#The point where the percent change in variation between the consecutive PCs is less than 0.1%.
#We will start by calculating the first metric:"

# Determine percent of variation associated with each PC
pct <- app_filtered[["pca"]]@stdev / sum(app_filtered[["pca"]]@stdev) * 100

# Calculate cumulative percents for each PC
cumu <- cumsum(pct)

# Determine which PC exhibits cumulative percent greater than 90% and % variation associated with the PC as less than 5
co1 <- which(cumu > 90 & pct < 5)[1]

co1
# 41

#The first metric returns PC41 as the PC matching these requirements. 
#Lets check the second metric, which identifies the PC where the percent change in variation between consecutive PCs is less than 0.1%:

# Determine the difference between variation of PC and subsequent PC
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1

# last point where change of % of variation is more than 0.1%.
co2
#12

#This second metric returns PC21. Usually, we would choose the minimum of these two metrics as the PCs covering the majority of the variation in the data.
# Minimum of the two calculations
pcs <- min(co1, co2)

pcs
# 12

# Create a dataframe with values
plot_df <- data.frame(pct = pct, cumu = cumu, rank = 1:length(pct))

# Elbow plot to visualize 
ggplot(plot_df, aes(cumu, pct, label = rank, color = rank > pcs)) + 
  geom_text() + 
  geom_vline(xintercept = 90, color = "grey") + 
  geom_hline(yintercept = min(pct[pct > 5]), color = "grey") +
  theme_bw()



# 11) Clustering ===========================================
# # graph based clustering 
# dims = 1:20 explicitly 
app_filtered <- FindNeighbors(app_filtered, dims = 1:20)  # cells of similar features expression pattern

app_filtered <- FindClusters(
  app_filtered,
  resolution = c(0.1, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1)
)
# try different resolution to check for better res and number for clusters

DimPlot(app_filtered, group.by = "RNA_snn_res.0.3", label = TRUE)

# 12) Optional silhouette width scan (slow) =======================
# Make silhoutte plots at different clustering resolutions (of seurat) to identify best cluster number/size

RUN_SILHOUETTE_SCAN <- T # set to F if you wanna ignore!

if (RUN_SILHOUETTE_SCAN) {
  
  reduction <- "pca"
  dims <- 1:pcs
  dist.matrix <- dist(x = Embeddings(object = app_filtered[[reduction]])[, dims])
  
  resolution <- c(0.05, 0.06, 0.07, 0.08, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)
  #resolution <- c(0.001, 0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.1, 0.2, 0.3, 0.4, 0.5)
  silhoutte_width <- data.frame()
  
  for (i in 1:length(resolution)) {
    print(resolution[i])
    app_filtered <- FindClusters(app_filtered, resolution = resolution[i])
    clusters <- eval(parse(text = paste0("app_filtered$RNA_snn_res.",resolution[i])))
    sil <- silhouette(x = as.numeric(x = as.factor(x = clusters)), dist = dist.matrix)
    
    if(length(table(clusters)) < 2)
      next
    
    print(mean(sil[, "sil_width"])) # 0.5256185
    result <- cbind(resolution[i], length(unique(clusters)), mean(sil[, "sil_width"]))
    colnames(result) <- c("resolution", "clusters", "sil_width")
    silhoutte_width <- rbind(silhoutte_width, result)
  }
  # it takes so long to run!
  
  silhoutte_width
}

# best resolution 
# NOTE: Best result are at "0.3" resolution: 16 clusters with avg. sil_width = 0.21 (highest)
bestres <- 0.3
app_filtered <- FindClusters(app_filtered, resolution = bestres)

table(app_filtered$seurat_clusters)
head(Idents(app_filtered), 5)
head(app_filtered@meta.data$group)

# 13) UMAP ==================================================
#### Run non linear dimensional reduction (UMAP/tSNE) 
# pcs no is 21 so we can go with 21 or 25
# dims = 1:25 
app_filtered <- RunUMAP(app_filtered, dims = 1:25)
Idents(app_filtered) <- "seurat_clusters"


DimPlot(app_filtered, reduction = "umap", label = TRUE, repel = TRUE, pt.size = 0.5)
DimPlot(app_filtered, reduction = "umap", label = TRUE, label.size = 0, split.by = "group", pt.size = 0.5)

DimPlot(app_filtered, reduction = "umap", group.by = "group")
# visualize the clusters by sex or genotype
clusters_merged <- DimPlot(app_filtered, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
group_merged    <- DimPlot(app_filtered, reduction = "umap", group.by = "group")
sex_merged      <- DimPlot(app_filtered, reduction = "umap", group.by = "sex")
genotype_merged <- DimPlot(app_filtered, reduction = "umap", group.by = "genotype")

p_batch <- sex_merged | clusters_merged / group_merged | genotype_merged
p_batch

# 14) Save ==================================================
save(app_filtered, file = file.path(data_dir, "lognorm_filtmtx.RData"))




