
## Astrocyte preprocessing and state assignment
##
## Steps:
##   1.  QC safeguard (no additional filtering after subsetting)
##   2.  Normalization, variable features, scaling (regress % mt)
##   3.  PCA with automatic PC selection
##   4.  Initial clustering + UMAP, save v1 (checkpoint)
##   5.  FindAllMarkers, identify and remove contaminants
##       (cluster 3 = neurons, cluster 6 = ependymal, cluster 7 = oligo)
##   6.  Re-process clean cells
##   7.  Harmony integration, FindNeighbors, FindClusters (res 0.2),
##       UMAP on harmony embedding
##   8.  Reactivity scores per cell with UCell (Andreatta & Carmona 2021):
##         DAA markers, Habib et al. 2020 (Extended Data Fig. 4c)
##         pan-reactive genes, Liddelow et al. 2017 (Fig. 1a)
##       plus Habib Gfap-high / Gfap-low sets and pan-astrocyte identity genes
##   9.  Resolution sweep (0.1-1.0) on the Harmony embedding: clustree,
##       mean silhouette width, reactivity z-score of the top cluster
##  10.  State assignment at resolution 0.2: a cluster is reactive when its mean
##       reactivity score exceeds that of all other astrocytes by > 0.5 SD
##       (one-sided Wilcoxon, BH-adjusted P < 0.05); other clusters are homeostatic.
##       Per-cell cross-check with a two-component Gaussian mixture.
##  11.  Match of each cluster to the Habib et al. 2020 states; cluster markers;
##       state proportions per group (descriptive)
##  12.  Save app_astro6m_v2.RData (columns astro_cluster_v2, astro_state_v2)
##
## Input:  data/app_astro6m.RData  (astrocyte subset, script 06)
## Output: data/app_astro6m_v2.RData  (used by 13_astrocyte_DEGs_and_figures.R and 17)
##         figures/SupplFig_S1_QC_ViolinPlots.pdf
##         figures/SupplFig_S2_Contaminants_PreRemoval.pdf
##         figures/SupplFig_S3_AstroMarkers_PostRemoval.pdf
##         states/  (state-assignment tables and plots)
##
## Packages: UCell, clustree, mclust, cluster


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
library(tidyverse)
library(UCell)
library(clustree)
library(mclust)
options(scipen = 0)
if ("package:plyr" %in% search()) detach("package:plyr", unload = TRUE)  # plyr masks dplyr verbs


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

## 8-11. Astrocyte states (cluster level) =========
set.seed(1234)
out_dir <- "states"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
DefaultAssay(app_astro6m) <- "RNA"
app_astro6m <- JoinLayers(app_astro6m)
pcs_use <- 1:10                                       # PCs of the Harmony embedding above

g <- as.character(app_astro6m$group)
app_astro6m$sex      <- ifelse(substr(g,1,1)=="M","Male","Female")
app_astro6m$genotype <- ifelse(grepl("KO", g),"AppNLGF_Esr2KO","AppNLGF")
grp_levels <- intersect(c("MWT","MKO","FWT","FKO","M_WT","M_KO","F_WT","F_KO"), unique(g))
app_astro6m$group <- factor(g, levels = grp_levels)

save_pdf <- function(p, f, w=7, h=5) ggsave(file.path(out_dir, f), p, width=w, height=h)
present  <- function(v) { v2 <- v[v %in% rownames(app_astro6m)]
  if (length(setdiff(v, v2))) message("  missing: ", paste(setdiff(v, v2), collapse=", ")); v2 }

## 8. Reactivity scores (UCell) ===================================================
# Habib et al. 2020 Nat Neurosci 23:701, Extended Data Fig. 4c
#   DAA       : Ggta1, Gsn, Osmr, Vim, Serpina3n, Ctsb, Gfap
#   Gfap-high : Fabp7, Slc38a1, Myoc, Aqp4, Id1, Id3, Gfap
#   Gfap-low  : Mfge8, Slc7a10, Luzp2
# Extended Data Fig. 4j: DAA Csmd1, C4b; Gfap-high Sparcl1
sig_DAA      <- present(c("Ggta1","Gsn","Osmr","Vim","Serpina3n","Ctsb","Gfap"))
sig_GFAPHIGH <- present(c("Fabp7","Slc38a1","Myoc","Aqp4","Id1","Id3","Gfap"))
sig_GFAPLOW  <- present(c("Mfge8","Slc7a10","Luzp2"))
# state-specific subsets (shared Gfap removed) to separate DAA from Gfap-high
sig_DAA_spec      <- present(c("Ggta1","Gsn","Osmr","Vim","Serpina3n","Ctsb","C4b","Csmd1"))
sig_GFAPHIGH_spec <- present(c("Fabp7","Slc38a1","Myoc","Aqp4","Id1","Id3","Sparcl1"))
# Pan-reactive genes, Liddelow et al. 2017 Nature 541:481, Fig. 1a
sig_PAN <- present(c("Lcn2","Steap4","S1pr3","Timp1","Hspb1","Cxcl10","Cd44",
                     "Osmr","Cp","Serpina3n","Aspg","Vim","Gfap"))
# Pan-astrocyte identity (expected to be uniform across astrocyte clusters)
sig_IDENT <- present(c("Aldh1l1","Slc1a2","Slc1a3","Glul","Aqp4","Kcnj10"))

app_astro6m <- AddModuleScore_UCell(app_astro6m,
                 features = list(DAA = sig_DAA, PanReactive = sig_PAN, AstroIdentity = sig_IDENT,
                                 GfapHigh = sig_GFAPHIGH, GfapLow = sig_GFAPLOW,
                                 DAAspec = sig_DAA_spec, GfapHighSpec = sig_GFAPHIGH_spec))
app_astro6m$Reactivity <- rowMeans(cbind(app_astro6m$DAA_UCell, app_astro6m$PanReactive_UCell))

p_sc <- FeaturePlot(app_astro6m, c("DAA_UCell","PanReactive_UCell","AstroIdentity_UCell","Reactivity"),
                    reduction = "umap.harmony", ncol = 4, order = TRUE)
save_pdf(p_sc, "astro_UCell_scores_umap.pdf", 16, 4)

## 9. Resolution sweep on the Harmony embedding ===================================
app_astro6m <- FindNeighbors(app_astro6m, reduction = "harmony", dims = pcs_use, verbose = FALSE)
res_vec <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0)
app_astro6m <- FindClusters(app_astro6m, resolution = res_vec, verbose = FALSE)
res_cols <- paste0("RNA_snn_res.", res_vec)

p_tree <- clustree(app_astro6m, prefix = "RNA_snn_res.",
                   node_colour = "Reactivity", node_colour_aggr = "mean")
save_pdf(p_tree, "astro_clustree_reactivity.pdf", 9, 9)

emb <- Embeddings(app_astro6m, "harmony")[, pcs_use]
dmat <- dist(emb)
sil_tbl <- map_dfr(res_cols, function(rc) {
  cl <- as.integer(as.factor(app_astro6m[[rc, drop=TRUE]]))
  if (length(unique(cl)) < 2) return(tibble(resolution=rc, n_clusters=1, mean_silhouette=NA))
  s <- silhouette(cl, dmat)
  tibble(resolution = rc, n_clusters = length(unique(cl)), mean_silhouette = mean(s[, "sil_width"]))
})
write_csv(sil_tbl, file.path(out_dir, "astro_resolution_silhouette.csv")); print(sil_tbl)

# reactivity z-score of the most reactive cluster at each resolution
sep_tbl <- map_dfr(res_cols, function(rc) {
  m <- app_astro6m@meta.data %>% dplyr::group_by(cl = .data[[rc]]) %>%
    dplyr::summarise(mean_R = mean(Reactivity), n = n(), .groups = "drop")
  z <- (m$mean_R - mean(app_astro6m$Reactivity)) / sd(app_astro6m$Reactivity)
  tibble(resolution = rc, top_cluster = as.character(m$cl[which.max(z)]),
         top_cluster_n = m$n[which.max(z)], top_cluster_z = max(z))
})
write_csv(sep_tbl, file.path(out_dir, "astro_resolution_reactive_separation.csv")); print(sep_tbl)

## 10. State assignment at the cluster level =======================================
chosen_res <- "RNA_snn_res.0.2"
app_astro6m$astro_cluster_v2 <- app_astro6m[[chosen_res, drop = TRUE]]

clus_tbl <- app_astro6m@meta.data %>% dplyr::group_by(cluster = astro_cluster_v2) %>%
  dplyr::summarise(n = n(), mean_DAA = mean(DAA_UCell), mean_Pan = mean(PanReactive_UCell),
            mean_Ident = mean(AstroIdentity_UCell), mean_R = mean(Reactivity), .groups="drop")
clus_tbl$p_vs_rest <- sapply(clus_tbl$cluster, function(k) {
  x <- app_astro6m$Reactivity[app_astro6m$astro_cluster_v2 == k]
  y <- app_astro6m$Reactivity[app_astro6m$astro_cluster_v2 != k]
  wilcox.test(x, y, alternative = "greater")$p.value })
clus_tbl <- clus_tbl %>%
  dplyr::mutate(p_adj = p.adjust(p_vs_rest, "BH"),
         z_R   = (mean_R - mean(app_astro6m$Reactivity)) / sd(app_astro6m$Reactivity),
         reactive_cluster = p_adj < 0.05 & z_R > 0.5)
write_csv(clus_tbl, file.path(out_dir, "astro_cluster_reactivity_summary.csv")); print(clus_tbl)

react_clusters <- as.character(clus_tbl$cluster[clus_tbl$reactive_cluster])
message("Reactive cluster(s) at ", chosen_res, ": ", paste(react_clusters, collapse = ", "))
app_astro6m$astro_state_v2 <- factor(ifelse(app_astro6m$astro_cluster_v2 %in% react_clusters,
                                            "Reactive", "Homeostatic"),
                                     levels = c("Homeostatic","Reactive"))

# Per-cell cross-check: two-component Gaussian mixture on the reactivity score ====
gmm <- Mclust(app_astro6m$Reactivity, G = 2, verbose = FALSE)
hi  <- which.max(gmm$parameters$mean)
app_astro6m$astro_state_gmm <- factor(ifelse(gmm$classification == hi, "Reactive","Homeostatic"),
                                      levels = c("Homeostatic","Reactive"))
conc <- tibble(comparison = "GMM per-cell vs cluster-based",
               ARI = adjustedRandIndex(app_astro6m$astro_state_gmm, app_astro6m$astro_state_v2))
write_csv(conc, file.path(out_dir, "astro_state_concordance_ARI.csv")); print(conc)

## 11. Match to the Habib et al. 2020 states (DAA, Gfap-high, Gfap-low) =========
z_all <- function(v) (v - mean(v)) / sd(v)
st_cols <- c("DAA_UCell","GfapHigh_UCell","GfapLow_UCell","DAAspec_UCell","GfapHighSpec_UCell","PanReactive_UCell")
for (cc in st_cols) app_astro6m[[paste0(cc, "_z")]] <- z_all(app_astro6m[[cc, drop = TRUE]])
habib_tbl <- app_astro6m@meta.data %>% dplyr::group_by(cluster = astro_cluster_v2) %>%
  dplyr::summarise(n = dplyr::n(), dplyr::across(dplyr::all_of(paste0(st_cols, "_z")), mean), .groups = "drop") %>%
  dplyr::mutate(best_match = c("DAA","Gfap-high","Gfap-low")[apply(cbind(DAAspec_UCell_z, GfapHighSpec_UCell_z, GfapLow_UCell_z), 1, which.max)])
write_csv(habib_tbl, file.path(out_dir, "astro_cluster_vs_Habib2020_states.csv")); print(habib_tbl, width = Inf)

habib_grp <- app_astro6m@meta.data %>% dplyr::group_by(cluster = astro_cluster_v2, group) %>%
  dplyr::summarise(n = dplyr::n(), DAAspec_z = mean(DAAspec_UCell_z), GfapHighSpec_z = mean(GfapHighSpec_UCell_z),
                   GfapLow_z = mean(GfapLow_UCell_z), .groups = "drop")
write_csv(habib_grp, file.path(out_dir, "astro_cluster_vs_Habib2020_states_by_group.csv")); print(habib_grp, n = Inf)

habib_genes <- unique(c(sig_DAA_spec, sig_GFAPHIGH_spec, sig_GFAPLOW, "Gfap", "Cd9", "Cd44"))
p_habib <- DotPlot(app_astro6m, features = habib_genes, group.by = "astro_cluster_v2") + RotatedAxis() +
  labs(x = NULL, y = "Cluster", title = "Habib et al. 2020 state markers (DAA | Gfap-high | Gfap-low)")
save_pdf(p_habib, "astro_cluster_Habib2020_markers_dotplot.pdf", 12, 3.5)
p_habib_v <- VlnPlot(app_astro6m, c("DAAspec_UCell","GfapHighSpec_UCell","GfapLow_UCell"),
                     group.by = "astro_cluster_v2", split.by = "genotype", pt.size = 0, ncol = 3)
save_pdf(p_habib_v, "astro_cluster_Habib2020_scores_by_genotype.pdf", 13, 4)

# cluster markers
Idents(app_astro6m) <- "astro_cluster_v2"
mk <- FindAllMarkers(app_astro6m, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, verbose = FALSE)
write_csv(mk, file.path(out_dir, "astro_cluster_v2_markers.csv"))

p_states <- (DimPlot(app_astro6m, reduction="umap.harmony", group.by="astro_cluster_v2", label=TRUE) + ggtitle(paste("Clusters", chosen_res))) |
            (DimPlot(app_astro6m, reduction="umap.harmony", group.by="astro_state_v2") + ggtitle("Cluster-based state")) |
            (DimPlot(app_astro6m, reduction="umap.harmony", group.by="astro_state_gmm") + ggtitle("Per-cell GMM state"))
save_pdf(p_states, "astro_states_v2_umap.pdf", 16, 4.5)

p_vln <- VlnPlot(app_astro6m, c("DAA_UCell","PanReactive_UCell","AstroIdentity_UCell"),
                 group.by = "astro_cluster_v2", pt.size = 0, ncol = 3)
save_pdf(p_vln, "astro_scores_by_cluster_v2.pdf", 13, 4)

# State proportions per group ===================================================
# One pooled library per group (3 mice): proportions are descriptive, no intervals or tests.
prop_tbl <- app_astro6m@meta.data %>% dplyr::count(group, sex, genotype, astro_state_v2) %>%
  dplyr::group_by(group) %>% dplyr::mutate(total = sum(n)) %>% dplyr::ungroup() %>%
  dplyr::mutate(prop = n / total)
write_csv(prop_tbl, file.path(out_dir, "astro_state_proportions_v2.csv")); print(prop_tbl)

p_4c <- ggplot(prop_tbl, aes(group, prop, fill = genotype)) +
  geom_col(width = 0.7) + geom_text(aes(label = n), vjust = -0.3, size = 3) +
  facet_wrap(~astro_state_v2, scales = "free_y") +
  scale_y_continuous(labels = scales::percent) +
  theme_classic(base_size = 10) + labs(x = NULL, y = "% of astrocytes", fill = NULL,
       title = "Astrocyte state proportions by group")
save_pdf(p_4c, "astro_state_proportions_v2.pdf", 7, 3.5)

p_ga <- VlnPlot(app_astro6m, features = present(c("Gfap","Apoe")), group.by = "group",
                split.by = "astro_state_v2", pt.size = 0, ncol = 2)
save_pdf(p_ga, "astro_Gfap_Apoe_by_state_group.pdf", 10, 4)

## 12. Save analysis-ready object =========
save(app_astro6m, file = file.path(data_dir, "app_astro6m_v2.RData"))
message("Done. app_astro6m_v2.RData saved.")
