############################################################
## 05 - Cluster annotation (SingleR + ScType + manual labels)
##
## Input:
##  - data/lognorm_filtmtx.RData   (contains app_filtered)
##
## Output (files written in this script):
##  - figures/Dimplot_SCtype_cluster_labelling.png
##  - figures/Heatmap_top_marker_genes_cell.tiff
##  - figures/umap_cell_type.tiff
##  - data/lognorm_filtmtx.RData   (updated metadata: singleR.labels, sctype, sctype_classification, cell_type, cell_type2, cell_type_short)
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
DefaultAssay(app_filtered) <- "RNA"

# Seurat v5: join layers once to avoid multi-layer extraction issues
if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  app_filtered <- JoinLayers(app_filtered)
}

# 4) SingleR annotation ====================================
# Reference based automatic cell annotation
# 4.1 Load reference
singleR_ref <- celldex::MouseRNAseqData()
colData(singleR_ref)
# check the data befor starting annotatoion
View(as.data.frame(colData(singleR_ref)))

# 4.2 Extract counts matrix from Seurat (v5-safe)
app_filtered_counts <- LayerData(app_filtered, assay = "RNA", layer = "counts")

# 4.3 Run SingleR
pred_singleR <- SingleR(
  test = app_filtered_counts,
  ref = singleR_ref,
  labels = singleR_ref$label.main
)

pred_singleR

# 4.4 Store labels in Seurat metadata (cell-name aligned)
# SingleR returns a DataFrame with rownames = cell IDs (colnames of test matrix)
app_filtered$singleR.labels <- pred_singleR$labels[match(colnames(app_filtered), rownames(pred_singleR))]

Idents(app_filtered) <- "singleR.labels"

# 4.5 Minimal key visualization 
p_singleR <- DimPlot(
  app_filtered,
  reduction = "umap.harmony",
  group.by = "singleR.labels",
  label = TRUE,
  label.size = 4,
  repel = TRUE,
  , pt.size = 0.3
) + theme(legend.position = "none") + ggtitle("SingleR Annotation")

p_seurat <- DimPlot(
  app_filtered,
  reduction = "umap.harmony",
  group.by = "seurat_clusters",
  label = TRUE,
  label.size = 4,
  repel = TRUE,
  pt.size = 0.3
) + ggtitle("Seurat Clusters")

p_singleR | p_seurat

# Optional: split-by group view 
DimPlot(app_filtered, reduction = "umap.harmony", group.by = "singleR.labels", split.by = "group") +
  theme(legend.position = "bottom")

# 5) Marker sanity checks ==================
FeaturePlot(
  app_filtered,
  features = c("Hexb", "P2ry12", "Cx3cr1", "C1qa", "Gfap", "Aldh1l1", "Cldn5"),
  reduction = "umap.harmony"
)


# 6) Cluster markers (FindAllMarkers) ======================
# Ensure identities are clusters for marker calling
# load data
# load(file.path(data_dir, "lognorm_filtmtx.RData"))

app_filtered <- JoinLayers(app_filtered)
DefaultAssay(app_filtered) <- "RNA"
Idents(app_filtered) <- "seurat_clusters"

cluster_markers <- FindAllMarkers(
  app_filtered,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

#writexl::write_xlsx(cluster_markers, path = file.path(data_dir, "cluster_markers.xlsx"))

table(cluster_markers$cluster)
# Top markers per cluster
top10 <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC) %>% print(n = 100)
#write.csv(as.data.frame(top10), file = file.path(data_dir,"cluster_markers_top10.txt"), quote=F)

top4 <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(n = 4, order_by = avg_log2FC)

# Use genes that exist in the object
gene_panel_intersect <- intersect(top10$gene, rownames(app_filtered))
length(gene_panel_intersect)


# Scale (needed for DoHeatmap) 
app_filtered <- ScaleData(app_filtered) # a lot of genes dropped so best way to scale genes in the intersect
app_filtered <- ScaleData(app_filtered, features = gene_panel_intersect)


# Heatmap export 
# Down-sample the cells because with all cells, heatmap does not work
# https://github.com/satijalab/seurat/issues/2724

tiff(
  filename = file.path(figures_dir, "Heatmap_top_marker_genes_cell.tiff"),
  width = 22, height = 12, units = "in", res = 300
)
print(
  DoHeatmap(subset(app_filtered, downsample = 100),
            features = gene_panel_intersect,
            assay = "RNA") +
    theme(legend.position = "none") +
    ggtitle("Top Marker Genes per Cluster") +
    scale_fill_viridis_c(option = "magma") +
    theme(plot.title = element_text(size = 20, face = "bold"))
)
dev.off()

# 7) ScType (default DB) ===================================
# Automated cell-type mapping and annotation  ScTypefrom https://github.com/IanevskiAleksandr/sc-type
  # Verify Cluster annotation based on cluster marker genes
  # Aim: Manually go through marker genes and find in which cell they are uniquely expressed and then label the cell types accordingly.
  # http://bio-bigdata.hrbmu.edu.cn/CellMarker/index.jsp
  # https://panglaodb.se/markers.html
  # http://mousebrain.org/adolescent/celltypes.html

###  After running FindMarkers for each cluster compared to the others 
## I will compare those markers with Known markers databases and prepare customized marker list to be used by ScType

# Load ScType functions  (default db_from their tutorial) ----sctype ----
# load gene set preparation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
# load cell type annotation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")

db_url  <- "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_full.xlsx"
tissue  <- "Brain" # e.g. Immune system,Pancreas,Liver,Eye,Kidney,Brain,Lung,Adrenal,Heart,Intestine,Muscle,Placenta,Spleen,Stomach,Thymus 

gs_list <- gene_sets_prepare(db_url, tissue)

# check Seurat object version (scRNA-seq matrix extracted differently in Seurat v4/v5)
seurat_package_v5 <- isFALSE('counts' %in% names(attributes(app_filtered[["RNA"]])))
# print(sprintf("Seurat object %s is used", ifelse(seurat_package_v5, "v5", "v4")))

# Seurat v5 detection (consistent variable)
seurat_is_v5 <- !("counts" %in% names(attributes(app_filtered[["RNA"]])))

scRNAseqData_scaled <- if (seurat_is_v5) {
  as.matrix(app_filtered[["RNA"]]$scale.data)
} else {
  as.matrix(app_filtered[["RNA"]]@scale.data)
}

es.max <- sctype_score(
  scRNAseqData = scRNAseqData_scaled,
  scaled = TRUE,
  gs  = gs_list$gs_positive,
  gs2 = gs_list$gs_negative
)

# NOTE: scRNAseqData parameter should correspond to your input scRNA-seq matrix. For raw (unscaled) count matrix set scaled = FALSE
# When using Seurat, we use "RNA" slot with 'scale.data' by default. Please change "RNA" to "SCT" for sctransform-normalized data,
# or to "integrated" for joint dataset analysis. To apply sctype with unscaled data, use e.g. pbmc[["RNA"]]$counts or pbmc[["RNA"]]@counts, with scaled set to FALSE.


# merge by cluster
cL_results <- do.call("rbind", lapply(unique(app_filtered$seurat_clusters), function(cl) {
  cells_cl <- rownames(app_filtered@meta.data[app_filtered$seurat_clusters == cl, , drop = FALSE])
  es.max.cl <- sort(rowSums(es.max[, cells_cl, drop = FALSE]), decreasing = !0)
  head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl,
                  ncells = sum(app_filtered$seurat_clusters == cl)), 10)
}))

sctype_scores <- cL_results %>% group_by(cluster) %>% top_n(n = 1, wt = scores)

# set low-confident (low ScType score) clusters to "unknown"
sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells/4] <- "Unknown"
print(sctype_scores[,1:3])


app_filtered$sctype <- ""
for (j in unique(sctype_scores$cluster)) {
  cl_type <- sctype_scores[sctype_scores$cluster == j, ]
  app_filtered$sctype[app_filtered$seurat_clusters == j] <- as.character(cl_type$type[1])
}

DimPlot(app_filtered, reduction = "umap.harmony", label = TRUE, repel = TRUE, group.by = "sctype")
DimPlot(app_filtered, reduction = "umap.harmony", label = TRUE, repel = TRUE, group.by = "sctype", split.by = "group")


# 8) ScType (custom DB) ====================================
db_custom <- file.path("~/Downloads/scRNA/Markers", "custom_ScTypeDB_full4.xlsx")
gs_list_custom <- gene_sets_prepare(db_custom, tissue)

scRNAseqData_scaled_custom <- if (seurat_is_v5) {
  as.matrix(app_filtered[["RNA"]]$scale.data)
} else {
  as.matrix(app_filtered[["RNA"]]@scale.data)
}

es.max_custom <- sctype_score(
  scRNAseqData = scRNAseqData_scaled_custom,
  scaled = TRUE,
  gs  = gs_list_custom$gs_positive,
  gs2 = gs_list_custom$gs_negative
)

cL_results_custom <- do.call("rbind", lapply(unique(app_filtered$seurat_clusters), function(cl) {
  cells_cl <- rownames(app_filtered@meta.data[app_filtered$seurat_clusters == cl, , drop = FALSE])
  es.max.cl <- sort(rowSums(es.max_custom[, cells_cl, drop = FALSE]), decreasing = !0)
  head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl,
                  ncells = sum(app_filtered$seurat_clusters == cl)), 10)
})) 

sctype_scores_custom <- cL_results_custom %>% group_by(cluster) %>% top_n(n = 1, wt = scores)
sctype_scores_custom$type[as.numeric(as.character(sctype_scores_custom$scores)) < sctype_scores_custom$ncells / 4] <- "Unknown"

app_filtered$sctype_classification <- ""
for (j in unique(sctype_scores_custom$cluster)) {
  cl_type <- sctype_scores_custom[sctype_scores_custom$cluster == j, ]
  app_filtered$sctype_classification[app_filtered$seurat_clusters == j] <- as.character(cl_type$type[1])
}

# Key plot saved (fix filename)
png(file.path(figures_dir, "Dimplot_SCtype_cluster_labelling.png"), width = 2000, height = 2000, res = 300)
print(DimPlot(app_filtered, reduction = "umap.harmony", label = TRUE, repel = TRUE, group.by = "sctype_classification") +
        theme(legend.position = "none"))
dev.off()

# 9) Manual label Check============================
## 9.1 Marker based  cell annotation.........Known markers--Literature (Zeiss et al. 2015)--------
# create a list for each cell type and marker genes 

Homestatic_microglia = list(c("Hexb", "Cst3", "Cx3cr1", "Ctsd", "Csf1r", "Ctss", "Sparc", "P2ry12", "C1qa", "C1qb", "Tmsb4x",
                              "Adrb2","Gpr183","Sall1","Ccl4"))
objecthm <- AddModuleScore(object = app_filtered, features = Homestatic_microglia, name = "Homestatic_microglia")
hm <- FeaturePlot(object = objecthm, reduction = "umap.harmony", features = "Homestatic_microglia1", split.by = "group",
                  ,min.cutoff = 1, max.cutoff = 10)

DAM1_markers = list(c("Tyrobp", "Ctsb", "Ctsd", "Apoe", "B2m", "Fth1", "Lyz2"))
objectm1 <- AddModuleScore(object = app_filtered, features = DAM1_markers, name = "DAM1_markers")
m1 <- FeaturePlot(object = objectm1, reduction = "umap.harmony", features = "DAM1_markers1", split.by = "group", min.cutoff = 1, max.cutoff = 10)

DAM2_markers = list(c("Trem2", "Axl", "Cst7", "Ctsl","Lpl", "Cd9", "Csf1", "Ccl6", "Itgax", "Clec7a", "Lilrb4", "Timp2"))
objectm2 <- AddModuleScore(object = app_filtered, features = DAM2_markers, name = "DAM2_markers")
m2 <- FeaturePlot(object = objectm2, reduction = "umap.harmony", features = "DAM2_markers1", split.by = "group",
                  ,min.cutoff = 1, max.cutoff = 10)

hm/m1/m2

CA1_Pyr1 = list(c("Wfs1", "Tcf4", "Stxbp1", "Npcd"))
object_CA1 <- AddModuleScore(object = app_filtered, features = CA1_Pyr1, name = "CA1_Pyr1")
CA1_Pyr1_plot <- FeaturePlot(object = object_CA1, reduction = "umap.harmony", features = "CA1_Pyr11", split.by = "group", cols = c("lightgrey", "blue"))

CA1_Pyr2 = list(c("Calb1", "Sumo2", "Atp5j", "Zwint", "Grp", "Dcn"))
object_CA1_2<- AddModuleScore(object = app_filtered, features = CA1_Pyr2, name = "CA1_Pyr2")
CA1_Pyr2_plot <- FeaturePlot(object = object_CA1_2, reduction = "umap.harmony", features = "CA1_Pyr21", split.by = "group", cols = c("lightgrey", "blue"))

CA1_Pyr1_plot/CA1_Pyr2_plot

Sub_Pyr = list(c("Ly6g6e", "Ncald", "Pcp4"))
object_sub <- AddModuleScore(object = app_filtered, features = Sub_Pyr, name = "Sub_Pyr")
Sub_Pyr_plot <- FeaturePlot(object = object_sub, reduction = "umap.harmony", features = "Sub_Pyr1", split.by = "group", cols = c("lightgrey", "blue"))

Astro1 = list(c("Serpinf1", "Gfap", "Aldh1l1", "Aqp4","Sox9","Slc1a3",
                "Lcat","Fgfr3","Apoe","Tril","Aldoc","Acsl6","Cbs","Gja1","Agt","Nkain4","Slc4a4","Atp13a4","Slc1a2"))
object_astro<- AddModuleScore(object = app_filtered, features = Astro1, name = "Astro1")
Astro1_plot <- FeaturePlot(object = object_astro, reduction = "umap.harmony", features = "Astro11", split.by = "group",  cols = c("lightgrey", "blue"))

Astro1_plot 

Astro2 = list(c("Mfge8", "Gja1", "Slco1c1"))
object_astro2<- AddModuleScore(object = app_filtered, features = Astro2, name = "Astro2")
Astro2_plot <- FeaturePlot(object = object_astro2, reduction = "umap.harmony", features = "Astro21", split.by = "group",  cols = c("lightgrey", "blue"))

Astro2_plot 

Astro1_plot /Astro2_plot 

Pervascular_macrophages = list(c("Mrc1", "Lyve1", "Cbr2"))
object_pm<- AddModuleScore(object = app_filtered, features = Pervascular_macrophages, name = "Pervascular_macrophages")
Pervascular_macrophages_plot <- FeaturePlot(object = object_pm, reduction = "umap.harmony", features = "Pervascular_macrophages1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Peritoneal_macrophages = list(c("Alox5ap", "Emr1", "Lyz2", "H2-D1"))
object_pm2<- AddModuleScore(object = app_filtered, features = Peritoneal_macrophages, name = "Peritoneal_macrophages")
Peritoneal_macrophages_plot <- FeaturePlot(object = object_pm2, reduction = "umap.harmony", features = "Peritoneal_macrophages1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Pervascular_macrophages_plot / Peritoneal_macrophages_plot


OPC = list(c("Pdgfra", "Mbp", "Sox10", "Plp1", "Rhob", "Gpr17", "Idh1", "Rnf122", "9630013A20Rik", "Itpr2",
             "Gpr37l1","Cdo1","Cspg4","Epn2","Lhfpl3","Pcdh15","C1ql1"))
object_opc<- AddModuleScore(object = app_filtered, features = OPC, name = "OPC")
OPC_plot <- FeaturePlot(object = object_opc, reduction = "umap.harmony", features = "OPC1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Mature_oligodendrocytes =list(c("Mbp", "Plp1", "Rhob", "Sec11c", "Mag", "Olig2",
                                "Olig1","Zdhhc9","Galc","Klk6","Opalin","Sec14l5","Ugt8a","Sox8"
                                ,"Mog","Gjb1","Mobp","Omg","Aspa"))
object_mo <- AddModuleScore(object = app_filtered, features = Mature_oligodendrocytes, name = "Mature_oligodendrocytes")
Mature_oligodendrocytes_plot <- FeaturePlot(object = object_mo, reduction = "umap.harmony", features = "Mature_oligodendrocytes1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

OPC_plot / Mature_oligodendrocytes_plot

OLM_cells <- list(c("Sst", "Reln"))
object_olm <- AddModuleScore(object = app_filtered, features = OLM_cells, name = "OLM_cells")
OLM_cells_plot <- FeaturePlot(object = object_olm, reduction = "umap.harmony", features = "OLM_cells1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Pvalb_cells =  list(c("Pvalb"))
object_pvalb <- AddModuleScore(object = app_filtered, features = Pvalb_cells, name = "Pvalb_cells")
Pvalb_cells_plot <- FeaturePlot(object = object_pvalb, reduction = "umap.harmony", features = "Pvalb_cells1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

OLM_cells_plot / Pvalb_cells_plot

Bi_stratified =  list(c("Sst"))
object_bi <- AddModuleScore(object = app_filtered, features = Bi_stratified, name = "Bi_stratified")
Bi_stratified_plot <- FeaturePlot(object = object_bi, reduction = "umap.harmony", features = "Bi_stratified1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Basket_cell1 = list(c("Cck", "Slc17a8", "Cnr1"))
object_ba <- AddModuleScore(object = app_filtered, features = Basket_cell1, name = "Basket_cell1")
Basket_cell1_plot <- FeaturePlot(object = object_ba, reduction = "umap.harmony", features = "Basket_cell11", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Basket_cell2 =list( c("Cck", "Vip", "Cnr1"))
object_ba2<- AddModuleScore(object = app_filtered, features = Basket_cell2, name = "Basket_cell2")
Basket_cell2_plot <- FeaturePlot(object = object_ba2, reduction = "umap.harmony", features = "Basket_cell21", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Basket_cell1_plot / Basket_cell2_plot

Bipolar = list(c("Vip", "Penk", "Slc5a7", "Calb2", "Cnr1"))
object_bi <- AddModuleScore(object = app_filtered, features = Bipolar, name = "Bipolar")
Bipolar_plot <- FeaturePlot(object = object_bi, reduction = "umap.harmony", features = "Bipolar1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Multipolar1 = list(c("Reln", "Cnr1"))
object_mu <- AddModuleScore(object = app_filtered, features = Multipolar1, name = "Multipolar1")
Multipolar1_plot <- FeaturePlot(object = object_mu, reduction = "umap.harmony", features = "Multipolar11", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Multipolar2 = list(c("Reln", "Nr2f2", "Asic4", "Chrna4"))
object_mu2 <- AddModuleScore(object = app_filtered, features = Multipolar2, name = "Multipolar2")
Multipolar2_plot <- FeaturePlot(object = object_mu2, reduction = "umap.harmony", features = "Multipolar21", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Bipolar_plot / Multipolar1_plot / Multipolar2_plot

NGC = list(c("Pax6", "Myh8"))
object_ngc <- AddModuleScore(object = app_filtered, features = NGC, name = "NGC")
NGC_plot <- FeaturePlot(object = object_ngc, reduction = "umap.harmony", features = "NGC1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

MGE_NGC_IvC = list(c("Lhx6", "Reln"))
object_mge <- AddModuleScore(object = app_filtered, features = MGE_NGC_IvC, name = "MGE_NGC_IvC")
MGE_NGC_IvC_plot <- FeaturePlot(object = object_mge, reduction = "umap.harmony", features = "MGE_NGC_IvC1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

CGE_NGC1 = list(c("Reln", "Npy", "Gabrd", "Nfia"))
object_cge <- AddModuleScore(object = app_filtered, features = CGE_NGC1, name = "CGE_NGC1")
CGE_NGC1_plot <- FeaturePlot(object = object_cge, reduction = "umap.harmony", features = "CGE_NGC11", split.by = "group", order=T, cols = c("lightgrey", "blue"))

CGE_NGC2 = list(c("Reln", "Nr2f2", "Cnr1", "Gabrd"))
object_cge2 <- AddModuleScore(object = app_filtered, features = CGE_NGC2, name = "CGE_NGC2")
CGE_NGC2_plot <- FeaturePlot(object = object_cge2, reduction = "umap.harmony", features = "CGE_NGC21", split.by = "group", order=T, cols = c("lightgrey", "blue"))

MGE_NGC_IvC_plot / NGC_plot / CGE_NGC1_plot / CGE_NGC2_plot

Endo = list(c("Cldn5","Itm2a","Vwf","Bmx","Fam167b","A2m","Vtn","Apold1","Flt1","Clec1b","Tm4sf1"))
object_endo <- AddModuleScore(object = app_filtered, features = Endo, name = "Endo")
Endo_plot <- FeaturePlot(object = object_endo, reduction = "umap.harmony", features = "Endo1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

Neu = list(c("Gria3","Tmem130","Eno2","Kcnk1"))
object_neu <- AddModuleScore(object = app_filtered, features = Neu, name = "Neu")
Endo_plot <- FeaturePlot(object = object_neu, reduction = "umap.harmony", features = "Neu1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

MGE_NGC_IvC_plot / NGC_plot / CGE_NGC1_plot / CGE_NGC2_plot

exneu = list(c("Satb2","Slc17a7"))
object_exneu <- AddModuleScore(object = app_filtered, features = exneu, name = "ExNeu")
exneu_plot <- FeaturePlot(object = object_exneu, reduction = "umap.harmony", features = "ExNeu1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

inhneu = list(c("Gad2","Gad1"))
object_inhneu <- AddModuleScore(object = app_filtered, features = inhneu, name = "InhNeu")
inhneu_plot <- FeaturePlot(object = object_inhneu, reduction = "umap.harmony", features = "InhNeu1", split.by = "group", order=T, cols = c("lightgrey", "blue"))

exneu_plot/ inhneu_plot

## 9.2 published markers based annotation ---------------
#https://www.nature.com/articles/s41593-019-0491-3#Sec12

OPC <- FeaturePlot(app_filtered, features = "Pdgfra", reduction = "umap.harmony")
OLG <- FeaturePlot(app_filtered, features = "Cldn11", reduction = "umap.harmony")

OEG <- FeaturePlot(app_filtered, features = "Npy", reduction = "umap.harmony")
NSC <- FeaturePlot(app_filtered, features = "Thbs4", reduction = "umap.harmony")

ARP<- FeaturePlot(app_filtered, features = "Cd44", reduction = "umap.harmony")
ASC <- FeaturePlot(app_filtered, features = "Gja1", reduction = "umap.harmony")

OPC / OLG | OEG / NSC |ARP / ASC

NRP <- FeaturePlot(app_filtered, features = "Cdk1", reduction = "umap.harmony")
ImmN <- FeaturePlot(app_filtered, features = "Sox11", reduction = "umap.harmony")

mNEUR <- FeaturePlot(app_filtered, features = "Syt1", reduction = "umap.harmony")
NendC <- FeaturePlot(app_filtered, features = "Baiap3", reduction = "umap.harmony")

EPC <- FeaturePlot(app_filtered, features = "Ccdc153", reduction = "umap.harmony")
HypEPC <- FeaturePlot(app_filtered, features = "Sspo", reduction = "umap.harmony")

NRP / ImmN | mNEUR / NendC | EPC / HypEPC

TNC <- FeaturePlot(app_filtered, features = "Rax", reduction = "umap.harmony")
CPC <- FeaturePlot(app_filtered, features = "Ttr", reduction = "umap.harmony")

EC <- FeaturePlot(app_filtered, features = "Cldn5", reduction = "umap.harmony")
PC <- FeaturePlot(app_filtered, features = "Kcnj8", reduction = "umap.harmony")

VSMC <- FeaturePlot(app_filtered, features = "Acta2", reduction = "umap.harmony")
Hb_VC <- FeaturePlot(app_filtered, features = "Alas2", reduction = "umap.harmony")

TNC / CPC | EC / PC | VSMC / Hb_VC 

VLMC <- FeaturePlot(app_filtered, features = "Slc6a13", reduction = "umap.harmony")
ABC <- FeaturePlot(app_filtered, features = "Slc47a1", reduction = "umap.harmony")

MG <- FeaturePlot(app_filtered, features = "Tmem119", reduction = "umap.harmony")
MNC <- FeaturePlot(app_filtered, features = "Plac8", reduction = "umap.harmony")

MAC <- FeaturePlot(app_filtered, features = "Pf4", reduction = "umap.harmony")
DC <- FeaturePlot(app_filtered, features = "Cd209a", reduction = "umap.harmony")

NEUT <- FeaturePlot(app_filtered, features = "S100a9", reduction = "umap.harmony")

PVMs <- FeaturePlot(app_filtered, features = "Mrc1", reduction = "umap.harmony")

VLMC / ABC | MG / MNC | MAC | DC / NEUT 

# major cell types 

EC / ASC| OPC / OLG | MG / MAC | ImmN / mNEUR |VSMC / PC  

# 10) Manual label Consolidation============================
## Manual labelling of cell types after comparing all automated and known markers ==========

# Note : Ependymal cell have very low expression of its markers but will keep it (we can remove it later if needed)
# create a new column for cell type based on comparing the singleR, scType_classification and manual markers 

app_filtered@meta.data <- app_filtered@meta.data %>%
  mutate(cell_type = case_when(
    sctype_classification %in% c("Excitatory neurons", "Neuroblasts", "Unknown") ~ "Excitatory neurons",
    sctype_classification %in% c("Microglial cells", "Macrophages") ~ "Microglial cells",
    sctype_classification == "Smooth muscle cells" ~ "Mural cells",
    TRUE ~ sctype_classification
  ))

app_filtered@meta.data <- app_filtered@meta.data %>%
  mutate(cell_type = case_when(
    sctype %in% c("Oligodendrocytes", "Myelinating Schwann cells") ~ "Oligodendrocytes",
    TRUE ~ cell_type
  ))

# add a new cell_type2 
app_filtered@meta.data$cell_type2 <- app_filtered@meta.data$cell_type

p1 <- DimPlot(app_filtered, reduction = "umap.harmony", label = T, repel = TRUE, group.by = 'cell_type2') + theme(legend.position = "none")
p2 <- DimPlot(app_filtered, reduction = "umap.harmony", label = T, repel = TRUE, group.by = 'sctype_classification') + theme(legend.position = "none")

p3 <- DimPlot(app_filtered, reduction = "umap.harmony", label = T, repel = TRUE, group.by = 'singleR.labels') + theme(legend.position = "none")
p4 <- DimPlot(app_filtered, reduction = "umap.harmony", label = T, repel = TRUE, group.by = 'sctype') + theme(legend.position = "none")

p3|p1 | p4| p2


# Short labels
app_filtered$cell_type_short <- plyr::mapvalues(
  app_filtered$cell_type2,
  from = c("Excitatory neurons","Inhibitory neurons","Astrocytes","Microglial cells","Oligodendrocytes",
           "Oligodendrocyte precursor cells","Endothelial cells","Mural cells","Ependymal cells","Fibroblast_like cells"),
  to   = c("ExN","InN","Astro","Micro","Oligo","OPC","Endo","Mural","Ependy","Fibro")
)

# 11) Paper UMAP export ====================================
# Save a publication-style UMAP (TIFF, 300 dpi) to figures_dir
tiff(file.path(figures_dir, "umap_cell_type.tiff"), width = 2000, height = 1600, res = 300)
print(
  DimPlot(app_filtered,
          reduction = "umap.harmony",
          label = TRUE,
          repel = TRUE,
          group.by = "cell_type_short") +
    theme_classic(base_size = 14) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5)) +
    labs(title = "Cell Type")
)
dev.off()


# 12) Save object ==========================================
save(app_filtered, file = file.path(data_dir, "lognorm_filtmtx.RData"))




# 10. subset cell types =============================
unique(app_filtered@meta.data$cell_type_short)
app_filtered$cell_type_short

## Vascular cells ---------------
subset_vasc <- c("Endo", "Fibro", "Mural")

app_vasc6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_vasc
)

View(app_vasc6m@meta.data)
Idents(app_vasc6m) <- "sctype_classification"
DimPlot(app_vasc6m, reduction = "umap.harmony")

save(app_vasc6m, file = file.path(data_dir, "app_vasc6m.RData"))


## Endothelial cells ---------------

subset_endo <- c("Endo")

app_endo6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_endo
)

View(app_endo6m@meta.data)
Idents(app_endo6m) <- "sctype_classification"
DimPlot(app_endo6m, reduction = "umap.harmony", split.by = "group")

save(app_endo6m, file = file.path(data_dir, "app_endo6m.RData"))

## Mural cells ---------------

subset_mur <- c("Mural")

app_mur6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_mur
)

View(app_mur6m@meta.data)
Idents(app_mur6m) <- "sctype_classification"
DimPlot(app_mur6m, reduction = "umap.harmony", split.by = "group")

save(app_mur6m, file = file.path(data_dir, "app_mur6m.RData"))


## Microglial cells ---------------

subset_micro <- c("Micro")

app_micro6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_micro
)

Idents(app_micro6m) <- "sctype_classification"
DimPlot(app_micro6m, reduction = "umap.harmony")

save(app_micro6m, file = file.path(data_dir, "app_micro6m.RData"))

## Astrocytes ---------------

subset_astro <- c("Astro")

app_astro6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_astro
)

Idents(app_astro6m) <- "sctype_classification"
DimPlot(app_astro6m, reduction = "umap.harmony")

save(app_astro6m, file = file.path(data_dir, "app_astro6m.RData"))


## Oligodendrocytes + OPC---------------

subset_oligo <- c("Oligo", "OPC")

app_oligo6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_oligo
)

Idents(app_oligo6m) <- "sctype_classification"
DimPlot(app_oligo6m, reduction = "umap.harmony")

save(app_oligo6m, file = file.path(data_dir, "app_oligo6m.RData"))



## Neurons---------------

subset_neu <- c("ExN", "InN")

app_neu6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_neu
)

Idents(app_neu6m) <- "sctype_classification"
DimPlot(app_neu6m, reduction = "umap.harmony", split.by = "group")

save(app_neu6m, file = file.path(data_dir, "app_neu6m.RData"))


## Ependymal---------------

subset_epend <- c("Ependy")

app_epend6m <- subset(
  app_filtered,
  subset = cell_type_short %in% subset_epend
)

Idents(app_epend6m) <- "sctype_classification"
DimPlot(app_epend6m, reduction = "umap.harmony", split.by = "group")

save(app_epend6m, file = file.path(data_dir, "app_epend6m.RData"))



## Glia + vascular (non-neuronal compartment)----------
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

FeaturePlot(app_gliavasc6m, features = "Ttr", split.by = "group")


# save data 
save(app_filtered, file = file.path(data_dir, "lognorm_filtmtx.RData"))









