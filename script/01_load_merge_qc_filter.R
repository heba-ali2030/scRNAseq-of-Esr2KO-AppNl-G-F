
############################################################
## 01 - Load 10x, create Seurat objects, merge, QC metrics,
##      export QC plots, and filter low-quality cells
##
## Inputs (10x filtered matrices):
##  - Sample1_F_WT_counts/filtered_feature_bc_matrix.h5
##  - Sample1_F_KO_comb_counts/filtered_feature_bc_matrix.h5
##  - Sample2_M_WT_counts/filtered_feature_bc_matrix.h5
##  - Sample2_M_KO_comb_counts/filtered_feature_bc_matrix.h5
##
## Outputs:
##  - data/app_fwt_filt.RDS, data/app_fko_filt.RDS, etc
##  - data/app_merged_filt.RDS
##  - figures/preprocessing_violinplot.png
##  - figures/afterprocessing_violinplot.png
##  - data/app_filtered_filt.RDS
############################################################

# 0) Housekeeping =============

rm(list = ls(all.names = TRUE)) # will clear all objects including hidden objects
gc() # free up memory and report the memory usage
options(stringsAsFactors = FALSE, scipen = 999, dplyr.summarise.inform = FALSE)
set.seed(1) # make it fixed for all analysis to be reproducible every time you do the analysis

# 1) Paths =============
setwd("~/Downloads/scRNA/mHPC_6m_2025")
working_dir <- getwd()

figures_dir <- file.path(working_dir, "figures")
data_dir    <- file.path(working_dir, "data")

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(data_dir,    showWarnings = FALSE, recursive = TRUE)

# 2) Libraries =============
library(tidyverse)
library(Seurat)
library(patchwork)


# 3) Load 10x matrices + create Seurat objects =============
#    (filtered matrices, not raw)

## F_WT
fwt_counts <- Read10X_h5("~/Downloads/scRNA/NLGF_data/BEA23P051/counts/Sample1_F_WT_counts/filtered_feature_bc_matrix.h5")
head(fwt, 10)
fwt <- CreateSeuratObject(counts = fwt_counts, project = "F_AppNLGF", min.cells = 3, min.features = 200)

# create new columns for group, sex and genotype
fwt@meta.data$groups   <- "F_AppNLGF"
fwt@meta.data$group    <- "F_WT"
fwt@meta.data$sex      <- "F"
fwt@meta.data$genotype <- "WT"

fwt
# 18811 features across 4593 samples

## F_KO
fko_counts <-  Read10X_h5("~/Downloads/scRNA/NLGF_data/BEA23P051/counts/Sample1_F_KO_comb_counts/filtered_feature_bc_matrix.h5")
fko <- CreateSeuratObject(counts = fko_counts, project = "F_AppNLGF.Esr2KO", min.cells = 3, min.features = 200)

# create new columns for group, sex and genotype
fko@meta.data$groups   <- "F_AppNLGF.Esr2KO"
fko@meta.data$group    <- "F_KO"
fko@meta.data$sex      <- "F"
fko@meta.data$genotype <- "KO"

fko
# 19827 features across 15710  samples

## M_WT
mwt_counts <-  Read10X_h5("~/Downloads/scRNA/NLGF_data/BEA23P051/counts/Sample2_M_WT_counts/filtered_feature_bc_matrix.h5")
mwt <- CreateSeuratObject(counts = mwt_counts, project = "M_AppNLGF", min.cells = 3, min.features = 200)

# create new columns for group, sex and genotype
mwt@meta.data$groups   <- "M_AppNLGF"
mwt@meta.data$group    <- "M_WT"
mwt@meta.data$sex      <- "M"
mwt@meta.data$genotype <- "WT"

mwt
# 19246 features across 6875  samples

## M_KO
mko_counts <-  Read10X_h5("~/Downloads/scRNA/NLGF_data/BEA23P051/counts/Sample2_M_KO_comb_counts/filtered_feature_bc_matrix.h5")
mko <- CreateSeuratObject(counts = mko_counts, project = "M_AppNLGF.Esr2KO", min.cells = 3, min.features = 200)

# create new columns for group, sex and genotype
mko@meta.data$groups   <- "M_AppNLGF.Esr2KO"
mko@meta.data$group    <- "M_KO"
mko@meta.data$sex      <- "M"
mko@meta.data$genotype <- "KO"

# quick sanity checks 
stopifnot(inherits(fwt, "Seurat"), inherits(fko, "Seurat"),
          inherits(mwt, "Seurat"), inherits(mko, "Seurat"))

# Save per-group objects
saveRDS(fwt, file = file.path(data_dir, "app_fwt_filt.RDS"))
saveRDS(fko, file = file.path(data_dir, "app_fko_filt.RDS"))
saveRDS(mwt, file = file.path(data_dir, "app_mwt_filt.RDS"))
saveRDS(mko, file = file.path(data_dir, "app_mko_filt.RDS"))



# 4) Merge into a single object =============

app_merged <- merge(x = mwt, y = c(mko, fwt, fko),
                    add.cell.ids = c("mwt", "mko", "fwt", "fko"),  # order matches x, y
                    project = "app_merged")


app_merged
# 20948 features across 43623 samples within 1 assay 

# check if the merge succeed.......
head(colnames(app_merged))
tail(colnames(app_merged))
colnames(app_merged@meta.data)
View(app_merged@meta.data)


# Set explicit group order for plotting/facets downstream
group_levels <- c("M_WT", "M_KO", "F_WT", "F_KO")
app_merged$group <- factor(app_merged$group, levels = group_levels)

table(app_merged$group)
#  M_WT  M_KO  F_WT  F_KO 
# 6875 16445  4593 15710 


# 5) QC metrics =============

# QC matrices: nFeature_RNA, nCount_RNA, percent.mt
# low quality cells or empty droplets often have very few genes (nFeature_RNA, nCount_RNA,)
# cell doublets or multiplets have high values for (nFeature_RNA, nCount_RNA)
# low quality or dying cells often have higher percentage of mitochondrial genes (percent.mt)

# View QC matrices 
range(app_merged$nCount_RNA) #   499 57408
range(app_merged$nFeature_RNA) # 199 8063

# store mitochondrial percentage 
app_merged <- PercentageFeatureSet(app_merged, pattern = "^mt-", col.name = "percent.mt")
# check range 
range(app_merged$percent.mt)  # 0.00000   94.9556
summary(app_merged@meta.data$percent.mt)

# store ribosomal percentage 
app_merged <- PercentageFeatureSet(app_merged, pattern ="^Rpl|^Rps", col.name = "percent.rp")
# check range 
range(app_merged$percent.rp)  #0.00000 56.68203
summary(app_merged@meta.data$percent.rp)

# store hemoglobin genes 
app_merged <- PercentageFeatureSet(app_merged, pattern ="^Hb", col.name = "percent.hb")
# check range 
range(app_merged$percent.hb)  #  0.00000 96.51348
summary(app_merged@meta.data$percent.hb)

# store platelet percentage 
app_merged <- PercentageFeatureSet(app_merged, pattern ="Pecam1|Pf4", col.name = "percent.plat")

# check range 
range(app_merged$percent.plat)  #  0.000000 1.176471
summary(app_merged@meta.data$percent.plat)


feats <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rp", "percent.hb", "percent.plat")

# QC violin plot (before filtering)
p_pre <- VlnPlot(app_merged, group.by = "group", features = feats, ncol = 3, pt.size = 0) 

p_pre + plot_annotation(title = "Before filtering")
  

ggsave(
  filename = file.path(figures_dir, "preprocessing_violinplot.png"),
  plot = p_pre,
  width = 12, height = 7, dpi = 300
)

# Scatter sanity plot 
FeatureScatter(app_merged, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "group") +
  geom_smooth(method = "lm")

# Save merged object (pre-filter)
saveRDS(app_merged, file =file.path(data_dir, "app_merged_filt.RDS"))


# 6) Filtering =============
# Keep only cells within your defined QC thresholds
## keep only cells with counts >500, and mitochondrial genes < 25 
app_filtered <- subset(
  app_merged,
  subset =
    nCount_RNA > 500 &
    nCount_RNA < 20000 &
    nFeature_RNA > 200 &
    nFeature_RNA < 4000 &
    percent.mt < 25
)

app_filtered
# 20948 features across 42003 samples

# QC violin plot (after filtering)
p_post <- VlnPlot(app_filtered, group.by = "group", features = feats, ncol = 3, pt.size = 0.5) 
p_post + plot_annotation(title = "After filtering")

ggsave(
  filename = file.path(figures_dir, "afterprocessing_violinplot.png"),
  plot = p_post,
  width = 12, height = 7, dpi = 300
)

# Save filtered object
saveRDS(app_filtered, file = file.path(data_dir, "app_filtered_filt.RDS"))

#============================ DONE ==============================================

# Next!
## Run doublet detection code on app_filtered_filt.RDS ##


