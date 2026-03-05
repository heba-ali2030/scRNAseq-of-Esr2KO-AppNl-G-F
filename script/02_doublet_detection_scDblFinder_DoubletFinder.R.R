############################################################
## 02 - Doublet detection: scDblFinder + DoubletFinder
#### Runs doublet detection on the filtered Seurat object using 
#### scDblFinder (per group via samples="group") 
#### and DoubletFinder (run per group after splitting),
## Input:
##  - data/app_filtered_filt.RDS
##
## Outputs:
##  - data/seu_dblt_filt_mtx.RDS                  (Seurat with doublet metadata)
##  - data/filt_seu_dblt_filt_mtx.RDS             (consensus singlets only)
##  - data/filt_scDblFinder_doublets_summary.txt
##  - data/filt_doubletfinder_doublets_summary.txt
##  - data/filt_doublet_consensus_summary.txt
##  - figures/doublets/Doublet_overlap_Venn.pdf
############################################################

# 0) Housekeeping ==========================================
rm(list = ls(all.names = TRUE))
gc()
options(stringsAsFactors = FALSE, scipen = 999, dplyr.summarise.inform = FALSE)
set.seed(1)

# 1) Libraries ==============================================
library(tidyverse)
library(Seurat)
library(scDblFinder)
library(DoubletFinder)
library(UpSetR)
library(ggvenn)

# 2) Paths ===================================================
setwd("~/Downloads/scRNA/mHPC_6m_2025")
working_dir <- getwd()

figures_dir <- file.path(working_dir, "figures")
data_dir    <- file.path(working_dir, "data")

dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(data_dir,    showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(figures_dir, "doublets"), showWarnings = FALSE, recursive = TRUE)

# 3) Helper function: DoubletFinder per sample ===============
# Returns a dataframe: row_names (cell IDs) + doublet_finder (Singlet/Doublet)
run_doubletfinder_custom <- function(seu_sample_subset, multiplet_rate = NULL){
  # for debug
  #seu_sample_subset <- samp_split[[1]]
  # Print sample number
  print(paste0("Sample ", unique(seu_sample_subset[['group']]), '...........')) 
  
  # Pre-process seurat object with standard seurat workflow --- 
  sample <- NormalizeData(seu_sample_subset)
  sample <- FindVariableFeatures(sample)
  sample <- ScaleData(sample)
  sample <- RunPCA(sample, nfeatures.print = 10)
  
  # Find significant PCs
  stdv <- sample[["pca"]]@stdev
  percent_stdv <- (stdv/sum(stdv)) * 100
  cumulative <- cumsum(percent_stdv)
  co1 <- which(cumulative > 90 & percent_stdv < 5)[1] 
  co2 <- sort(which((percent_stdv[1:length(percent_stdv) - 1] - 
                       percent_stdv[2:length(percent_stdv)]) > 0.1), 
              decreasing = T)[1] + 1
  min_pc <- min(co1, co2)
  
  # Finish pre-processing with min_pc
  sample <- RunUMAP(sample, dims = 1:min_pc)
  sample <- FindNeighbors(object = sample, dims = 1:min_pc)              
  sample <- FindClusters(object = sample, resolution = 0.08)
  
  # pK identification (no ground-truth) 
  #introduces artificial doublets in varying props, merges with real data set and 
  # preprocesses the data + calculates the prop of artficial neighrest neighbours, 
  # provides a list of the proportion of artificial nearest neighbours for varying
  # combinations of the pN and pK
  sweep_list <- paramSweep(sample, PCs = 1:min_pc, sct = FALSE)   
  sweep_stats <- summarizeSweep(sweep_list)
  bcmvn <- find.pK(sweep_stats) # computes a metric to find the optimal pK value (max mean variance normalised by modality coefficient)
  # Optimal pK is the max of the bimodality coefficient (BCmvn) distribution
  optimal.pk <- bcmvn %>% 
    dplyr::filter(BCmetric == max(BCmetric)) %>%
    dplyr::select(pK)
  optimal.pk <- as.numeric(as.character(optimal.pk[[1]]))
  
  # Homotypic doublet proportion estimate
  annotations <- sample@meta.data$seurat_clusters # use the clusters as the user-defined cell types
  homotypic.prop <- modelHomotypic(annotations) # get proportions of homotypic doublets
  
  # Get the multiplet rate if not provided
  if(is.null(multiplet_rate)){
    print('multiplet_rate not provided....... estimating multiplet rate from cells in dataset')
    
    # 10X multiplet rates table
    #https://rpubs.com/kenneditodd/doublet_finder_example
    multiplet_rates_10x <- data.frame('Multiplet_rate'= c(0.004, 0.008, 0.0160, 0.023, 0.031, 0.039, 0.046, 0.054, 0.061, 0.069, 0.076),
                                      'Loaded_cells' = c(800, 1600, 3200, 4800, 6400, 8000, 9600, 11200, 12800, 14400, 16000),
                                      'Recovered_cells' = c(500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000))
    
    print(multiplet_rates_10x)
    
    multiplet_rate <- multiplet_rates_10x %>% dplyr::filter(Recovered_cells < nrow(seu_sample_subset@meta.data)) %>% 
      dplyr::slice(which.max(Recovered_cells)) %>% # select the min threshold depending on your number of samples
      dplyr::select(Multiplet_rate) %>% as.numeric(as.character()) # get the expected multiplet rate for that number of recovered cells
    
    print(paste('Setting multiplet rate to', multiplet_rate))
  }
  
  nExp.poi <- round(multiplet_rate * nrow(sample@meta.data)) # multiply by number of cells to get the number of expected multiplets
  nExp.poi.adj <- round(nExp.poi * (1 - homotypic.prop)) # expected number of doublets
  
  # run DoubletFinder
  sample <- doubletFinder(seu = sample, 
                          PCs = 1:min_pc, 
                          pK = optimal.pk, # the neighborhood size used to compute the number of artificial nearest neighbours
                          nExp = nExp.poi.adj) # number of expected real doublets
  # change name of metadata column with Singlet/Doublet information
  colnames(sample@meta.data)[grepl('DF.classifications.*', colnames(sample@meta.data))] <- "doublet_finder"
  
  # Subset and save
  # head(sample@meta.data['doublet_finder'])
  # singlets <- subset(sample, doublet_finder == "Singlet") # extract only singlets
  # singlets$ident
  double_finder_res <- sample@meta.data['doublet_finder'] # get the metadata column with singlet, doublet info
  double_finder_res <- rownames_to_column(double_finder_res, "row_names") # add the cell IDs as new column to be able to merge correctly
  return(double_finder_res)
}


# 4) Inputs ==================================================
seu <- readRDS(file = file.path(data_dir, "app_filtered_filt.RDS"))

# 5) scDblFinder (per group) =================================
seu <- JoinLayers(seu)
sce <- as.SingleCellExperiment(seu)
sce <- scDblFinder(sce, samples = "group") #dbr = multiplet_rate)
table(sce$scDblFinder.class) 
# singlet doublet 
# 36707    5296 
sce@colData@listData %>% as.data.frame() %>% head()

# Explore results and add to seurat object
message("scDblFinder class counts:")
print(table(sce$scDblFinder.class))

meta_scdblfinder <- sce@colData@listData %>% as.data.frame() %>% 
  dplyr::select(starts_with('scDblFinder')) # 'scDblFinder.class')
head(meta_scdblfinder)
rownames(meta_scdblfinder) <- sce@colData@rownames
head(meta_scdblfinder)

# Add only the class column to Seurat metadata 
seu <- AddMetaData(object = seu, metadata = meta_scdblfinder %>% dplyr::select('scDblFinder.class'))
head(seu@meta.data)
table(seu$scDblFinder.class)
# singlet doublet 
# 37008    4995 

rm(list = c('meta_scdblfinder', 'sce'))

# Doublet stats
# Check how doublets singlets differ in QC measures per sample.
VlnPlot(seu, group.by = 'group', split.by = "scDblFinder.class",
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        ncol = 3, pt.size = 0) + theme(legend.position = 'right')

doublets_summary_scdbl <- seu@meta.data %>% 
  group_by(group, scDblFinder.class) %>% 
  summarise(total_count = n(),.groups = 'drop') %>% as.data.frame() %>% ungroup() %>%
  group_by(group) %>%
  mutate(countT = sum(total_count)) %>%
  group_by(scDblFinder.class, .add = TRUE) %>%
  mutate(percent = paste0(round(100 * total_count/countT, 2),'%')) %>%
  dplyr::select(-countT)

doublets_summary_scdbl

write.table(doublets_summary_scdbl, 
            file = file.path(data_dir, paste0("filt_scDblFinder_doublets_summary.txt")), 
            quote = FALSE, row.names = FALSE, sep = "\t")

# 6) DoubletFinder per group (sample) =================================
# # DoubletFinder should be run on a per sample basis
samp_split <- SplitObject(seu, split.by = "group")
# Get Doublet/Singlet IDs by DoubletFinder()
samp_split <- lapply(samp_split, run_doubletfinder_custom)
# # get singlet/doublet assigned to each of the cell IDs (each element of the list is a different sample)
head(samp_split)

sglt_dblt_metadata <- data.frame(bind_rows(samp_split)) # merge to a single dataframe
rownames(sglt_dblt_metadata) <- sglt_dblt_metadata$row_names # assign cell IDs to row names to ensure match
sglt_dblt_metadata$row_names <- NULL

head(sglt_dblt_metadata)
# Adds column "doublet_finder" to metadata
seu <- AddMetaData(seu, sglt_dblt_metadata, col.name = 'doublet_finder')

# Summary table (DoubletFinder)
doublets_summary_df <- seu@meta.data %>% 
  group_by(group, doublet_finder) %>% 
  summarise(total_count = n(),.groups = "drop") %>% as.data.frame() %>% ungroup() %>%
  group_by(group) %>%
  mutate(countT = sum(total_count)) %>%
  group_by(doublet_finder, .add = TRUE) %>%
  mutate(percent = paste0(round(100 * total_count/countT, 2),'%')) %>%
  dplyr::select(-countT)


write.table(doublets_summary_df, 
            file = file.path(data_dir, paste0('filt_doubletfinder_doublets_summary.txt')), 
            quote = FALSE, row.names = FALSE, sep = '\t')


# Check how doublets singlets differ in QC measures per sample.
VlnPlot(seu, group.by = 'group', split.by = "doublet_finder",
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        ncol = 3, pt.size = 0) + theme(legend.position = 'right')

# 7) QC comparison and consensus call ========================
# scDblFinder vs DoubletFinder 

seu@meta.data %>% group_by(group) %>%
  summarise(percent_doublet_doubletfinder = mean(doublet_finder == 'Doublet') * 100,
                                                percent_doublet_scdblfinder = mean(scDblFinder.class == 'doublet') * 100)

# consensus singlet only if both methods agree)
meta <- seu@meta.data %>%
  mutate(
    doublet_consensus = ifelse(
      doublet_finder == "Singlet" & scDblFinder.class == "singlet", "singlet",
      ifelse(
        doublet_finder == "Doublet" & scDblFinder.class == "doublet", "doublet",
        ifelse(
          doublet_finder == "Singlet" & scDblFinder.class == "doublet", "DFsinglet_SCDBLdoublet",
          "DFdoublet_SCDBLsinglet"
        )
      )
    )
  )


table(meta$doublet_consensus, meta$group)

# Summary table (consensus categories)
doublets_summary_consensus <- meta %>%
  group_by(group, doublet_consensus) %>%
  summarise(total_count = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(percent = round(100 * total_count / sum(total_count), 2))

write.table(
  doublets_summary_consensus,
  file = file.path(data_dir, "filt_doublet_consensus_summary.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# Optional diagnostic plots (kept; no file output added here)
ggplot(meta, aes(x = doublet_consensus, y = nFeature_RNA, fill = doublet_consensus)) +
  geom_violin() +
  ylab("Number of genes/cell") +
  facet_wrap(~group) +
  theme_bw() +
  theme(legend.position = "bottom")

ggplot(meta, aes(x = doublet_consensus, y = nCount_RNA, fill = doublet_consensus)) +
  geom_violin() +
  ylab("Number of molecules/cell") +
  facet_wrap(~group) +
  theme(legend.position = "bottom")


ggplot(meta, aes(x = nFeature_RNA, fill = doublet_consensus)) +
  geom_density(alpha = 0.1) +
  xlab('Number of genes/cell') +
  facet_wrap(~group)

ggplot(meta, aes(x = nCount_RNA, fill = doublet_consensus)) +
  geom_density(alpha = 0.1) +
  xlab('Number of molecules/cell') +
  facet_wrap(~group)


# Save Seurat with both doublet annotations 
saveRDS(seu, file = file.path(data_dir, "seu_dblt_filt_mtx.RDS"))
# seu <- readRDS(file = file.path(data_dir, 'seu_dblt_filt_mtx.RDS'))


# 8) Filtering: remove doublets ==============================
filt_seu_dblt_filt <- subset(
  seu,
  subset = doublet_finder == "Singlet" & scDblFinder.class == "singlet"
)

# Sanity: genes should not change after subsetting cells
stopifnot('Something went wrong, genes have been removed!' = dim(seu)[[1]] - dim(filt_seu_dblt_filt)[[1]] == 0)

# I can use or | incase I just want to choose either method
table('scDblFinder' = filt_seu_dblt_filt$scDblFinder.class, 'DoubletFinder' = filt_seu_dblt_filt$doublet_finder)

cat("Total doublets removed: ", dim(seu)[[2]] - dim(filt_seu_dblt_filt)[[2]], "\n") # removed  6237  doublets in total

saveRDS(filt_seu_dblt_filt, file = file.path(data_dir, "filt_seu_dblt_filt_mtx.RDS"))


# 9) Overlap visualization ===================================
## Prepare binary matrix
doublet_overlap <- seu@meta.data %>%
  mutate(
    scDblFinder_doublet     = scDblFinder.class == "doublet",
    DoubletFinder_doublet   = doublet_finder == "Doublet"
  ) %>%
  dplyr::select(scDblFinder_doublet, DoubletFinder_doublet)

# Venn Diagram (ggvenn)
venn_data <- list(
  scDblFinder   = rownames(doublet_overlap)[doublet_overlap$scDblFinder_doublet],
  DoubletFinder = rownames(doublet_overlap)[doublet_overlap$DoubletFinder_doublet]
)

p_venn <- ggvenn(
  venn_data,
  fill_color = c("#377eb8", "#e41a1c"),
  stroke_size = 0.5,
  set_name_size = 4
)

ggsave(
  filename = file.path(figures_dir, "doublets", "Doublet_overlap_Venn.pdf"),
  plot = p_venn,
  width = 5, height = 5
)

cat("\nDoublet detection & filtering complete!\n")

#Total doublets removed:  6300

############## DONE ############################




















