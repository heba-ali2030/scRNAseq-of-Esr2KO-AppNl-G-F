
## Oligodendrocyte lineage: identity tests for the QC clusters
##
## Companion to 22_oligodendrocyte_states.R (run after it, in a fresh session). Tests whether the
## QC clusters without a lineage programme (22, Step 5) are intact cells or ambient RNA / debris.
##
##   Test 1  Ambient similarity: correlation of each cluster's pseudobulk profile, per library, with
##           that library's empty-droplet profile (raw 10x matrix, droplets with 5-100 UMIs) and with
##           mature oligodendrocytes of the same library. Debris: r_soup close to or above r_MOL.
##   Test 2  Broader identity set at matched depth: detection of atlas oligodendrocyte markers
##           (celltype_markers.csv, avg_log2FC > 2), excluding Mbp, Plp1, Mobp, Mal and the top 200
##           empty-droplet genes, relative to mature oligodendrocytes downsampled to the cluster depth.
##   Test 3  Nuclear transcript: Malat1 fraction and detection (supportive only; Malat1 is also
##           abundant in empty droplets).
##
## Input:  data/app_oligo6m.RData, oligodendrocytes/results/S5_qc_cluster_all_cells.csv (from 22),
##         data/celltype_markers.csv (script 05), raw_feature_bc_matrix.h5 per library (Cell Ranger)
## Output: oligodendrocytes/results/S5b_*


suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(Matrix) })
rm(list = ls(all.names = TRUE)); gc()
set.seed(1)
out_dir <- path.expand("~/Downloads/scRNA/mHPC_6m_2025/oligodendrocytes/results")
load(path.expand("~/Downloads/scRNA/mHPC_6m_2025/data/app_oligo6m.RData")); ol <- app_oligo6m; rm(app_oligo6m)
DefaultAssay(ol) <- "RNA"; ol <- tryCatch(JoinLayers(ol), error = function(e) ol)
qc_all <- read.csv(file.path(out_dir, "S5_qc_cluster_all_cells.csv"), colClasses = "character")
stopifnot(ncol(ol) == 2974, setequal(qc_all$barcode, colnames(ol)))
ol$qc_cluster <- factor(qc_all$qc_cluster[match(colnames(ol), qc_all$barcode)])
cr_dir  <- path.expand("~/Downloads/scRNA/NLGF_data/BEA23P051/counts")                 # Cell Ranger outputs
libs <- tibble(prefix = c("fwt", "fko", "mwt", "mko"), group = c("F_WT", "F_KO", "M_WT", "M_KO"),
               folder = c("Sample1_F_WT_counts", "Sample1_F_KO_comb_counts", "Sample2_M_WT_counts", "Sample2_M_KO_comb_counts"))
libs$raw <- file.path(cr_dir, libs$folder, "raw_feature_bc_matrix.h5")
stopifnot(all(file.exists(libs$raw)))

cnt <- LayerData(ol, assay = "RNA", layer = "counts")
cl  <- as.character(ol$qc_cluster); grp <- as.character(ol$group)
stopifnot(all(substr(colnames(ol), 1, 4) %in% paste0(libs$prefix, "_")))     # cell names carry the library prefix
drop_genes <- function(g) g[!grepl("^mt-|^Rp[sl]", g) & !g %in% c("Malat1", "Gm42418", "AY036118")]

## ---- empty-droplet (soup) profile per library ----
soup <- list()
for (i in seq_len(nrow(libs))) {
  tod <- Read10X_h5(libs$raw[i]); if (is.list(tod)) tod <- tod[["Gene Expression"]]
  n <- Matrix::colSums(tod)
  s <- Matrix::rowSums(tod[, n >= 5 & n <= 100, drop = FALSE])
  soup[[libs$group[i]]] <- s; rm(tod); gc()
}
soup_top <- unique(unlist(lapply(soup, function(s) names(sort(s, decreasing = TRUE))[1:200])))

## ---- Test 1: correlation with soup vs with mature oligodendrocytes (log10 CPM + 1, per library) ----
pb <- function(cells) { v <- Matrix::rowSums(cnt[, cells, drop = FALSE]); v / sum(v) * 1e6 }
t1 <- purrr::map_dfr(libs$group, function(g) {
  s <- soup[[g]]; s <- s[intersect(names(s), rownames(cnt))]; s <- s / sum(s) * 1e6
  purrr::map_dfr(sort(unique(cl)), function(k) {
    cells <- colnames(ol)[cl == k & grp == g]; if (length(cells) < 10) return(NULL)
    ref_cl <- setdiff(c("2", "3"), k); ref <- colnames(ol)[cl %in% ref_cl & grp == g]
    p <- pb(cells); r <- pb(ref)
    genes <- drop_genes(names(p)); genes <- genes[(p[genes] > 10 | s[genes] > 10 | r[genes] > 10) & !is.na(s[genes])]
    tibble(group = g, cluster = k, n_cells = length(cells), n_genes = length(genes),
           r_soup = cor(log10(p[genes] + 1), log10(s[genes] + 1)),
           r_MOL  = cor(log10(p[genes] + 1), log10(r[genes] + 1)), MOL_reference = paste(ref_cl, collapse = "+"))
  })
})
write.csv(t1, file.path(out_dir, "S5b_test1_soup_vs_MOL_correlation.csv"), row.names = FALSE)
print(t1, n = Inf)

## ---- Test 2: broader identity set, depth-matched to mature oligodendrocytes (clusters 2+3) ----
atlas_mk <- read.csv(path.expand("~/Downloads/scRNA/mHPC_6m_2025/data/celltype_markers.csv"))
id_genes <- atlas_mk %>% dplyr::filter(cluster == "Oligo", avg_log2FC > 2) %>% dplyr::pull(gene) %>% unique()
id_genes <- setdiff(intersect(id_genes, rownames(cnt)), c("Mbp", "Plp1", "Mobp", "Mal", soup_top))
message("Identity genes (", length(id_genes), "): ", paste(id_genes, collapse = ", "))
ref_cells <- sample(colnames(ol)[cl %in% c("2", "3")], min(400, sum(cl %in% c("2", "3"))))
t2 <- purrr::map_dfr(sort(unique(cl)), function(k) {
  cells <- colnames(ol)[cl == k]; target <- round(median(ol$nCount_RNA[cells]))
  ds <- SampleUMI(cnt[, ref_cells], max.umi = target, upsample = FALSE)
  det_k <- mean(Matrix::rowMeans(cnt[id_genes, cells, drop = FALSE] > 0))
  det_r <- mean(Matrix::rowMeans(ds[id_genes, , drop = FALSE] > 0))
  tibble(cluster = k, n = length(cells), median_UMI = target, n_identity_genes = length(id_genes),
         detection_cluster = det_k, detection_MOL_downsampled = det_r, ratio = det_k / det_r)
})
write.csv(t2, file.path(out_dir, "S5b_test2_broad_identity_depth_matched.csv"), row.names = FALSE)
writeLines(id_genes, file.path(out_dir, "S5b_test2_identity_genes_used.txt"))
print(t2)

## ---- Test 3: Malat1 ----
t3 <- tibble(cluster = cl, malat_frac = 100 * cnt["Malat1", ] / ol$nCount_RNA, malat_det = cnt["Malat1", ] > 0) %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(n = dplyr::n(), median_pct_UMI_Malat1 = median(malat_frac), pct_cells_Malat1 = 100 * mean(malat_det), .groups = "drop")
write.csv(t3, file.path(out_dir, "S5b_test3_Malat1.csv"), row.names = FALSE)
print(t3)

## ---- summary plot ----
p <- ggplot(t1, aes(r_MOL, r_soup, colour = cluster, shape = group)) + geom_abline(linetype = 2, colour = "grey50") +
  geom_point(size = 2.5) + coord_equal() + theme_classic(base_size = 8) +
  labs(x = "Correlation with mature oligodendrocytes (same library)", y = "Correlation with empty droplets (same library)",
       title = "Clusters vs ambient RNA")
ggsave(file.path(out_dir, "S5b_test1_soup_vs_MOL.pdf"), p, width = 12, height = 10, units = "cm", device = cairo_pdf)
ggsave(file.path(out_dir, "S5b_test1_soup_vs_MOL.png"), p, width = 12, height = 10, units = "cm", dpi = 300, bg = "white")
message("29a done.")
