
## Microglia: cluster-level QC, integration benchmark, states and genotype effects
##
## Steps:
##   1.  Load the microglia subset (script 06) after dataset-level QC (script 01) and doublet
##       removal (script 02); no additional per-cell UMI threshold.
##   2.  Dissociation-signature score (Marsh et al. 2022, Suppl. Table 4), normalisation,
##       variable genes (dissociation genes excluded), scaling (signature score and % mt regressed), PCA.
##   3.  Integration benchmark on identical input: none, Harmony, CCA, RPCA, FastMNN.
##   4.  Clustering for cluster-level QC.
##   5.  Cluster-level QC: identity-gene detection relative to depth-matched high-quality microglia,
##       ambient (non-microglial) fraction, mitochondrial / ribosomal fraction, complexity, marker genes,
##       spread across libraries. Low-quality and non-microglial clusters (BAM, endothelial, T/NK) are
##       removed; removed barcodes are saved.
##   6.  Re-integration of retained microglia and resolution sweep (silhouette width).
##   7.  State assignment at the cluster level (UCell; z > 0.5 SD, one-sided Wilcoxon, BH < 0.05,
##       the same criterion as for astrocytes); MHC-II-high cells defined at the cell level.
##   8.  Figures (Suppl Fig 16A-F) and KO vs WT effects of state signature genes within each sex.
##   9.  Save object, parameters and session information.
##
## Each sex x genotype group is one pooled library (3 mice): proportions and effect sizes are
## descriptive.
##
## The three decisions (integration method, clusters removed, final resolution) are set below with
## the evidence for each; the script stops at the corresponding checkpoint if a value is left empty.
##
## Input:  data/app_micro6m.RData  (microglia subset, script 06)
##         microglia/data/Marsh2022_exvivo_genes.csv, Marsh2022_microglia_identity_genes.csv
##         (gene lists from Marsh et al. 2022 Suppl. Table 4; provided in resources/)
##         data/celltype_markers.csv  (atlas cell-type markers, script 05)
## Output: microglia/results/  (tables, figures, decisions_log.txt, parameters_used.txt)
##         microglia/data/app_micro6m_states.RData
##
## Packages: Seurat >= 5, SeuratObject, harmony, UCell, cluster, mclust, tidyverse, patchwork, ggrastr,
##           ggrepel; optional SeuratWrappers + batchelor (FastMNN)


## =========================================================================
## 0) Setup
## =========================================================================
rm(list = ls(all.names = TRUE)); gc()
set.seed(1)
options(scipen = 0, stringsAsFactors = FALSE, dplyr.summarise.inform = FALSE)
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(tidyverse); library(patchwork); library(ggrastr)
  library(UCell); library(cluster); library(mclust); library(Matrix)
})

## ---- decisions (evidence in the S3, S5 and S6 outputs); set to NA / character(0) to stop at a checkpoint ----
integration_method <- "cca"       # Step 3: "harmony", "cca", "rpca" or "mnn" (CCA: best state separation, 0-1 genotype-segregated clusters)
drop_clusters      <- c("0", "3", "4", "6", "9", "10")
                                  # Step 5: 0 = low-RNA housekeeping profile; 3 = neuronal ambient; 4 = cytoplasm-poor
                                  #         (nuclear transcripts, ribosomal 3%); 6 = BAM; 9 = endothelial; 10 = T/NK cells
rescue_fine        <- c("5")      # Step 5: sub-cluster (res 1.0) within dropped clusters retained: intact homeostatic microglia
                                  #         (median 3,028 UMIs, ribosomal 15%, highest identity)
final_res          <- 0.3         # Step 6: highest resolution separating DAM, IFN-responsive and proliferating microglia before
                                  #         the silhouette drop (0.224 at 0.3 vs 0.138 at 0.4)

## ---- fixed parameters ----
qc_res   <- 0.4                    # resolution used for the cluster-level QC (Step 5)
res_vec  <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0)
k_nn     <- 30                     # neighbours for the integration metrics
min_cells <- 20                    # minimum cells per sex x genotype for a DE comparison

## ---- paths ----
root     <- path.expand("~/Downloads/scRNA/mHPC_6m_2025")
data_dir <- file.path(root, "data")
obj_dir  <- file.path(root, "microglia", "data")
out_dir  <- file.path(root, "microglia", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(obj_dir, showWarnings = FALSE, recursive = TRUE)

## ---- helpers ----
update_geom_defaults("text", list(family = "Arial"))                      # Arial everywhere, incl. cluster labels
update_geom_defaults(ggrepel::GeomTextRepel,  list(family = "Arial"))
update_geom_defaults(ggrepel::GeomLabelRepel, list(family = "Arial"))
to_arial <- function(p) p & theme(text = element_text(family = "Arial"))
theme_ms <- function(base_size = 7) {
  theme_classic(base_size = base_size) +
    theme(text = element_text(family = "Arial", colour = "black"),
          axis.text = element_text(colour = "black", size = base_size),
          axis.title = element_text(colour = "black", size = base_size + 1),
          plot.title = element_text(face = "bold", hjust = 0, size = base_size + 2),
          legend.position = "top", legend.title = element_blank(),
          legend.text = element_text(size = base_size), legend.key.size = unit(0.35, "cm"),
          strip.background = element_blank(), strip.text = element_text(face = "bold"),
          plot.margin = margin(4, 4, 4, 4))
}
save_plot <- function(p, stem, w, h) {                       # cm; PDF (vector) + PNG
  p <- to_arial(p)
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, device = cairo_pdf, width = w, height = h, units = "cm", dpi = 600)
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = w, height = h, units = "cm", dpi = 600, bg = "white")
}
wcsv <- function(x, f) write.csv(x, file.path(out_dir, f), row.names = FALSE)
zsc  <- function(v) (v - mean(v)) / sd(v)
log_decision <- function(...) cat(paste0(format(Sys.time(), "%F %T"), "  ", ..., "\n"),
                                  file = file.path(out_dir, "decisions_log.txt"), append = TRUE)
log_decision("==== run started (microglia) ====")
geno_fill <- c("AppNL-G-F" = "#C9C9C9", "AppNL-G-F/Esr2KO" = "#4A4A4A")
geno_labs <- c("AppNL-G-F" = expression(italic(App)^italic("NL-G-F")),
               "AppNL-G-F/Esr2KO" = expression(italic(App)^italic("NL-G-F")*"/"*italic(Esr2)*"KO"))
## microglial state colours: deliberately different from the astrocyte state colours (Fig 4: #4DBBD5 / #E64B35)
state_cols <- c("Homeostatic" = "#3C5488", "DAM" = "#E18727", "IFN-responsive" = "#7876B1",
                "MHC-II" = "#BC3C29", "Proliferating" = "#20854E")

## =========================================================================
## Gene sets (all in one place; primary sources)
## =========================================================================
## Microglial states (primary sources):
##   Homeostatic : genes downregulated in stage 1 DAM, Keren-Shaul et al. 2017 Cell 169:1276, Fig. 6 (Cx3cr1, P2ry12,
##                 Tmem119) and text p.1286 ("Cx3cr1 and P2ry12/P2ry13"); same homeostatic markers in Sala Frigerio
##                 et al. 2019 Cell Rep 27:1293 (Tmem119, P2ry12, Cx3cr1). Txnip and Glul (also down in DAM, Keren-Shaul
##                 Fig. 5F) are NOT used: Txnip is in the Marsh et al. 2022 dissociation signature.
##   DAM         : Keren-Shaul et al. 2017 Fig. 6, stage 1 up (Tyrobp, Ctsb, Ctsd, Apoe, B2m, Fth1, Lyz2) and stage 2 up
##                 (Trem2, Axl, Cst7, Ctsl, Lpl, Cd9, Csf1, Ccl6, Itgax, Clec7a, Lilrb4 [= Lilrb4a], Timp2) - exact.
##   IFN         : Sala Frigerio et al. 2019 text (Ifit2, Ifit3, Ifitm3, Irf7, Oasl2) plus genes up in Ifn-responsive vs
##                 homeostatic mouse microglia in Marsh et al. 2022 Suppl. Table 15 (FDR < 1e-100: Isg15, Rtp4, Usp18,
##                 Stat1, Bst2). Ifit1 removed (named in neither source).
##   MHCII       : Sala Frigerio et al. 2019, ARM MHC class II genes (Cd74, H2-Ab1, H2-Aa) and H2-Eb1 (up in ARMs).
##   Prolif      : Sala Frigerio et al. 2019, cycling/proliferating microglia (Top2a, Mcm2, Tubb5, Mki67, Cdk1).
genes_state <- list(
  Homeostatic = c("P2ry12", "P2ry13", "Tmem119", "Cx3cr1"),
  DAM         = c("Tyrobp", "Ctsb", "Ctsd", "Apoe", "B2m", "Fth1", "Lyz2",                           # stage 1
                  "Trem2", "Axl", "Cst7", "Ctsl", "Lpl", "Cd9", "Csf1", "Ccl6", "Itgax", "Clec7a",
                  "Lilrb4a", "Timp2"),                                                                # stage 2
  IFN         = c("Ifit2", "Ifit3", "Ifitm3", "Irf7", "Oasl2", "Isg15", "Rtp4", "Usp18", "Stat1", "Bst2"),
  MHCII       = c("Cd74", "H2-Ab1", "H2-Aa", "H2-Eb1"),
  Prolif      = c("Top2a", "Mcm2", "Tubb5", "Mki67", "Cdk1"))
## Note: genes absent from the count matrix are reported by present() and dropped (Clec7a is not in this object, so the
## DAM set has 18 of the 19 Keren-Shaul genes).
## Identity and contamination (canonical markers; none reported as microglial in AD models; Flt1 excluded because
## microglia express VEGFR1, Ryu et al. 2009 J Neurosci 29:3; MHC-II genes deliberately NOT used for removal)
genes_qc <- list(
  MicroID   = c("P2ry12", "Tmem119", "Sall1", "Hexb", "Cx3cr1", "Csf1r", "Fcrls", "Siglech", "C1qa", "Ctss"),
  PanMicro  = c("Hexb", "Csf1r", "C1qa", "Ctss", "Cx3cr1"),        # kept by DAM microglia (identity test, reported)
  Neuron    = c("Snap25", "Syt1", "Rbfox3", "Meg3", "Snhg11", "Grin2b", "Eno2", "Syn2", "Camk2b", "Gria2",
                "Slc17a7", "Nrxn1", "Olfm1", "Nrgn", "Chgb", "Snca", "Vsnl1", "Thy1"),
  EndoAstro = c("Cldn5", "Ptprb", "Slco1a4", "Ly6c1", "Gpr37l1", "Atp1b2", "Aqp4"),
  Oligo     = c("Plp1", "Mbp", "Mobp", "Mog"),
  BAM       = c("Mrc1", "Lyve1", "Cd163", "Pf4", "F13a1", "Ms4a7"),   # Ms4a7 also monocyte-derived macrophages
  OtherImm  = c("Ccr2", "Ly6c2", "S100a8", "S100a9", "Cd3e", "Cd79a", "Nkg7"),
  ChP       = c("Ttr", "Kl", "Folr1"))
## Dissociation (ex vivo) activation genes: Marsh et al. 2022 list if provided, otherwise provisional list
## Marsh et al. 2022 Supplementary Table 4 ("Gene module scoring gene lists"; saved as CSV in obj_dir):
##   ex vivo activation = union of "All CNS cells activation score" (19 genes) and "Microglia/myeloid shared
##   activation score" (25 genes) = 34 genes; microglial identity score = 18 genes (used for MicroID if present).
##   Supplementary Table 20 (full exAM-vs-microglia MAST table) was NOT used: it also contains DAM genes (Cd9, Trem2, Ctsd, Lgmn).
ident_file <- file.path(obj_dir, "Marsh2022_microglia_identity_genes.csv")
if (file.exists(ident_file)) genes_qc$MicroID <- unique(read.csv(ident_file)$gene)
exvivo_file <- file.path(obj_dir, "Marsh2022_exvivo_genes.csv")
exvivo_genes <- if (file.exists(exvivo_file)) unique(read.csv(exvivo_file)$gene) else {
  ## The published analysis used the Marsh et al. 2022 list: copy resources/*.csv into microglia/data/ first.
  stop("Marsh2022_exvivo_genes.csv not found in ", obj_dir, ": copy it from resources/ (the provisional list below is not the published analysis)")
  c("Fos", "Fosb", "Jun", "Junb", "Jund", "Egr1", "Egr2", "Egr3", "Atf3", "Ier2", "Ier3", "Ier5", "Nr4a1", "Dusp1",
    "Dusp2", "Dusp5", "Dusp6", "Dusp8", "Klf2", "Klf4", "Klf6", "Zfp36", "Btg2", "Hspa1a", "Hspa1b", "Hspa5", "Hsph1",
    "Gadd45b", "Gadd45g", "Ifrd1", "Maff", "Nfkbia", "Nfkbiz", "Nfkbid", "Tnfaip2", "Tnfaip3", "Icam1", "Il1a", "Il1b",
    "Tnf", "Cxcl2", "Cxcl10", "Ccl3", "Ccl4", "Socs3", "Rgs1", "Rgs2", "Sgk1", "Pim1", "Bcl3", "Batf", "Mir155hg",
    "Sdc4", "Gch1", "Plk2", "Ppp1r15a") }

## =========================================================================
## 1) Load microglia and describe QC (no additional per-cell filter)
## =========================================================================
load(file.path(data_dir, "app_micro6m.RData"))                 # -> app_micro6m (script 06)
mg <- app_micro6m; rm(app_micro6m)
DefaultAssay(mg) <- "RNA"
mg <- tryCatch(JoinLayers(mg), error = function(e) mg)
## remove atlas-level graphs/reductions (computed on all hippocampal cells; recomputed for microglia below)
mg@graphs <- list(); mg@neighbors <- list(); for (r in Reductions(mg)) mg[[r]] <- NULL
stopifnot(all(mg$nCount_RNA > 0), all(mg$nFeature_RNA > 0))

grp <- as.character(mg$group)
mg$group    <- factor(grp, levels = c("M_WT", "M_KO", "F_WT", "F_KO"))
mg$sex      <- factor(ifelse(substr(grp, 1, 1) == "M", "M", "F"), levels = c("M", "F"))
mg$genotype <- factor(ifelse(grepl("KO", grp), "KO", "WT"), levels = c("WT", "KO"))
mg$sex_lab  <- factor(ifelse(mg$sex == "M", "Males", "Females"), levels = c("Males", "Females"))
mg$geno_lab <- factor(ifelse(mg$genotype == "KO", "AppNL-G-F/Esr2KO", "AppNL-G-F"), levels = names(geno_fill))
stopifnot(!anyNA(mg$group))
present <- function(v) { v2 <- v[v %in% rownames(mg)]
  if (length(setdiff(v, v2))) message("  not in object: ", paste(setdiff(v, v2), collapse = ", ")); v2 }
genes_state <- lapply(genes_state, present); genes_qc <- lapply(genes_qc, present); exvivo_genes <- present(exvivo_genes)

cnt <- LayerData(mg, assay = "RNA", layer = "counts")
mg$pct_ribo    <- 100 * colSums(cnt[grep("^Rp[sl]", rownames(mg)), ]) / colSums(cnt)
mg$pct_ambient <- 100 * colSums(cnt[c(genes_qc$Neuron, genes_qc$EndoAstro, genes_qc$Oligo, genes_qc$ChP), ]) / colSums(cnt)
mg$complexity  <- log10(mg$nFeature_RNA) / log10(mg$nCount_RNA)

qc_summary <- mg@meta.data %>% dplyr::group_by(group) %>% dplyr::summarise(
  n_cells = dplyr::n(), median_UMI = median(nCount_RNA), median_genes = median(nFeature_RNA),
  median_pct_mt = round(median(percent.mt), 2), median_pct_ribo = round(median(pct_ribo), 2), .groups = "drop")
wcsv(qc_summary, "S1_QC_summary_by_group.csv"); print(qc_summary)
p_qc <- VlnPlot(mg, c("nCount_RNA", "nFeature_RNA", "percent.mt"), group.by = "group", pt.size = 0, ncol = 3, log = FALSE)
save_plot(p_qc, "S1_QC_violins_by_group", 18, 7)
p_hist <- ggplot(mg@meta.data, aes(log10(nCount_RNA))) + geom_histogram(bins = 80, fill = "grey40") +
  facet_wrap(~ group, nrow = 1) + theme_ms() + labs(x = "log10 UMIs per cell", y = "Cells")
save_plot(p_hist, "S1_QC_UMI_distribution_by_group", 18, 5)

## =========================================================================
## 2) Signature scores, normalisation, variable genes, scaling, PCA (as scripts 12 and 14)
## =========================================================================
mg <- NormalizeData(mg, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
mg <- AddModuleScore_UCell(mg, features = c(genes_state, genes_qc[c("MicroID", "PanMicro", "Neuron", "EndoAstro",
                           "Oligo", "BAM", "OtherImm")], list(ExVivo = exvivo_genes)), ncores = 1)

preprocess <- function(o) {
  o[["RNA"]] <- split(o[["RNA"]], f = o$group)
  o <- NormalizeData(o, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  o <- FindVariableFeatures(o, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  VariableFeatures(o) <- setdiff(VariableFeatures(o), exvivo_genes)       # dissociation genes do not drive PCA
  o <- ScaleData(o, vars.to.regress = c("percent.mt", "ExVivo_UCell"), verbose = FALSE)
  RunPCA(o, verbose = FALSE)
}
choose_pcs <- function(o) {                                                # same rule as scripts 12 and 14
  pct <- o[["pca"]]@stdev / sum(o[["pca"]]@stdev) * 100; cumu <- cumsum(pct)
  co1 <- which(cumu > 90 & pct < 5)[1]
  co2 <- sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1), decreasing = TRUE)[1] + 1
  1:min(co1, co2)
}
mg <- preprocess(mg)
pcs_use <- choose_pcs(mg); message("PCs used: 1-", max(pcs_use)); log_decision("PCs (before cleaning): 1-", max(pcs_use))
save_plot(ElbowPlot(mg, ndims = 40) + geom_vline(xintercept = max(pcs_use), linetype = 2) + theme_ms(), "S2_ElbowPlot", 9, 7)

## =========================================================================
## 3) Integration benchmark (identical input): none, Harmony, CCA, RPCA, FastMNN
##    Each group is one library, so batch = biology: biological conservation is judged first, mixing second.
## =========================================================================
copy_red <- function(o, from, to) {                     # copy a reduction under a new name with a unique key
  o[[to]] <- CreateDimReducObject(embeddings = Embeddings(o, from), assay = DefaultAssay(o),
                                  key = paste0(gsub("[^A-Za-z]", "", to), "_"))
  o
}
integrate <- function(o, method, red_name) {
  if (method == "none") return(copy_red(o, "pca", red_name))
  fun <- switch(method, harmony = HarmonyIntegration, cca = CCAIntegration, rpca = RPCAIntegration,
                mnn = SeuratWrappers::FastMNNIntegration)
  if (method == "mnn") IntegrateLayers(o, method = fun, new.reduction = red_name, verbose = FALSE)
  else IntegrateLayers(o, method = fun, orig.reduction = "pca", new.reduction = red_name, verbose = FALSE)
}
methods <- c("none", "harmony", "cca", "rpca")
if (requireNamespace("SeuratWrappers", quietly = TRUE) && requireNamespace("batchelor", quietly = TRUE)) methods <- c(methods, "mnn")
for (m in methods) mg <- integrate(mg, m, paste0("int.", m))
mg <- JoinLayers(mg)                                       # marker tests below need joined layers

benchmark <- function(o, methods, dims) {
  share <- prop.table(table(o$group)); out <- list(); cl_store <- list()
  for (m in methods) {
    red <- paste0("int.", m); d <- seq_len(min(max(dims), ncol(Embeddings(o, red)))); emb <- Embeddings(o, red)[, d]
    idx <- Indices(FindNeighbors(emb, k.param = k_nn, return.neighbor = TRUE, verbose = FALSE))[, -1, drop = FALSE]
    g <- as.character(o$group)
    same <- rowMeans(matrix(g[idx], nrow = nrow(idx)) == g); exp_same <- as.numeric(share[g])
    mixing <- 1 - pmax(0, (same - exp_same) / (1 - exp_same))
    knn_r <- sapply(c(DAM = "DAM_UCell", IFN = "IFN_UCell", MHCII = "MHCII_UCell", Homeostatic = "Homeostatic_UCell"),
                    function(sc) { v <- o@meta.data[[sc]]; cor(v, rowMeans(matrix(v[idx], nrow = nrow(idx))), method = "spearman") })
    o <- FindNeighbors(o, reduction = red, dims = d, graph.name = paste0(m, c("_nn", "_snn")), verbose = FALSE)
    dmat <- dist(emb)
    for (r in c(0.2, 0.3, 0.4, 0.6)) {
      cn <- paste0(m, "_res", r)
      o <- FindClusters(o, graph.name = paste0(m, "_snn"), resolution = r, cluster.name = cn, verbose = FALSE)
      cl <- o@meta.data[[cn]]; cl_store[[cn]] <- cl
      top_z <- sapply(c(DAM = "DAM_UCell", IFN = "IFN_UCell", MHCII = "MHCII_UCell", Prolif = "Prolif_UCell"),
                      function(sc) { v <- o@meta.data[[sc]]; max(tapply(v, cl, mean) - mean(v)) / sd(v) })
      ko <- tapply(o$genotype == "KO", cl, mean)
      out[[cn]] <- tibble(method = m, resolution = r, n_clusters = nlevels(cl),
        silhouette = if (nlevels(cl) > 1) mean(silhouette(as.integer(cl), dmat)[, "sil_width"]) else NA_real_,
        median_group_mixing = median(mixing),
        knn_r_DAM = knn_r[["DAM"]], knn_r_IFN = knn_r[["IFN"]], knn_r_MHCII = knn_r[["MHCII"]],
        knn_r_Homeostatic = knn_r[["Homeostatic"]],
        top_z_DAM = top_z[["DAM"]], top_z_IFN = top_z[["IFN"]], top_z_MHCII = top_z[["MHCII"]], top_z_Prolif = top_z[["Prolif"]],
        n_genotype_segregated = sum(ko > 0.8 | ko < 0.2))
    }
    o <- RunUMAP(o, reduction = red, dims = d, reduction.name = paste0("umap.", m), verbose = FALSE)
  }
  list(o = o, metrics = bind_rows(out), clusters = cl_store)
}
bm <- benchmark(mg, methods, pcs_use); mg <- bm$o
wcsv(bm$metrics, "S3_integration_benchmark.csv"); print(bm$metrics, n = Inf, width = Inf)
ari <- outer(methods, methods, Vectorize(function(a, b) adjustedRandIndex(bm$clusters[[paste0(a, "_res0.3")]], bm$clusters[[paste0(b, "_res0.3")]])))
dimnames(ari) <- list(methods, methods); wcsv(as.data.frame(round(ari, 3)) %>% rownames_to_column("method"), "S3_integration_ARI_res0.3.csv")
print(round(ari, 2))
for (m in methods) {
  u <- paste0("umap.", m)
  p <- (rasterise(DimPlot(mg, reduction = u, group.by = "group", shuffle = TRUE, pt.size = 0.2), dpi = 300) + ggtitle(paste(m, "- group"))) |
       (rasterise(DimPlot(mg, reduction = u, group.by = paste0(m, "_res0.4"), label = TRUE, pt.size = 0.2), dpi = 300) + NoLegend() + ggtitle("clusters res 0.4")) |
       rasterise(FeaturePlot(mg, "DAM_UCell", reduction = u, pt.size = 0.2, order = TRUE), dpi = 300) |
       rasterise(FeaturePlot(mg, "IFN_UCell", reduction = u, pt.size = 0.2, order = TRUE), dpi = 300) |
       rasterise(FeaturePlot(mg, "MHCII_UCell", reduction = u, pt.size = 0.2, order = TRUE), dpi = 300) |
       rasterise(FeaturePlot(mg, "nCount_RNA", reduction = u, pt.size = 0.2, order = TRUE), dpi = 300)
  save_plot(p, paste0("S3_UMAP_", m), 54, 9)
  save_plot(rasterise(DimPlot(mg, reduction = u, group.by = paste0(m, "_res0.4"), split.by = "group", label = TRUE, pt.size = 0.3), dpi = 300),
            paste0("S3_UMAP_", m, "_split_by_group"), 36, 9)
}

## ---- CHECKPOINT 1: choose the integration method from S3 tables and UMAPs ----
if (is.na(integration_method)) stop("CHECKPOINT 1: review S3_integration_benchmark.csv, S3_integration_ARI_res0.3.csv ",
                                    "and S3_UMAP_*; set integration_method at the top and rerun.")
log_decision("Integration method: ", integration_method)
mg <- copy_red(mg, paste0("int.", integration_method), "integrated")

## =========================================================================
## 4) Clustering for cluster-level QC (chosen integration, res = qc_res)
## =========================================================================
mg <- FindNeighbors(mg, reduction = "integrated", dims = pcs_use, verbose = FALSE)
mg <- FindClusters(mg, resolution = qc_res, cluster.name = "qc_cluster", verbose = FALSE)
mg <- FindClusters(mg, resolution = 1.0, cluster.name = "qc_fine", verbose = FALSE)   # sub-clusters for the rescue check
mg <- RunUMAP(mg, reduction = "integrated", dims = pcs_use, reduction.name = "umap.int", verbose = FALSE)

## =========================================================================
## 5) Cluster-level QC: is each cluster low quality, non-microglial, or a microglial state?
## =========================================================================
## 1 identity at matched depth: % detection of identity genes vs high-quality microglia (>= 2,500 UMIs, the
##   density minimum between the two UMI modes) downsampled to the cluster's median UMI (ratio ~1 = intact)
## 2 ambient fraction, 3 mitochondrial / ribosomal, 4 complexity, 5 specific markers (technical genes removed),
## 6 spread across the four libraries. Non-microglial clusters (BAM, other immune) are identified by marker z-scores.
cl <- mg$qc_cluster; cl_lv <- levels(cl)
hq <- colnames(mg)[mg$nCount_RNA >= 2500]
ident_ratio <- function(genes, cells, target, ref) {
  ds <- SampleUMI(cnt[, ref], max.umi = target, upsample = FALSE)
  mean(Matrix::rowMeans(cnt[genes, cells, drop = FALSE] > 0)) / mean(Matrix::rowMeans(ds[genes, , drop = FALSE] > 0))
}
set.seed(1)
ident_tbl <- purrr::map_dfr(cl_lv, function(k) {
  cells <- colnames(mg)[cl == k]; target <- round(median(mg$nCount_RNA[cells])); ref <- sample(hq, min(500, length(hq)))
  tibble::tibble(cluster = k, target_UMI = target,
                 ident_ratio_all = round(ident_ratio(genes_qc$MicroID, cells, target, ref), 2),
                 ident_ratio_pan = round(ident_ratio(genes_qc$PanMicro, cells, target, ref), 2))
})
zc <- function(sc) { v <- mg@meta.data[[sc]]; as.numeric(round((tapply(v, cl, mean) - mean(v)) / sd(v), 2)) }   # as.numeric: tapply returns a 1D array
excl <- unique(c(grep("^mt-|^Rp[sl]", rownames(mg), value = TRUE), unlist(genes_qc[c("Neuron", "EndoAstro", "Oligo", "ChP")]),
                 exvivo_genes, "Malat1", "Xist", "Tsix"))
Idents(mg) <- "qc_cluster"
mk <- FindAllMarkers(mg, only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.5, verbose = FALSE) %>%
  dplyr::filter(p_val_adj < 0.05, !gene %in% excl) %>% dplyr::mutate(cluster = as.character(cluster))
wcsv(mk, "S5_cluster_markers_technical_genes_removed.csv")
top_mk <- mk %>% dplyr::group_by(cluster) %>% dplyr::slice_max(avg_log2FC, n = 15, with_ties = FALSE) %>%
  dplyr::summarise(top_markers = paste(gene, collapse = ", "), .groups = "drop") %>%
  dplyr::left_join(dplyr::count(mk, cluster, name = "n_markers"), by = "cluster")
qc_tbl <- mg@meta.data %>% dplyr::mutate(cluster = as.character(qc_cluster)) %>% dplyr::group_by(cluster) %>%
  dplyr::summarise(n = dplyr::n(), median_UMI = median(nCount_RNA), median_genes = median(nFeature_RNA),
                   pct_ambient = round(median(pct_ambient), 2), pct_mt = round(median(percent.mt), 2),
                   pct_ribo = round(median(pct_ribo), 2), complexity = round(median(complexity), 3),
                   M_WT = round(100 * mean(group == "M_WT")), M_KO = round(100 * mean(group == "M_KO")),
                   F_WT = round(100 * mean(group == "F_WT")), F_KO = round(100 * mean(group == "F_KO")), .groups = "drop") %>%
  dplyr::left_join(ident_tbl, by = "cluster") %>%
  dplyr::left_join(tibble::tibble(cluster = cl_lv, z_BAM = zc("BAM_UCell"), z_OtherImm = zc("OtherImm_UCell"),
                                  z_Neuron = zc("Neuron_UCell"), z_EndoAstro = zc("EndoAstro_UCell"),
                                  z_DAM = zc("DAM_UCell"), z_IFN = zc("IFN_UCell"), z_MHCII = zc("MHCII_UCell"),
                                  z_Prolif = zc("Prolif_UCell")), by = "cluster") %>%
  dplyr::left_join(top_mk, by = "cluster") %>%
  dplyr::mutate(n_markers = tidyr::replace_na(n_markers, 0L),
                non_microglial = z_BAM > 1 | z_OtherImm > 1,
                technical_sig  = pct_ambient > 2 * median(mg$pct_ambient) | pct_mt > 2 * median(mg$percent.mt) |
                                 pct_ribo < 0.5 * median(mg$pct_ribo) | complexity < quantile(mg$complexity, 0.1),
                suggested = dplyr::case_when(non_microglial ~ "remove: non-microglial",
                                             ident_ratio_all < 0.8 & technical_sig ~ "review: possible low quality",
                                             TRUE ~ "keep")) %>%
  dplyr::arrange(as.numeric(cluster))
wcsv(qc_tbl, "S5_cluster_QC_table.csv"); print(qc_tbl, n = Inf, width = Inf)

p5a <- rasterise(DimPlot(mg, reduction = "umap.int", group.by = "qc_cluster", label = TRUE, pt.size = 0.3), dpi = 300) + theme_ms() |
       rasterise(FeaturePlot(mg, "nCount_RNA", reduction = "umap.int", order = TRUE, pt.size = 0.3), dpi = 300) |
       rasterise(DimPlot(mg, reduction = "umap.int", group.by = "group", shuffle = TRUE, pt.size = 0.3), dpi = 300) + theme_ms()
save_plot(p5a, "S5_QC_clusters_UMAP", 30, 9)
p5b <- VlnPlot(mg, c("nCount_RNA", "percent.mt", "pct_ribo", "pct_ambient"), group.by = "qc_cluster", pt.size = 0, ncol = 4)
save_plot(p5b, "S5_QC_metrics_by_cluster", 30, 8)
p5c <- DotPlot(mg, group.by = "qc_cluster", features = unique(c(genes_qc$MicroID, "Snap25", "Meg3", "Camk2b", "Plp1", "Cldn5",
               "Aqp4", "Ttr", "Mrc1", "Ms4a7", "Cd163", "Ccr2", "Cst7", "Itgax", "Cd74", "H2-Aa", "Ifit3", "Isg15", "Mki67"))) +
  RotatedAxis() + theme_ms() + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), legend.position = "right")
save_plot(p5c, "S5_QC_identity_and_contamination_markers", 26, 9)

## ---- CHECKPOINT 2: decide which clusters to remove (low quality or non-microglial) ----
if (is.null(drop_clusters)) stop("CHECKPOINT 2: review S5_cluster_QC_table.csv, S5_cluster_markers_technical_genes_removed.csv ",
                                 "and S5_QC_* plots; set drop_clusters at the top (character(0) for none) and rerun.")
log_decision("Clusters removed at qc_res ", qc_res, ": ", paste(drop_clusters, collapse = ", "))
removed <- qc_tbl %>% dplyr::filter(cluster %in% drop_clusters)
wcsv(removed, "S5_removed_clusters.csv")
## sub-cluster check inside clusters proposed for removal (shallow but intact microglia or a hidden state?)
fine_chk <- mg@meta.data %>% dplyr::filter(as.character(qc_cluster) %in% drop_clusters) %>%
  dplyr::group_by(qc_cluster, qc_fine) %>%
  dplyr::summarise(n = dplyr::n(), median_UMI = median(nCount_RNA), pct_ribo = round(median(pct_ribo), 1),
                   MicroID = round(mean(MicroID_UCell), 3), DAM = round(mean(DAM_UCell), 3), .groups = "drop")
wcsv(fine_chk, "S5_subcluster_check_in_removed_clusters.csv"); print(fine_chk, n = Inf)
log_decision("Rescued sub-clusters (qc_fine): ", paste(rescue_fine, collapse = ", "))
## guards: cluster numbering can change if inputs or package versions change; stop if a dropped cluster looks like a
## clean microglial cluster, or if a rescued sub-cluster is not high quality
stopifnot("a dropped cluster is classified 'keep' - check cluster numbering" =
            all(qc_tbl$suggested[qc_tbl$cluster %in% drop_clusters] != "keep"))
if (length(rescue_fine)) stopifnot("a rescued sub-cluster has median UMI < 2,500 - check numbering" =
            all(fine_chk$median_UMI[fine_chk$qc_fine %in% rescue_fine & fine_chk$n >= 10] >= 2500))
rm_cells <- colnames(mg)[as.character(mg$qc_cluster) %in% drop_clusters & !as.character(mg$qc_fine) %in% rescue_fine]
write.csv(data.frame(barcode = rm_cells, qc_cluster = as.character(mg$qc_cluster[rm_cells]),
                     group = as.character(mg$group[rm_cells])),
          file.path(out_dir, "S5_removed_cell_barcodes.csv"), row.names = FALSE)
retention <- as.data.frame.matrix(table(group = mg$group, kept = !colnames(mg) %in% rm_cells)) %>%
  tibble::rownames_to_column("group") %>% dplyr::mutate(pct_kept = round(100 * `TRUE` / (`TRUE` + `FALSE`), 1))
wcsv(retention, "S5_retention_by_group.csv"); print(retention)

## =========================================================================
## 6) Re-process the retained microglia with the chosen integration; resolution sweep
## =========================================================================
mg <- subset(mg, cells = setdiff(colnames(mg), rm_cells))
mg@graphs <- list(); mg@neighbors <- list(); for (r in Reductions(mg)) mg[[r]] <- NULL
mg <- tryCatch(JoinLayers(mg), error = function(e) mg)
mg <- preprocess(mg)
pcs_use <- choose_pcs(mg); message("PCs used (clean): 1-", max(pcs_use)); log_decision("PCs (after cleaning): 1-", max(pcs_use))
mg <- integrate(mg, integration_method, "integrated")   # IntegrateLayers default: 30 PCA dims used for anchoring;
mg <- JoinLayers(mg)                                    # clustering/UMAP use the first pcs_use dims of the integrated space
mg <- FindNeighbors(mg, reduction = "integrated", dims = pcs_use, verbose = FALSE)
mg <- FindClusters(mg, resolution = res_vec, verbose = FALSE)
mg <- RunUMAP(mg, reduction = "integrated", dims = pcs_use, reduction.name = "umap.int", verbose = FALSE)
cnt <- LayerData(mg, assay = "RNA", layer = "counts")

dmat <- dist(Embeddings(mg, "integrated")[, pcs_use])
state_sc <- c(DAM = "DAM_UCell", IFN = "IFN_UCell", MHCII = "MHCII_UCell", Prolif = "Prolif_UCell")
sweep <- purrr::map_dfr(res_vec, function(r) {
  cl <- mg@meta.data[[paste0("RNA_snn_res.", r)]]
  zt <- sapply(state_sc, function(sc) { v <- mg@meta.data[[sc]]; m <- tapply(v, cl, mean); n <- table(cl)
                c(z = (max(m) - mean(v)) / sd(v), n = as.numeric(n[which.max(m)])) })
  ko <- tapply(mg$genotype == "KO", cl, mean)
  tibble(resolution = r, n_clusters = nlevels(cl), silhouette = mean(silhouette(as.integer(cl), dmat)[, "sil_width"]),
         DAM_z = zt["z", "DAM"], DAM_n = zt["n", "DAM"], IFN_z = zt["z", "IFN"], IFN_n = zt["n", "IFN"],
         MHCII_z = zt["z", "MHCII"], MHCII_n = zt["n", "MHCII"], Prolif_z = zt["z", "Prolif"], Prolif_n = zt["n", "Prolif"],
         n_genotype_segregated = sum(ko > 0.8 | ko < 0.2))
})
wcsv(sweep, "S6_resolution_sweep.csv"); print(sweep, width = Inf)

## ---- CHECKPOINT 3: choose the clustering resolution ----
if (is.na(final_res)) stop("CHECKPOINT 3: review S6_resolution_sweep.csv; set final_res at the top and rerun.")
log_decision("Final resolution: ", final_res)
mg$micro_cluster <- mg@meta.data[[paste0("RNA_snn_res.", final_res)]]

## =========================================================================
## 7) State assignment at the cluster level (criterion as astrocytes: z > 0.5 SD, one-sided Wilcoxon, BH < 0.05)
## =========================================================================
cl <- mg$micro_cluster
clus_tbl <- purrr::map_dfr(names(state_sc), function(s) {
  v <- mg@meta.data[[state_sc[[s]]]]
  tibble(cluster = levels(cl), signature = s, n = as.integer(table(cl)[levels(cl)]),
         z = sapply(levels(cl), function(k) (mean(v[cl == k]) - mean(v)) / sd(v)),
         p = sapply(levels(cl), function(k) wilcox.test(v[cl == k], v[cl != k], alternative = "greater")$p.value))
}) %>% dplyr::mutate(p_adj = p.adjust(p, "BH"), pass = p_adj < 0.05 & z > 0.5)
wcsv(clus_tbl, "S7_cluster_state_scores.csv"); print(clus_tbl, n = Inf)
lab <- c(DAM = "DAM", IFN = "IFN-responsive", MHCII = "MHC-II", Prolif = "Proliferating")
st <- clus_tbl %>% dplyr::filter(pass) %>% dplyr::group_by(cluster) %>% dplyr::slice_max(z, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
state_map <- setNames(rep("Homeostatic", nlevels(cl)), levels(cl)); state_map[st$cluster] <- lab[st$signature]
mg$micro_state <- setNames(factor(unname(state_map[as.character(cl)]), levels = intersect(names(state_cols), unique(state_map))), colnames(mg))
print(table(cluster = cl, state = mg$micro_state)); print(table(mg$micro_state, mg$group))

## MHC-II-high microglia at the cell level (Cd74, H2-Aa and H2-Ab1 all detected; does not depend on clustering)
mhc <- present(c("Cd74", "H2-Aa", "H2-Ab1"))
mg$MHCII_high <- unname(Matrix::colSums(cnt[mhc, ] > 0) == length(mhc))

## =========================================================================
## 8) Figures (Supplemental Fig. 16A-F)
## =========================================================================
pA <- rasterise(DimPlot(mg, reduction = "umap.int", group.by = "micro_state", pt.size = 0.6), dpi = 600) +
  scale_colour_manual(values = state_cols) + theme_ms() + labs(title = "Microglial states")
save_plot(pA, "Fig_A_states_UMAP", 9, 8)
pB <- rasterise(DimPlot(mg, reduction = "umap.int", group.by = "micro_state", split.by = "group", pt.size = 0.5), dpi = 600) +
  scale_colour_manual(values = state_cols) + theme_ms() + labs(title = "States by group")
save_plot(pB, "Fig_B_states_split_by_group", 18, 6)
dot_genes <- present(c("P2ry12", "Tmem119", "Cx3cr1", "Apoe", "Tyrobp", "Cst7", "Lpl", "Itgax", "Cd9",
                       "Ifit3", "Irf7", "Isg15", "Cd74", "H2-Aa", "H2-Ab1", "Mki67", "Top2a"))
pC <- DotPlot(mg, features = dot_genes, group.by = "micro_state", dot.scale = 5) + RotatedAxis() + theme_ms() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), legend.position = "right") +
  labs(x = NULL, y = NULL, title = "Microglial state markers")
save_plot(pC, "Fig_C_state_markers_dotplot", 16, 6.5)
## Portrait version (genes as rows, states as columns) to sit in the same row as panels A and B; same genes, same data
pC_port <- DotPlot(mg, features = rev(dot_genes), group.by = "micro_state", dot.scale = 3.5) + coord_flip() + theme_ms(base_size = 6) +
  theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom", legend.box = "vertical", legend.title = element_text(size = 5.5),
        legend.text = element_text(size = 5), legend.key.size = unit(0.25, "cm"), legend.spacing.y = unit(0.05, "cm")) +
  guides(colour = guide_colourbar(title = "Average expression", title.position = "top", barwidth = unit(2.2, "cm"), barheight = unit(0.2, "cm")),
         size = guide_legend(title = "% expressing", title.position = "top", nrow = 1)) +
  labs(x = NULL, y = NULL, title = "State markers")
save_plot(pC_port, "Fig_C_state_markers_dotplot_portrait", 6, 9.5)
## Panel C (Suppl Fig 16C) at final print size for the plate (50.495 x 52.557 mm, portrait)
pC_print <- DotPlot(mg, features = rev(dot_genes), group.by = "micro_state", dot.scale = 2.6) + coord_flip() +
  theme_classic(base_size = 5) +
  theme(text = element_text(family = "Arial", colour = "black", size = 5),
        axis.text.y = element_text(face = "italic", size = 5, colour = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 5, colour = "black"),
        axis.line = element_line(linewidth = 0.2), axis.ticks = element_line(linewidth = 0.2), axis.ticks.length = unit(0.5, "mm"),
        legend.position = "right", legend.box = "vertical", legend.title = element_text(size = 4.5),
        legend.text = element_text(size = 4), legend.key.size = unit(1.8, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, -2), plot.margin = margin(1, 1, 1, 1)) +
  guides(colour = guide_colourbar(title = "Avg.\nexpr.", barwidth = unit(1.2, "mm"), barheight = unit(9, "mm")),
         size = guide_legend(title = "%\nexpr.")) +
  labs(x = NULL, y = NULL)
ggsave(file.path(out_dir, "Fig_C_state_markers_dotplot_print_50x53mm.pdf"), pC_print, device = cairo_pdf,
       width = 50.495, height = 52.557, units = "mm")
ggsave(file.path(out_dir, "Fig_C_state_markers_dotplot_print_50x53mm.png"), pC_print,
       width = 50.495, height = 52.557, units = "mm", dpi = 600, bg = "white")

prop_df <- mg@meta.data %>% dplyr::count(group, sex_lab, geno_lab, micro_state) %>%
  tidyr::complete(tidyr::nesting(group, sex_lab, geno_lab), micro_state, fill = list(n = 0)) %>%
  dplyr::group_by(group) %>% dplyr::mutate(total = sum(n), prop = n / total) %>% dplyr::ungroup()
wcsv(prop_df, "Fig_D_state_proportions.csv")
pD <- ggplot(prop_df, aes(sex_lab, prop, fill = geno_lab)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.4, size = 2.2) +
  facet_wrap(~ micro_state, scales = "free_y", nrow = 1) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = geno_fill, labels = geno_labs) + labs(x = NULL, y = "% of microglia", fill = NULL) + theme_ms()
save_plot(pD, "Fig_D_state_proportions", 5 + 4 * nlevels(mg$micro_state), 8)
## Panel D (Suppl Fig 16D) at final print size for the plate (82.333 x 33.843 mm)
pD_print <- ggplot(prop_df, aes(sex_lab, prop, fill = geno_lab)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.4, size = 4.5 / .pt, family = "Arial") +
  facet_wrap(~ micro_state, scales = "free_y", nrow = 1) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.15))) +
  scale_fill_manual(values = geno_fill, labels = geno_labs) + labs(x = NULL, y = "% of microglia", fill = NULL) +
  theme_classic(base_size = 5) +
  theme(text = element_text(family = "Arial", colour = "black", size = 5), axis.text = element_text(colour = "black", size = 5),
        axis.line = element_line(linewidth = 0.2), axis.ticks = element_line(linewidth = 0.2), axis.ticks.length = unit(0.5, "mm"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 5.5, margin = margin(0, 0, 1, 0)),
        legend.position = "top", legend.text = element_text(size = 5), legend.key.size = unit(2, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -3, 0), plot.margin = margin(1, 1, 1, 1),
        panel.spacing = unit(1.5, "mm"))
ggsave(file.path(out_dir, "Fig_D_state_proportions_print_82x34mm.pdf"), pD_print, device = cairo_pdf,
       width = 82.333, height = 33.843, units = "mm")
ggsave(file.path(out_dir, "Fig_D_state_proportions_print_82x34mm.png"), pD_print,
       width = 82.333, height = 33.843, units = "mm", dpi = 600, bg = "white")

mhc_tbl <- mg@meta.data %>% dplyr::group_by(group, sex_lab, geno_lab) %>%
  dplyr::summarise(n = dplyr::n(), n_MHCII_high = sum(MHCII_high), pct = 100 * mean(MHCII_high), .groups = "drop")
wcsv(mhc_tbl, "Fig_E_MHCIIhigh_by_group.csv"); print(mhc_tbl)
pE <- ggplot(mhc_tbl, aes(sex_lab, pct / 100, fill = geno_lab)) + geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n_MHCII_high), position = position_dodge(width = 0.8), vjust = -0.4, size = 2.2) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = geno_fill, labels = geno_labs) + labs(x = NULL, y = "% MHC-II-high microglia", fill = NULL) + theme_ms()
save_plot(pE, "Fig_E_MHCIIhigh_by_sex_genotype", 7, 7)
## Panel E (Suppl Fig 16E) at print size, styled as one facet of panel D (same height 33.843 mm), with its own genotype
## legend stacked in two rows (the panel is too narrow for a one-row legend)
pE_print <- ggplot(mhc_tbl %>% dplyr::mutate(panel = "MHC-II-high"), aes(sex_lab, pct / 100, fill = geno_lab)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n_MHCII_high), position = position_dodge(width = 0.8), vjust = -0.4, size = 4.5 / .pt, family = "Arial") +
  facet_wrap(~ panel) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.15))) +
  scale_fill_manual(values = geno_fill, labels = geno_labs) + guides(fill = guide_legend(nrow = 2)) +
  labs(x = NULL, y = "% of microglia", fill = NULL) +
  theme_classic(base_size = 5) +
  theme(text = element_text(family = "Arial", colour = "black", size = 5), axis.text = element_text(colour = "black", size = 5),
        axis.line = element_line(linewidth = 0.2), axis.ticks = element_line(linewidth = 0.2), axis.ticks.length = unit(0.5, "mm"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 5.5, margin = margin(0, 0, 1, 0)),
        legend.position = "top", legend.justification = "left", legend.text = element_text(size = 5),
        legend.key.size = unit(2, "mm"), legend.spacing.y = unit(0.3, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -3, -4), plot.margin = margin(1, 1, 1, 1))
ggsave(file.path(out_dir, "Fig_E_MHCIIhigh_print_24x34mm.pdf"), pE_print, device = cairo_pdf, width = 24, height = 33.843, units = "mm")
ggsave(file.path(out_dir, "Fig_E_MHCIIhigh_print_24x34mm.png"), pE_print, width = 24, height = 33.843, units = "mm", dpi = 600, bg = "white")

## Signature genes, KO vs WT within each sex (all microglia, and within state)
sig_tbl <- dplyr::bind_rows(lapply(c("Homeostatic", "DAM", "IFN", "MHCII"), function(s) tibble(gene = genes_state[[s]], signature = s))) %>%
  dplyr::distinct(gene, .keep_all = TRUE) %>% dplyr::mutate(signature = dplyr::recode(signature, IFN = "IFN-responsive", MHCII = "MHC-II"))
fc_sex <- function(cells, genes, label) dplyr::bind_rows(lapply(c("M", "F"), function(sx) {
  sub <- subset(mg, cells = intersect(cells, colnames(mg)[mg$sex == sx]))
  if (min(table(factor(sub$genotype, levels = c("WT", "KO")))) < min_cells) return(NULL)
  Idents(sub) <- "genotype"
  FindMarkers(sub, ident.1 = "KO", ident.2 = "WT", features = genes, logfc.threshold = 0, min.pct = 0, verbose = FALSE) %>%
    tibble::rownames_to_column("gene") %>% dplyr::mutate(sex = sx, tested_in = label)
}))
fc_all <- fc_sex(colnames(mg), sig_tbl$gene, "all microglia")

## Fold-change dot plot of the signature genes: colour = log2 fold change KO vs WT within each sex;
##   dot size = % of cells expressing the gene (max of KO, WT); black ring = Bonferroni-adjusted P < 0.05.
fc_dot <- function(d, stem, h) {
  d <- d %>% dplyr::left_join(sig_tbl, by = "gene") %>%
    dplyr::mutate(pct = 100 * pmax(pct.1, pct.2), sig = p_val_adj < 0.05,
                  sex_lab = factor(ifelse(sex == "M", "Males", "Females"), levels = c("Males", "Females")),
                  signature = factor(signature, levels = c("Homeostatic", "DAM", "IFN-responsive", "MHC-II")),
                  gene = factor(gene, levels = rev(sig_tbl$gene)))
  wcsv(d, paste0(stem, ".csv"))
  lim <- max(abs(d$avg_log2FC[d$pct >= 10]), na.rm = TRUE)
  p <- ggplot(d, aes(sex_lab, gene)) +
    geom_point(aes(size = pct, fill = pmax(pmin(avg_log2FC, lim), -lim)), shape = 21, colour = "grey60", stroke = 0.15) +
    geom_point(data = dplyr::filter(d, sig), aes(size = pct), shape = 1, colour = "black", stroke = 0.7) +  # ring = adj. P < 0.05
    facet_grid(signature ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#B9413B", limits = c(-lim, lim),
                         name = "Log2 fold change\n(KO versus WT)") +
    scale_size_area(max_size = 4, breaks = c(10, 25, 50, 100), name = "% cells") +
    labs(x = NULL, y = NULL) + theme_ms() +
    theme(axis.text.y = element_text(face = "italic", size = 6), legend.position = "right", legend.title = element_text(size = 6),
          strip.text.y = element_text(angle = 0, hjust = 0), strip.clip = "off",
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.2))
  save_plot(p, stem, 8, h)
}
fc_dot(fc_all, "Fig_F_signature_genes_KOvsWT_by_sex", 16)

## Suppl Fig 16F (same layout as the astrocyte Fig 4G/H): male vs female log2 fold change per signature gene,
## coloured by state signature; genes detected in < 10% of cells in both sexes are omitted (listed in the CSV).
fc_scatter <- function(d, stem) {
  w <- d %>% dplyr::left_join(sig_tbl, by = "gene") %>%
    dplyr::mutate(pct = 100 * pmax(pct.1, pct.2)) %>%
    dplyr::select(gene, signature, sex, avg_log2FC, pct, p_val_adj) %>%
    tidyr::pivot_wider(names_from = sex, values_from = c(avg_log2FC, pct, p_val_adj)) %>%
    dplyr::mutate(detected = pmax(pct_M, pct_F) >= 10,
                  signature = factor(dplyr::recode(signature, "MHC-II" = "MHC-II"), levels = c("Homeostatic", "DAM", "IFN-responsive", "MHC-II")))
  wcsv(w, paste0(stem, ".csv"))
  w <- dplyr::filter(w, detected)
  lim <- max(abs(c(w$avg_log2FC_M, w$avg_log2FC_F))) * 1.1
  p <- ggplot(w, aes(avg_log2FC_F, avg_log2FC_M)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey70") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey45") +
    geom_point(aes(colour = signature), size = 1.8) +
    ggrepel::geom_text_repel(aes(label = gene), size = 2.2, fontface = "italic", family = "Arial", max.overlaps = Inf,
                             min.segment.length = 0, segment.size = 0.2) +
    scale_colour_manual(values = c(state_cols[c("Homeostatic", "DAM", "IFN-responsive")], "MHC-II" = unname(state_cols["MHC-II"]))) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) + theme_ms() +
    labs(x = "Females: log2 fold change (KO versus WT)", y = "Males: log2 fold change (KO versus WT)")
  save_plot(p, stem, 10, 10.5)
}
fc_scatter(fc_all, "Fig_F_alt_signature_genes_male_vs_female_scatter")
## Panel F (Suppl Fig 16F) at final print size (53.173 x 34.749 mm): legend on top so the plot uses the
## full width; same limits on both axes, so the dashed line is still y = x (not drawn at 45 degrees because the panel is wider than tall)
wF <- read.csv(file.path(out_dir, "Fig_F_alt_signature_genes_male_vs_female_scatter.csv")) %>% dplyr::filter(detected) %>%
  dplyr::mutate(signature = factor(signature, levels = c("Homeostatic", "DAM", "IFN-responsive", "MHC-II")))
limF <- max(abs(c(wF$avg_log2FC_M, wF$avg_log2FC_F))) * 1.1
pF_print <- ggplot(wF, aes(avg_log2FC_F, avg_log2FC_M)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") + geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey45") +
  geom_point(aes(colour = signature), size = 0.8) +
  ggrepel::geom_text_repel(aes(label = gene), size = 4 / .pt, fontface = "italic", family = "Arial", max.overlaps = Inf,
                           min.segment.length = 0, segment.size = 0.1, box.padding = 0.12, point.padding = 0.05) +
  scale_colour_manual(values = state_cols[c("Homeostatic", "DAM", "IFN-responsive", "MHC-II")], drop = FALSE) +
  coord_cartesian(xlim = c(-limF, limF), ylim = c(-limF, limF)) + guides(colour = guide_legend(nrow = 1)) +
  labs(x = "Females: log2FC (KO vs WT)", y = "Males: log2FC (KO vs WT)", colour = NULL) +
  theme_classic(base_size = 5) +
  theme(text = element_text(family = "Arial", colour = "black", size = 5), axis.text = element_text(colour = "black", size = 5),
        axis.line = element_line(linewidth = 0.2), axis.ticks = element_line(linewidth = 0.2), axis.ticks.length = unit(0.5, "mm"),
        legend.position = "top", legend.text = element_text(size = 5), legend.key.size = unit(2, "mm"),
        legend.key.spacing.x = unit(0.8, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -3, 0),
        plot.margin = margin(1, 1, 1, 1))
ggsave(file.path(out_dir, "Fig_F_scatter_print_53x35mm.pdf"), pF_print, device = cairo_pdf, width = 53.173, height = 34.749, units = "mm")
ggsave(file.path(out_dir, "Fig_F_scatter_print_53x35mm.png"), pF_print, width = 53.173, height = 34.749, units = "mm", dpi = 600, bg = "white")
within <- dplyr::bind_rows(
  fc_sex(colnames(mg)[mg$micro_state == "Homeostatic"], sig_tbl$gene[sig_tbl$signature == "Homeostatic"], "Homeostatic"),
  fc_sex(colnames(mg)[mg$micro_state == "DAM"], sig_tbl$gene[sig_tbl$signature %in% c("DAM", "MHC-II")], "DAM"))
if (nrow(within)) fc_dot(within, "Fig_F2_signature_genes_KOvsWT_within_state", 13)

## =========================================================================
## 9) Save object, parameters and session information
## =========================================================================
app_micro6m <- mg
save(app_micro6m, file = file.path(obj_dir, "app_micro6m_states.RData"))
writeLines(c(paste("integration_method:", integration_method), paste("drop_clusters:", paste(drop_clusters, collapse = ", ")),
             paste("rescue_fine:", paste(rescue_fine, collapse = ", ")), paste("cells retained:", ncol(mg)),
             paste("qc_res:", qc_res), paste("final_res:", final_res), paste("PCs:", max(pcs_use)),
             paste("ex vivo list:", ifelse(file.exists(exvivo_file), "Marsh et al. 2022", "PROVISIONAL"))),
           file.path(out_dir, "parameters_used.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done. Outputs -> ", out_dir)
