
## Oligodendrocyte lineage: cluster-level QC, integration benchmark, states and genotype effects
##
## Same framework as the microglia analysis (21_microglia_states.R).
##
## Steps:
##   1.  Load the Oligo + OPC subset (script 06) after dataset-level QC and doublet removal; no
##       additional per-cell threshold.
##   2.  Dissociation-signature score (Marsh et al. 2022, "All CNS cells activation score", 19 genes),
##       normalisation, variable genes (dissociation genes excluded), scaling, PCA.
##   3.  Integration benchmark on identical input: none, Harmony, CCA, RPCA, FastMNN.
##   4.  Clustering for cluster-level QC.
##   5.  Cluster-level QC: lineage identity (Sox10, Olig1, Olig2) relative to depth-matched
##       high-quality cells, ambient fraction, mitochondrial / ribosomal fraction, complexity, marker
##       genes, spread across libraries, marker scores of other cell types. Removed barcodes are saved.
##   6.  Re-integration, resolution sweep and a second cleaning round for a cluster that only
##       separates after re-integration.
##   7.  State assignment at the cluster level: lineage stage (Marques et al. 2016) and disease-
##       associated states (DOL, Kenigsbuch et al. 2022; DA1, DA2, IFN, Pandey et al. 2022), with the
##       criterion used for astrocytes and microglia (z > 0.5 SD, one-sided Wilcoxon, BH < 0.05);
##       candidate clusters checked against detection of the DOL-defining genes.
##   8.  Figures (Suppl Fig 16G-L): states, markers, proportions, Serpina3n+C4b+ MOL at the cell
##       level, stage and myelin genes KO vs WT within each sex; genome-wide KO vs WT in OPC and MOL
##       with library flags (Supplemental Table S15e).
##   9.  Save object, parameters and session information.
##
## Each sex x genotype group is one pooled library (3 mice): proportions and effect sizes are
## descriptive.
##
## Decisions (integration method, clusters removed, final resolution, state override) are set below
## with their evidence. Each is protected by a guard that stops the run if cluster numbering differs;
## setting a decision to NA / NULL stops the script at that checkpoint.
##
## Input:  data/app_oligo6m.RData  (Oligo + OPC subset, script 06)
##         microglia/data/Marsh2022_exvivo_genes.csv  (provided in resources/)
##         data/celltype_markers.csv  (atlas cell-type markers, script 05)
## Output: oligodendrocytes/results/  (tables, figures, decisions_log.txt, parameters_used.txt)
##         oligodendrocytes/data/app_oligo6m_states.RData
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

## ---- decisions (evidence in the S3, S5, S6 and S7 outputs) ----
integration_method <- "cca"          # Step 3: no genotype-segregated clusters at res 0.2-0.4, best COP/NFOL separation,
                                      #   mixing 0.917
drop_clusters      <- c("0", "1", "5")
                                      # Step 5: no lineage programme. Sox10 detected in 1.1 / 1.9 / 0.4% of cells (cluster 2 at
                                      #   similar depth: 22.0%), Olig1 4.1 / 14.0 / 2.7%, Mog 2.0 / 9.4 / 3.9%, but Mbp 95-99% and
                                      #   Mobp 68-87%; depth-matched identity ratio 0.096 / 0.306 / 0.065. Clusters 0 and 1:
                                      #   Malat1 0.11 / 0.10% of UMIs (clusters 2/3: 2.26 / 2.04%), closer to empty droplets than to
                                      #   mature oligodendrocytes (22a), i.e. droplets without a nucleus. Cluster 5: Malat1 1.51%,
                                      #   neuronal profile (Snap25 52.9%, Syt1 54.5%, Rbfox3 41.2%).
rescue_fine        <- character(0)    # Step 5: no sub-cluster retained (highest Sox10 detection in a sub-cluster with n >= 10: 5.56%)
drop_round2        <- c("3")          # Step 6b: cluster 3 at res 0.3 after re-integration (105 cells): neuronal top markers
                                      #   (Meg3, Nptx1, Slc12a5, Sv2b, Gad1, Thy1, Grin2b, Atp1a3, Gria1/3), Snap25 / Syt1 in 66.7%
                                      #   of cells, highest neuronal and lowest lineage-identity score at ordinary depth
round2_res         <- 0.3
final_res          <- 0.2             # Step 6: lowest resolution with all four populations, highest silhouette among
                                      #   4-cluster solutions (0.301 vs 0.279), no genotype-segregated clusters
state_override     <- c("0" = "MOL", "2" = "MOL")
                                      # Step 7 (S7b_DOL_gene_detection_by_cluster.csv): cluster 2 passed the DOL score (z 0.80),
                                      #   but DOL-defining genes rose only in proportion to depth (cluster 2 vs 0: Serpina3n 7.0 vs
                                      #   1.9%, C4b 24.5 vs 14.8%, the same ~1.7-fold as Mog 92.0 vs 55.1%; median UMIs 2,221 vs 937);
                                      #   the score was carried by Il33, Sgk1, Cd9, Cd63. Cluster 0 was labelled MFOL by a margin of
                                      #   0.04 in z without Ctps (2.0%). Both are mature oligodendrocytes.

## ---- fixed parameters ----
qc_res    <- 0.4
res_vec   <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0)
k_nn      <- 30
min_cells <- 20

## ---- paths ----
root     <- path.expand("~/Downloads/scRNA/mHPC_6m_2025")
data_dir <- file.path(root, "data")
obj_dir  <- file.path(root, "oligodendrocytes", "data")
mg_dir   <- file.path(root, "microglia", "data")                       # Marsh et al. 2022 gene lists
out_dir  <- file.path(root, "oligodendrocytes", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(obj_dir, showWarnings = FALSE, recursive = TRUE)

## ---- helpers ----
update_geom_defaults("text", list(family = "Arial"))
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
save_plot <- function(p, stem, w, h) {
  p <- to_arial(p)
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, device = cairo_pdf, width = w, height = h, units = "cm", dpi = 600)
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = w, height = h, units = "cm", dpi = 600, bg = "white")
}
wcsv <- function(x, f) write.csv(x, file.path(out_dir, f), row.names = FALSE)
log_decision <- function(...) cat(paste0(format(Sys.time(), "%F %T"), "  ", ..., "\n"),
                                  file = file.path(out_dir, "decisions_log.txt"), append = TRUE)
log_decision("==== run started (oligodendrocytes) ====")
geno_fill <- c("AppNL-G-F" = "#C9C9C9", "AppNL-G-F/Esr2KO" = "#4A4A4A")
geno_labs <- c("AppNL-G-F" = expression(italic(App)^italic("NL-G-F")),
               "AppNL-G-F/Esr2KO" = expression(italic(App)^italic("NL-G-F")*"/"*italic(Esr2)*"KO"))
## lineage colours, distinct from the microglia (#3C5488 #E18727 #7876B1 #BC3C29 #20854E) and astrocyte (#4DBBD5 #E64B35) states
state_cols <- c("OPC" = "#CC79A7", "COP" = "#E6C229", "NFOL" = "#C2A878", "MFOL" = "#A6761D",
                "MOL" = "#7A5C3E", "DOL" = "#4D4D4D", "DA1" = "#8C8C8C", "DA2" = "#B3B3B3", "IFN" = "#D9D9D9")

## =========================================================================
## Gene sets (all in one place; primary sources)
## =========================================================================
## Lineage stages: Marques et al. 2016 Science 352:1326, main text p.1326-1327 (exact genes named there)
##   OPC  : "Oligodendrocyte precursor cells coexpressed Pdgfra and Cspg4" (Fig. 2B)
##   COP  : "lacked Pdgfra and Cspg4 and expressed Neu4 and ... (Sox6, Bmp4, and Gpr17)"; migration genes Tns3 (and Fyn;
##          Fyn NOT used: broadly expressed in neurons)
##   NFOL : "expressed genes induced at early stages of differentiation (Tcf7l2 and Casr)"; ITPR2 marks committed
##          precursors and newly formed oligodendrocytes (Fig. 3)
##   MFOL : "expressed genes responsible for myelin formation (Mal, Mog, Plp1, Opalin, and Serinc5)"; Ctps = MFOL smFISH
##          marker (Fig. 2C)
##   MOL  : "expressed late oligodendrocyte differentiation genes (Klk6 and Apod) ... as well as ... Trf and Pmp22"
##   Note : Mal/Mog/Plp1 remain high in MOLs, so the MFOL score is not MFOL-specific; Ctps and Opalin carry the contrast.
## DOL   : Kenigsbuch et al. 2022 Nat Neurosci 25:876, main text p.877 (26 genes up in DOLs, adj. P < 0.01, log2FC > 1;
##          the full list is in Fig. 2f / source data and NOT in the text). Genes named in the text are used:
##          Serpina3n, C4b, H2-D1, H2-K1, B2m, Il33, Klk6, Sgk1, Cd9, Cd63. Klk6 is also a MOL gene (Marques); this inflates
##          DOL scores in all MOLs equally and does not affect the cluster-level contrast between MOLs and DOLs.
##          B2m, H2-D1, Cd9 and Cd63 are also expressed by microglia (ambient risk; checked via the KO/WT library flag).
## DA1, DA2, IFN: Pandey et al. 2022 Cell Rep 40:111189 (PDF PIIS2211124722010063). Full DE lists are in their Table S2
##          (not in the PDF); genes the main text attributes to each state are used:
##   DA1  : "MOL5/6_DA1 (with high expression of C4b, Serpina3n)" (p.5); smFISH "C4bhi Serpina3nhi DA1" (p.7); inflammatory
##          DE genes Tnfrsf1a, Hmox1, Bace2 (p.5); Klk8 (MOL2_DA1, p.6). Il1b and Tnf (also named) NOT used: microglial
##          transcripts and dissociation-induced (ambient/artefact risk); B2m NOT used here (already in the DOL set).
##   DA2  : "MOL5/6_DA2 (with high expression of Cdkn1a, Tnfrsf12a)" (p.5); EIF2 and PI3K/AKT pathway genes up in DA2:
##          Ddit3, Trib3, Bcl2, Trp53, Mdm2, Gdf15 (p.6). Atf3 NOT used (Marsh et al. 2022 dissociation gene), Itgb2 NOT
##          used (microglial), Ccnd1 NOT used (cycling OPCs).
##   IFN  : "Irf7hi IFN state" (smFISH, p.7); antigen-processing genes "robustly upregulated in the MOL5/6_IFN cluster":
##          Psmb8, Psme1, Tap1, Tapbp (p.6). Ifit and Oas members are named only as families, so none is guessed.
##   Note : DA1 and DOL share C4b and Serpina3n; both are reported, and a cluster passing both is labelled by the higher z.
genes_state <- list(
  OPC  = c("Pdgfra", "Cspg4"),
  COP  = c("Neu4", "Sox6", "Bmp4", "Gpr17", "Tns3"),
  NFOL = c("Tcf7l2", "Casr", "Itpr2"),
  MFOL = c("Mal", "Mog", "Plp1", "Opalin", "Serinc5", "Ctps"),
  MOL  = c("Klk6", "Apod", "Trf", "Pmp22"),
  DOL  = c("Serpina3n", "C4b", "H2-D1", "H2-K1", "B2m", "Il33", "Klk6", "Sgk1", "Cd9", "Cd63"),
  DA1  = c("C4b", "Serpina3n", "Tnfrsf1a", "Hmox1", "Bace2", "Klk8"),
  DA2  = c("Cdkn1a", "Tnfrsf12a", "Ddit3", "Trib3", "Bcl2", "Trp53", "Mdm2", "Gdf15"),
  IFN  = c("Irf7", "Psmb8", "Psme1", "Tap1", "Tapbp"))
disease_sigs <- c("DOL", "DA1", "DA2", "IFN")
## Myelin genes for the KO vs WT comparison (Suppl Fig 16L): Marques MFOL myelin-formation genes plus Mbp (MBP immunostaining,
## Suppl Fig 4 of the manuscript)
genes_myelin <- c("Mbp", "Plp1", "Mog", "Mal", "Opalin", "Serinc5")
## Identity and contamination (canonical markers)
##   LinID : Sox10 (lineage marker used for smFISH/IHC by Marques et al. 2016), Olig1, Olig2 (pan-lineage transcription factors)
##   VLMC  : Marques et al. 2016: VLMCs "specifically expressed Lum", pericyte-lineage Vtn, Tbx18, COL1A1 (Fig. 2D)
genes_qc <- list(
  LinID     = c("Sox10", "Olig1", "Olig2"),
  Micro     = c("Hexb", "C1qa", "Cx3cr1", "P2ry12", "Csf1r"),
  Astro     = c("Aqp4", "Gja1", "Slc1a2", "Gfap"),
  Endo      = c("Cldn5", "Flt1", "Ptprb", "Slco1a4", "Ly6c1"),
  VLMC      = c("Lum", "Vtn", "Tbx18", "Col1a1"),
  Neuron    = c("Snap25", "Syt1", "Rbfox3", "Meg3", "Snhg11", "Grin2b", "Eno2", "Syn2", "Camk2b", "Gria2",
                "Slc17a7", "Nrxn1", "Olfm1", "Nrgn", "Chgb", "Snca", "Vsnl1", "Thy1"),
  ChP       = c("Ttr", "Kl", "Folr1"))
exvivo_file <- file.path(mg_dir, "Marsh2022_exvivo_genes.csv")
stopifnot("Marsh2022_exvivo_genes.csv not found (see resources/)" = file.exists(exvivo_file))
exvivo_tbl   <- read.csv(exvivo_file)
exvivo_genes <- unique(exvivo_tbl$gene[grepl("All CNS cells", exvivo_tbl$module)])   # 19 genes
stopifnot(length(exvivo_genes) == 19)

## =========================================================================
## 1) Load and describe QC
## =========================================================================
load(file.path(data_dir, "app_oligo6m.RData"))                 # -> app_oligo6m (script 06: Oligo + OPC)
ol <- app_oligo6m; rm(app_oligo6m)
DefaultAssay(ol) <- "RNA"
ol <- tryCatch(JoinLayers(ol), error = function(e) ol)
ol@graphs <- list(); ol@neighbors <- list(); for (r in Reductions(ol)) ol[[r]] <- NULL
stopifnot(all(ol$nCount_RNA > 0), all(ol$nFeature_RNA > 0))

grp <- as.character(ol$group)
ol$group    <- factor(grp, levels = c("M_WT", "M_KO", "F_WT", "F_KO"))
ol$sex      <- factor(ifelse(substr(grp, 1, 1) == "M", "M", "F"), levels = c("M", "F"))
ol$genotype <- factor(ifelse(grepl("KO", grp), "KO", "WT"), levels = c("WT", "KO"))
ol$sex_lab  <- factor(ifelse(ol$sex == "M", "Males", "Females"), levels = c("Males", "Females"))
ol$geno_lab <- factor(ifelse(ol$genotype == "KO", "AppNL-G-F/Esr2KO", "AppNL-G-F"), levels = names(geno_fill))
stopifnot(!anyNA(ol$group))
print(table(atlas_label = ol$cell_type_short, ol$group))
present <- function(v) { v2 <- v[v %in% rownames(ol)]
  if (length(setdiff(v, v2))) message("  not in object: ", paste(setdiff(v, v2), collapse = ", ")); v2 }
genes_state <- lapply(genes_state, present); genes_qc <- lapply(genes_qc, present)
exvivo_genes <- present(exvivo_genes); genes_myelin <- present(genes_myelin)
wcsv(dplyr::bind_rows(lapply(names(genes_state), function(s) tibble(set = s, gene = genes_state[[s]]))), "S0_gene_sets_used.csv")

cnt <- LayerData(ol, assay = "RNA", layer = "counts")
amb <- unlist(genes_qc[c("Micro", "Astro", "Endo", "Neuron", "ChP")])
ol$pct_ribo    <- 100 * colSums(cnt[grep("^Rp[sl]", rownames(ol)), ]) / colSums(cnt)
ol$pct_ambient <- 100 * colSums(cnt[amb, ]) / colSums(cnt)
ol$complexity  <- log10(ol$nFeature_RNA) / log10(ol$nCount_RNA)

qc_summary <- ol@meta.data %>% dplyr::group_by(group) %>% dplyr::summarise(
  n_cells = dplyr::n(), median_UMI = median(nCount_RNA), median_genes = median(nFeature_RNA),
  median_pct_mt = median(percent.mt), median_pct_ribo = median(pct_ribo), .groups = "drop")
wcsv(qc_summary, "S1_QC_summary_by_group.csv"); print(qc_summary)
save_plot(VlnPlot(ol, c("nCount_RNA", "nFeature_RNA", "percent.mt"), group.by = "group", pt.size = 0, ncol = 3),
          "S1_QC_violins_by_group", 18, 7)
save_plot(ggplot(ol@meta.data, aes(log10(nCount_RNA))) + geom_histogram(bins = 80, fill = "grey40") +
            facet_wrap(~ group, nrow = 1) + theme_ms() + labs(x = "log10 UMIs per cell", y = "Cells"),
          "S1_QC_UMI_distribution_by_group", 18, 5)

## =========================================================================
## 2) Scores, normalisation, variable genes, scaling, PCA
## =========================================================================
ol <- NormalizeData(ol, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
ol <- AddModuleScore_UCell(ol, features = c(genes_state, genes_qc[c("LinID", "Micro", "Astro", "Endo", "VLMC", "Neuron")],
                           list(ExVivo = exvivo_genes)), ncores = 1)

preprocess <- function(o) {
  o[["RNA"]] <- split(o[["RNA"]], f = o$group)
  o <- NormalizeData(o, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  o <- FindVariableFeatures(o, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  VariableFeatures(o) <- setdiff(VariableFeatures(o), exvivo_genes)
  o <- ScaleData(o, vars.to.regress = c("percent.mt", "ExVivo_UCell"), verbose = FALSE)
  RunPCA(o, verbose = FALSE)
}
choose_pcs <- function(o) {
  pct <- o[["pca"]]@stdev / sum(o[["pca"]]@stdev) * 100; cumu <- cumsum(pct)
  co1 <- which(cumu > 90 & pct < 5)[1]
  co2 <- sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1), decreasing = TRUE)[1] + 1
  1:min(co1, co2)
}
ol <- preprocess(ol)
pcs_use <- choose_pcs(ol); message("PCs used: 1-", max(pcs_use)); log_decision("PCs (before cleaning): 1-", max(pcs_use))
save_plot(ElbowPlot(ol, ndims = 40) + geom_vline(xintercept = max(pcs_use), linetype = 2) + theme_ms(), "S2_ElbowPlot", 9, 7)

## =========================================================================
## 3) Integration benchmark: none, Harmony, CCA, RPCA, FastMNN
## =========================================================================
copy_red <- function(o, from, to) {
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
for (m in methods) ol <- integrate(ol, m, paste0("int.", m))
ol <- JoinLayers(ol)

bench_sc <- c(OPC = "OPC_UCell", COP = "COP_UCell", NFOL = "NFOL_UCell", MOL = "MOL_UCell", DOL = "DOL_UCell",
              DA2 = "DA2_UCell", IFN = "IFN_UCell")
benchmark <- function(o, methods, dims) {
  share <- prop.table(table(o$group)); out <- list(); cl_store <- list()
  for (m in methods) {
    red <- paste0("int.", m); d <- seq_len(min(max(dims), ncol(Embeddings(o, red)))); emb <- Embeddings(o, red)[, d]
    idx <- Indices(FindNeighbors(emb, k.param = k_nn, return.neighbor = TRUE, verbose = FALSE))[, -1, drop = FALSE]
    g <- as.character(o$group)
    same <- rowMeans(matrix(g[idx], nrow = nrow(idx)) == g); exp_same <- as.numeric(share[g])
    mixing <- 1 - pmax(0, (same - exp_same) / (1 - exp_same))
    knn_r <- sapply(bench_sc, function(sc) { v <- o@meta.data[[sc]]; cor(v, rowMeans(matrix(v[idx], nrow = nrow(idx))), method = "spearman") })
    o <- FindNeighbors(o, reduction = red, dims = d, graph.name = paste0(m, c("_nn", "_snn")), verbose = FALSE)
    dmat <- dist(emb)
    for (r in c(0.2, 0.3, 0.4, 0.6)) {
      cn <- paste0(m, "_res", r)
      o <- FindClusters(o, graph.name = paste0(m, "_snn"), resolution = r, cluster.name = cn, verbose = FALSE)
      cl <- o@meta.data[[cn]]; cl_store[[cn]] <- cl
      top_z <- sapply(bench_sc, function(sc) { v <- o@meta.data[[sc]]; max(tapply(v, cl, mean) - mean(v)) / sd(v) })
      ko <- tapply(o$genotype == "KO", cl, mean)
      out[[cn]] <- tibble(method = m, resolution = r, n_clusters = nlevels(cl),
        silhouette = if (nlevels(cl) > 1) mean(silhouette(as.integer(cl), dmat)[, "sil_width"]) else NA_real_,
        median_group_mixing = median(mixing),
        !!!setNames(as.list(knn_r), paste0("knn_r_", names(bench_sc))),
        !!!setNames(as.list(top_z), paste0("top_z_", names(bench_sc))),
        n_genotype_segregated = sum(ko > 0.8 | ko < 0.2))
    }
    o <- RunUMAP(o, reduction = red, dims = d, reduction.name = paste0("umap.", m), verbose = FALSE)
  }
  list(o = o, metrics = bind_rows(out), clusters = cl_store)
}
bm <- benchmark(ol, methods, pcs_use); ol <- bm$o
wcsv(bm$metrics, "S3_integration_benchmark.csv"); print(bm$metrics, n = Inf, width = Inf)
ari <- outer(methods, methods, Vectorize(function(a, b) adjustedRandIndex(bm$clusters[[paste0(a, "_res0.3")]], bm$clusters[[paste0(b, "_res0.3")]])))
dimnames(ari) <- list(methods, methods); wcsv(as.data.frame(ari) %>% rownames_to_column("method"), "S3_integration_ARI_res0.3.csv")
print(round(ari, 2))
for (m in methods) {
  u <- paste0("umap.", m)
  p <- (rasterise(DimPlot(ol, reduction = u, group.by = "group", shuffle = TRUE, pt.size = 0.2), dpi = 300) + ggtitle(paste(m, "- group"))) |
       (rasterise(DimPlot(ol, reduction = u, group.by = paste0(m, "_res0.4"), label = TRUE, pt.size = 0.2), dpi = 300) + NoLegend() + ggtitle("clusters res 0.4")) |
       rasterise(FeaturePlot(ol, "OPC_UCell", reduction = u, pt.size = 0.2, order = TRUE), dpi = 300) |
       rasterise(FeaturePlot(ol, "NFOL_UCell", reduction = u, pt.size = 0.2, order = TRUE), dpi = 300) |
       rasterise(FeaturePlot(ol, "DOL_UCell", reduction = u, pt.size = 0.2, order = TRUE), dpi = 300) |
       rasterise(FeaturePlot(ol, "nCount_RNA", reduction = u, pt.size = 0.2, order = TRUE), dpi = 300)
  save_plot(p, paste0("S3_UMAP_", m), 54, 9)
  save_plot(rasterise(DimPlot(ol, reduction = u, group.by = paste0(m, "_res0.4"), split.by = "group", label = TRUE, pt.size = 0.3), dpi = 300),
            paste0("S3_UMAP_", m, "_split_by_group"), 36, 9)
}

## ---- CHECKPOINT 1 ----
if (is.na(integration_method)) stop("CHECKPOINT 1: review S3_integration_benchmark.csv, S3_integration_ARI_res0.3.csv ",
                                    "and S3_UMAP_*; set integration_method at the top and rerun.")
log_decision("Integration method: ", integration_method)
ol <- copy_red(ol, paste0("int.", integration_method), "integrated")

## =========================================================================
## 4) Clustering for cluster-level QC
## =========================================================================
ol <- FindNeighbors(ol, reduction = "integrated", dims = pcs_use, verbose = FALSE)
ol <- FindClusters(ol, resolution = qc_res, cluster.name = "qc_cluster", verbose = FALSE)
ol <- FindClusters(ol, resolution = 1.0, cluster.name = "qc_fine", verbose = FALSE)
ol <- RunUMAP(ol, reduction = "integrated", dims = pcs_use, reduction.name = "umap.int", verbose = FALSE)

## =========================================================================
## 5) Cluster-level QC
## =========================================================================
## High-quality reference for the depth-matched identity test: cells above the median UMI of the lineage (oligodendrocytes
## are not bimodal in depth like microglia; the reference threshold is reported in parameters_used.txt)
cl <- ol$qc_cluster; cl_lv <- levels(cl)
hq_umi <- median(ol$nCount_RNA); hq <- colnames(ol)[ol$nCount_RNA >= hq_umi]
log_decision("High-quality reference: cells with >= ", hq_umi, " UMIs (median)")
ident_ratio <- function(genes, cells, target, ref) {
  ds <- SampleUMI(cnt[, ref], max.umi = target, upsample = FALSE)
  mean(Matrix::rowMeans(cnt[genes, cells, drop = FALSE] > 0)) / mean(Matrix::rowMeans(ds[genes, , drop = FALSE] > 0))
}
set.seed(1)
ident_tbl <- purrr::map_dfr(cl_lv, function(k) {
  cells <- colnames(ol)[cl == k]; target <- round(median(ol$nCount_RNA[cells])); ref <- sample(hq, min(500, length(hq)))
  tibble::tibble(cluster = k, target_UMI = target, ident_ratio = ident_ratio(genes_qc$LinID, cells, target, ref))
})
zc <- function(sc) { v <- ol@meta.data[[sc]]; as.numeric((tapply(v, cl, mean) - mean(v)) / sd(v)) }
excl <- unique(c(grep("^mt-|^Rp[sl]", rownames(ol), value = TRUE), amb, exvivo_genes, "Malat1", "Xist", "Tsix"))
Idents(ol) <- "qc_cluster"
mk <- FindAllMarkers(ol, only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.5, verbose = FALSE) %>%
  dplyr::filter(p_val_adj < 0.05, !gene %in% excl) %>% dplyr::mutate(cluster = as.character(cluster))
wcsv(mk, "S5_cluster_markers_technical_genes_removed.csv")
top_mk <- mk %>% dplyr::group_by(cluster) %>% dplyr::slice_max(avg_log2FC, n = 15, with_ties = FALSE) %>%
  dplyr::summarise(top_markers = paste(gene, collapse = ", "), .groups = "drop") %>%
  dplyr::left_join(dplyr::count(mk, cluster, name = "n_markers"), by = "cluster")
qc_tbl <- ol@meta.data %>% dplyr::mutate(cluster = as.character(qc_cluster)) %>% dplyr::group_by(cluster) %>%
  dplyr::summarise(n = dplyr::n(), median_UMI = median(nCount_RNA), median_genes = median(nFeature_RNA),
                   pct_ambient = median(pct_ambient), pct_mt = median(percent.mt),
                   pct_ribo = median(pct_ribo), complexity = median(complexity),
                   atlas_OPC = 100 * mean(cell_type_short == "OPC"),
                   M_WT = 100 * mean(group == "M_WT"), M_KO = 100 * mean(group == "M_KO"),
                   F_WT = 100 * mean(group == "F_WT"), F_KO = 100 * mean(group == "F_KO"), .groups = "drop") %>%
  dplyr::left_join(ident_tbl, by = "cluster") %>%
  dplyr::left_join(tibble::tibble(cluster = cl_lv, z_Micro = zc("Micro_UCell"), z_Astro = zc("Astro_UCell"),
                                  z_Endo = zc("Endo_UCell"), z_VLMC = zc("VLMC_UCell"), z_Neuron = zc("Neuron_UCell"),
                                  z_OPC = zc("OPC_UCell"), z_COP = zc("COP_UCell"), z_NFOL = zc("NFOL_UCell"),
                                  z_MFOL = zc("MFOL_UCell"), z_MOL = zc("MOL_UCell"), z_DOL = zc("DOL_UCell")), by = "cluster") %>%
  dplyr::left_join(top_mk, by = "cluster") %>%
  dplyr::mutate(n_markers = tidyr::replace_na(n_markers, 0L),
                non_lineage   = z_Micro > 1 | z_Astro > 1 | z_Endo > 1 | z_VLMC > 1,
                technical_sig = pct_ambient > 2 * median(ol$pct_ambient) | pct_mt > 2 * median(ol$percent.mt) |
                                pct_ribo < 0.5 * median(ol$pct_ribo) | complexity < quantile(ol$complexity, 0.1),
                suggested = dplyr::case_when(non_lineage ~ "remove: non-lineage",
                                             ident_ratio < 0.5 ~ "review: lineage identity not detected",   # < 50% of depth-matched Sox10/Olig1/Olig2 detection
                                             ident_ratio < 0.8 & technical_sig ~ "review: possible low quality",
                                             TRUE ~ "keep")) %>%
  dplyr::arrange(as.numeric(cluster))
wcsv(qc_tbl, "S5_cluster_QC_table.csv"); print(qc_tbl, n = Inf, width = Inf)
## evidence table: % of cells detecting lineage, myelin, nuclear and neuronal genes per QC cluster
det_genes <- present(c("Sox10", "Olig1", "Olig2", "Plp1", "Mbp", "Mobp", "Mog", "St18", "Malat1", "Snap25", "Meg3", "Syt1", "Rbfox3"))
det5 <- sapply(det_genes, function(g) tapply(cnt[g, colnames(ol)] > 0, ol$qc_cluster, mean) * 100)
wcsv(data.frame(cluster = rownames(det5), det5, check.names = FALSE), "S5c_gene_detection_by_qc_cluster.csv"); print(det5)
## QC cluster of every input cell (used by 22a)
wcsv(data.frame(barcode = colnames(ol), qc_cluster = as.character(ol$qc_cluster), qc_fine = as.character(ol$qc_fine),
                group = as.character(ol$group)), "S5_qc_cluster_all_cells.csv")

save_plot(rasterise(DimPlot(ol, reduction = "umap.int", group.by = "qc_cluster", label = TRUE, pt.size = 0.3), dpi = 300) + theme_ms() |
          rasterise(FeaturePlot(ol, "nCount_RNA", reduction = "umap.int", order = TRUE, pt.size = 0.3), dpi = 300) |
          rasterise(DimPlot(ol, reduction = "umap.int", group.by = "cell_type_short", pt.size = 0.3), dpi = 300) + theme_ms() |
          rasterise(DimPlot(ol, reduction = "umap.int", group.by = "group", shuffle = TRUE, pt.size = 0.3), dpi = 300) + theme_ms(),
          "S5_QC_clusters_UMAP", 40, 9)
save_plot(VlnPlot(ol, c("nCount_RNA", "percent.mt", "pct_ribo", "pct_ambient"), group.by = "qc_cluster", pt.size = 0, ncol = 4),
          "S5_QC_metrics_by_cluster", 30, 8)
qc_dot_genes <- present(unique(c(genes_qc$LinID, "Pdgfra", "Cspg4", "Gpr17", "Bmp4", "Tcf7l2", "Itpr2", "Ctps", "Opalin",
                                 "Klk6", "Apod", "Serpina3n", "C4b", "Snap25", "Meg3", "Aqp4", "Gja1", "Cldn5", "Flt1",
                                 "Hexb", "C1qa", "Lum", "Vtn", "Col1a1", "Ttr")))
save_plot(DotPlot(ol, group.by = "qc_cluster", features = qc_dot_genes) + RotatedAxis() + theme_ms() +
            theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), legend.position = "right"),
          "S5_QC_identity_and_contamination_markers", 26, 9)

## ---- CHECKPOINT 2 ----
if (is.null(drop_clusters)) stop("CHECKPOINT 2: review S5_cluster_QC_table.csv, S5_cluster_markers_technical_genes_removed.csv ",
                                 "and S5_QC_* plots; set drop_clusters at the top (character(0) for none) and rerun.")
log_decision("Clusters removed at qc_res ", qc_res, ": ", paste(drop_clusters, collapse = ", "))
wcsv(qc_tbl %>% dplyr::filter(cluster %in% drop_clusters), "S5_removed_clusters.csv")
ol$any_LinID <- Matrix::colSums(cnt[genes_qc$LinID, colnames(ol), drop = FALSE]) > 0   # Sox10, Olig1 or Olig2 detected
ol$any_Plp1  <- cnt["Plp1", colnames(ol)] > 0                                            # most abundant oligodendrocyte transcript
fine_chk <- ol@meta.data %>% dplyr::filter(as.character(qc_cluster) %in% drop_clusters) %>%
  dplyr::group_by(qc_cluster, qc_fine) %>%
  dplyr::summarise(n = dplyr::n(), median_UMI = median(nCount_RNA), pct_ribo = median(pct_ribo),
                   LinID = mean(LinID_UCell), Neuron = mean(Neuron_UCell), MOL = mean(MOL_UCell),
                   pct_Sox10_Olig = 100 * mean(any_LinID), pct_Plp1 = 100 * mean(any_Plp1), .groups = "drop")
wcsv(fine_chk, "S5_subcluster_check_in_removed_clusters.csv"); print(fine_chk, n = Inf)
log_decision("Rescued sub-clusters (qc_fine): ", paste(rescue_fine, collapse = ", "))
stopifnot("a dropped cluster is classified 'keep' - check cluster numbering" =
            all(qc_tbl$suggested[qc_tbl$cluster %in% drop_clusters] != "keep"))
if (length(rescue_fine)) stopifnot("a rescued sub-cluster has median UMI below the high-quality reference - check numbering" =
            all(fine_chk$median_UMI[fine_chk$qc_fine %in% rescue_fine & fine_chk$n >= 10] >= hq_umi))
rm_cells <- colnames(ol)[as.character(ol$qc_cluster) %in% drop_clusters & !as.character(ol$qc_fine) %in% rescue_fine]
write.csv(data.frame(barcode = rm_cells, qc_cluster = as.character(ol$qc_cluster[rm_cells]), group = as.character(ol$group[rm_cells])),
          file.path(out_dir, "S5_removed_cell_barcodes.csv"), row.names = FALSE)
retention <- as.data.frame.matrix(table(group = ol$group, kept = !colnames(ol) %in% rm_cells)) %>%
  tibble::rownames_to_column("group") %>% dplyr::mutate(pct_kept = 100 * `TRUE` / (`TRUE` + `FALSE`))
wcsv(retention, "S5_retention_by_group.csv"); print(retention)

## =========================================================================
## 6) Re-process retained cells; resolution sweep
## =========================================================================
state_sc <- setNames(paste0(names(genes_state), "_UCell"), names(genes_state))
reprocess <- function(o, label) {
  o@graphs <- list(); o@neighbors <- list(); for (r in Reductions(o)) o[[r]] <- NULL
  o <- tryCatch(JoinLayers(o), error = function(e) o)
  o <- preprocess(o)
  pcs <- choose_pcs(o); message("PCs used (", label, "): 1-", max(pcs)); log_decision("PCs (", label, "): 1-", max(pcs))
  o <- integrate(o, integration_method, "integrated")
  o <- JoinLayers(o)
  o <- FindNeighbors(o, reduction = "integrated", dims = pcs, verbose = FALSE)
  o <- FindClusters(o, resolution = res_vec, verbose = FALSE)
  o <- RunUMAP(o, reduction = "integrated", dims = pcs, reduction.name = "umap.int", verbose = FALSE)
  list(o = o, pcs = pcs)
}
run_sweep <- function(o, pcs) {
  dmat <- dist(Embeddings(o, "integrated")[, pcs])
  purrr::map_dfr(res_vec, function(r) {
    cl <- o@meta.data[[paste0("RNA_snn_res.", r)]]
    zt <- sapply(state_sc, function(sc) { v <- o@meta.data[[sc]]; m <- tapply(v, cl, mean); n <- table(cl)
                  c(z = (max(m) - mean(v)) / sd(v), n = as.numeric(n[which.max(m)])) })
    ko <- tapply(o$genotype == "KO", cl, mean)
    tibble(resolution = r, n_clusters = nlevels(cl), silhouette = mean(silhouette(as.integer(cl), dmat)[, "sil_width"]),
           !!!setNames(as.list(zt["z", ]), paste0(colnames(zt), "_z")),
           !!!setNames(as.list(zt["n", ]), paste0(colnames(zt), "_n")),
           n_genotype_segregated = sum(ko > 0.8 | ko < 0.2))
  })
}
rp <- reprocess(subset(ol, cells = setdiff(colnames(ol), rm_cells)), "after cleaning"); ol <- rp$o; pcs_use <- rp$pcs
sweep <- run_sweep(ol, pcs_use)
wcsv(sweep, "S6_resolution_sweep.csv"); print(sweep, width = Inf)

## ---- 6b) second cleaning round (optional): a cluster that only becomes visible after re-integration ----
if (length(drop_round2)) {
  cl2 <- as.character(ol@meta.data[[paste0("RNA_snn_res.", round2_res)]])
  chk2 <- ol@meta.data %>% dplyr::mutate(cluster = cl2) %>% dplyr::group_by(cluster) %>%
    dplyr::summarise(n = dplyr::n(), median_UMI = median(nCount_RNA), Neuron = mean(Neuron_UCell), LinID = mean(LinID_UCell),
                     MOL = mean(MOL_UCell), pct_KO = 100 * mean(genotype == "KO"), .groups = "drop")
  wcsv(chk2, "S6b_round2_cluster_check.csv"); print(chk2)
  ## evidence: markers of the round-2 cluster vs the two mature clusters, and gene detection per cluster
  Idents(ol) <- paste0("RNA_snn_res.", round2_res)
  mature2 <- chk2$cluster[order(-chk2$MOL)][1:2]
  m_r2 <- FindMarkers(ol, ident.1 = drop_round2, ident.2 = setdiff(mature2, drop_round2), only.pos = TRUE, min.pct = 0.2,
                      logfc.threshold = 0.5, verbose = FALSE) %>% tibble::rownames_to_column("gene") %>% dplyr::arrange(dplyr::desc(avg_log2FC))
  wcsv(m_r2, "S6c_round2_cluster_markers_vs_mature.csv"); print(head(m_r2, 20))
  cnt_r2 <- LayerData(ol, assay = "RNA", layer = "counts")
  det6 <- sapply(present(c("Sox10", "Olig1", "Olig2", "Plp1", "Mog", "Mbp", "Malat1", "Snap25", "Meg3", "Syt1")),
                 function(g) tapply(cnt_r2[g, ] > 0, cl2, mean) * 100)
  wcsv(data.frame(cluster = rownames(det6), det6, check.names = FALSE), "S6c_round2_gene_detection_by_cluster.csv"); print(det6)
  ## guard: every cluster removed here must have the highest neuronal and the lowest lineage-identity score
  stopifnot("round-2 cluster is not the most neuronal / least lineage-like - check numbering" =
              all(drop_round2 == chk2$cluster[which.max(chk2$Neuron)]) && all(drop_round2 == chk2$cluster[which.min(chk2$LinID)]))
  rm2 <- colnames(ol)[cl2 %in% drop_round2]
  write.csv(data.frame(barcode = rm2, cluster = cl2[cl2 %in% drop_round2], group = as.character(ol$group[rm2])),
            file.path(out_dir, "S6b_removed_round2_barcodes.csv"), row.names = FALSE)
  log_decision("Round 2: removed cluster(s) ", paste(drop_round2, collapse = ", "), " at res ", round2_res, " (", length(rm2), " cells)")
  wcsv(as.data.frame.matrix(table(group = ol$group, kept = !colnames(ol) %in% rm2)) %>% tibble::rownames_to_column("group"),
       "S6b_retention_round2_by_group.csv")
  rp <- reprocess(subset(ol, cells = setdiff(colnames(ol), rm2)), "after round 2"); ol <- rp$o; pcs_use <- rp$pcs
  sweep <- run_sweep(ol, pcs_use)
  wcsv(sweep, "S6b_resolution_sweep_after_round2.csv"); print(sweep, width = Inf)
}
cnt <- LayerData(ol, assay = "RNA", layer = "counts")

## ---- CHECKPOINT 3 ----
if (is.na(final_res)) stop("CHECKPOINT 3: review S6_resolution_sweep.csv (or S6b_resolution_sweep_after_round2.csv if drop_round2 is set); set final_res at the top and rerun.")
log_decision("Final resolution: ", final_res)
ol$oligo_cluster <- ol@meta.data[[paste0("RNA_snn_res.", final_res)]]

## =========================================================================
## 7) State assignment at the cluster level
##    Lineage stage = stage signature with the highest cluster z-score (every cluster belongs to a stage).
##    Disease-associated states (DOL, Kenigsbuch et al. 2022; DA1, DA2, IFN, Pandey et al. 2022): non-precursor clusters
##    passing the astrocyte criterion (z > 0.5 SD, one-sided Wilcoxon, BH < 0.05) for any of these signatures, labelled by
##    the passing signature with the highest z (both papers describe these as states of mature oligodendrocytes).
## =========================================================================
cl <- ol$oligo_cluster
clus_tbl <- purrr::map_dfr(names(state_sc), function(s) {
  v <- ol@meta.data[[state_sc[[s]]]]
  tibble(cluster = levels(cl), signature = s, n = as.integer(table(cl)[levels(cl)]),
         z = sapply(levels(cl), function(k) (mean(v[cl == k]) - mean(v)) / sd(v)),
         p = sapply(levels(cl), function(k) wilcox.test(v[cl == k], v[cl != k], alternative = "greater")$p.value))
}) %>% dplyr::mutate(p_adj = p.adjust(p, "BH"), pass = p_adj < 0.05 & z > 0.5)   # BH across all tests
wcsv(clus_tbl, "S7_cluster_state_scores.csv"); print(clus_tbl, n = Inf)
stage <- clus_tbl %>% dplyr::filter(signature %in% c("OPC", "COP", "NFOL", "MFOL", "MOL")) %>%
  dplyr::group_by(cluster) %>% dplyr::slice_max(z, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
state_map <- setNames(stage$signature, stage$cluster)
da <- clus_tbl %>% dplyr::filter(signature %in% disease_sigs, pass, !state_map[cluster] %in% c("OPC", "COP")) %>%
  dplyr::group_by(cluster) %>% dplyr::slice_max(z, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
state_map[da$cluster] <- da$signature
## evidence for any DOL call (and for the override): detection of DOL-defining and mature genes per cluster, with depth
dol_genes <- present(c("Serpina3n", "C4b", "Klk6", "H2-D1", "H2-K1", "B2m", "Il33", "Sgk1", "Cd9", "Cd63", "Ctps", "Opalin",
                       "Ptgds", "Mog", "Apod"))
det7 <- sapply(dol_genes, function(g) tapply(cnt[g, colnames(ol)] > 0, cl, mean) * 100)
det7 <- data.frame(cluster = rownames(det7), median_UMI = as.numeric(tapply(ol$nCount_RNA, cl, median)[rownames(det7)]),
                   auto_label = unname(state_map[rownames(det7)]), det7, check.names = FALSE)
wcsv(det7, "S7b_DOL_gene_detection_by_cluster.csv"); print(det7)
if (!is.null(state_override)) {
  stopifnot("state_override targets a precursor cluster - check cluster numbering" =
              all(state_map[names(state_override)] %in% c("MFOL", "MOL", disease_sigs)))
  state_map[names(state_override)] <- state_override
  log_decision("State override: ", paste(names(state_override), state_override, sep = " -> ", collapse = "; ")) }
log_decision("State map: ", paste(names(state_map), state_map, sep = "=", collapse = ", "))
ol$oligo_state <- setNames(factor(unname(state_map[as.character(cl)]), levels = intersect(names(state_cols), unique(state_map))), colnames(ol))
print(table(cluster = cl, state = ol$oligo_state)); print(table(ol$oligo_state, ol$group))
wcsv(as.data.frame.matrix(table(ol$oligo_state, ol$cell_type_short)) %>% tibble::rownames_to_column("state"),
     "S7_state_vs_atlas_label.csv")                       # consistency with the atlas Oligo/OPC annotation
## marker dot plot by cluster, to confirm (or override) the automatic labels
state_dot <- present(c("Pdgfra", "Cspg4", "Neu4", "Bmp4", "Gpr17", "Tns3", "Tcf7l2", "Casr", "Itpr2", "Ctps", "Opalin",
                       "Serinc5", "Mal", "Mog", "Klk6", "Apod", "Trf", "Pmp22", "Serpina3n", "C4b", "H2-D1", "Il33", "Sgk1", "Klk8", "Cdkn1a", "Tnfrsf12a",
                       "Irf7", "Psmb8"))
save_plot(DotPlot(ol, features = state_dot, group.by = "oligo_cluster", dot.scale = 5) + RotatedAxis() + theme_ms() +
            theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), legend.position = "right"),
          "S7_state_markers_by_cluster", 18, 8)

## =========================================================================
## 8) Figures (Supplemental Fig. 16G-L)
## =========================================================================
pA <- rasterise(DimPlot(ol, reduction = "umap.int", group.by = "oligo_state", pt.size = 0.6), dpi = 600) +
  scale_colour_manual(values = state_cols) + theme_ms() + labs(title = "Oligodendrocyte-lineage states")
save_plot(pA, "Fig_A_states_UMAP", 9, 8)
pB <- rasterise(DimPlot(ol, reduction = "umap.int", group.by = "oligo_state", split.by = "group", pt.size = 0.5), dpi = 600) +
  scale_colour_manual(values = state_cols) + theme_ms() + labs(title = "States by group")
save_plot(pB, "Fig_B_states_split_by_group", 18, 6)
pC <- DotPlot(ol, features = state_dot, group.by = "oligo_state", dot.scale = 5) + RotatedAxis() + theme_ms() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), legend.position = "right") +
  labs(x = NULL, y = NULL, title = "Lineage-stage and disease-associated markers")
save_plot(pC, "Fig_C_state_markers_dotplot", 17, 6.5)
## Panel I at final print size for the figure plate (68.419 x 26.173 mm): 5-pt text, no title,
## compact legends on the right
pC_print <- DotPlot(ol, features = state_dot, group.by = "oligo_state", dot.scale = 2.2) +
  theme_classic(base_size = 5) +
  theme(text = element_text(family = "Arial", colour = "black", size = 5),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 4.5, colour = "black"),
        axis.text.y = element_text(size = 5, colour = "black"), axis.line = element_line(linewidth = 0.2),
        axis.ticks = element_line(linewidth = 0.2), axis.ticks.length = unit(0.5, "mm"),
        legend.position = "right", legend.box = "horizontal", legend.title = element_text(size = 4.5),
        legend.text = element_text(size = 4), legend.key.size = unit(1.6, "mm"), legend.spacing.x = unit(0.5, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, -2), plot.margin = margin(1, 1, 1, 1)) +
  guides(colour = guide_colourbar(title = "Avg.\nexpr.", barwidth = unit(1.2, "mm"), barheight = unit(9, "mm")),
         size = guide_legend(title = "%\nexpr.")) +
  labs(x = NULL, y = NULL)
ggsave(file.path(out_dir, "Fig_C_state_markers_dotplot_print_68x26mm.pdf"), pC_print, device = cairo_pdf,
       width = 68.419, height = 26.173, units = "mm")
ggsave(file.path(out_dir, "Fig_C_state_markers_dotplot_print_68x26mm.png"), pC_print,
       width = 68.419, height = 26.173, units = "mm", dpi = 600, bg = "white")

prop_df <- ol@meta.data %>% dplyr::count(group, sex_lab, geno_lab, oligo_state) %>%
  tidyr::complete(tidyr::nesting(group, sex_lab, geno_lab), oligo_state, fill = list(n = 0)) %>%
  dplyr::group_by(group) %>% dplyr::mutate(total = sum(n), prop = n / total) %>% dplyr::ungroup()
wcsv(prop_df, "Fig_D_state_proportions.csv")
pD <- ggplot(prop_df, aes(sex_lab, prop, fill = geno_lab)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.4, size = 2.2) +
  facet_wrap(~ oligo_state, scales = "free_y", nrow = 1) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = geno_fill, labels = geno_labs) + labs(x = NULL, y = "% of lineage cells", fill = NULL) + theme_ms()
save_plot(pD, "Fig_D_state_proportions", 5 + 4 * nlevels(ol$oligo_state), 8)
## Panel J at final print size for the figure plate (76.153 x 35.781 mm)
pD_print <- ggplot(prop_df, aes(sex_lab, prop, fill = geno_lab)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.4, size = 4.5 / .pt, family = "Arial") +
  facet_wrap(~ oligo_state, scales = "free_y", nrow = 1) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.15))) +
  scale_fill_manual(values = geno_fill, labels = geno_labs) + labs(x = NULL, y = "% of lineage cells", fill = NULL) +
  theme_classic(base_size = 5) +
  theme(text = element_text(family = "Arial", colour = "black", size = 5), axis.text = element_text(colour = "black", size = 5),
        axis.line = element_line(linewidth = 0.2), axis.ticks = element_line(linewidth = 0.2), axis.ticks.length = unit(0.5, "mm"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 5.5, margin = margin(0, 0, 1, 0)),
        legend.position = "top", legend.text = element_text(size = 5), legend.key.size = unit(2, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -3, 0), plot.margin = margin(1, 1, 1, 1),
        panel.spacing = unit(1.5, "mm"))
ggsave(file.path(out_dir, "Fig_D_state_proportions_print_76x36mm.pdf"), pD_print, device = cairo_pdf,
       width = 76.153, height = 35.781, units = "mm")
ggsave(file.path(out_dir, "Fig_D_state_proportions_print_76x36mm.png"), pD_print,
       width = 76.153, height = 35.781, units = "mm", dpi = 600, bg = "white")

## Disease-associated signature scores (DOL, DA1, DA2, IFN) by sex x genotype in mature oligodendrocytes (descriptive)
mature <- colnames(ol)[!ol$oligo_state %in% c("OPC", "COP")]
e_df <- ol@meta.data[mature, c("sex_lab", "geno_lab", "group", paste0(disease_sigs, "_UCell"))] %>%
  tidyr::pivot_longer(dplyr::ends_with("_UCell"), names_to = "signature", values_to = "score") %>%
  dplyr::mutate(signature = factor(sub("_UCell", "", signature), levels = disease_sigs))
pE <- ggplot(e_df, aes(sex_lab, score, fill = geno_lab)) +
  geom_violin(scale = "width", linewidth = 0.2, position = position_dodge(width = 0.8)) +
  geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.2, position = position_dodge(width = 0.8), fill = "white") +
  facet_wrap(~ signature, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = geno_fill, labels = geno_labs) + labs(x = NULL, y = "Signature score (UCell)", fill = NULL) + theme_ms()
save_plot(pE, "Fig_E_disease_signature_scores_by_sex_genotype", 20, 7)
wcsv(e_df %>% dplyr::group_by(signature, group) %>%
       dplyr::summarise(n = dplyr::n(), median_score = median(score), mean_score = mean(score), .groups = "drop"),
     "Fig_E_disease_signature_scores_by_group.csv")

## Myelin and DOL genes, KO vs WT within each sex in mature oligodendrocytes; male vs female scatter
sig_tbl <- dplyr::bind_rows(tibble(gene = genes_myelin, signature = "Myelin"),
                            tibble(gene = genes_state$DOL, signature = "DOL")) %>% dplyr::distinct(gene, .keep_all = TRUE)
sig_cols <- c("Myelin" = unname(state_cols["MFOL"]), "DOL" = unname(state_cols["DOL"]))
fc_sex <- function(cells, genes, label) dplyr::bind_rows(lapply(c("M", "F"), function(sx) {
  sub <- subset(ol, cells = intersect(cells, colnames(ol)[ol$sex == sx]))
  if (min(table(factor(sub$genotype, levels = c("WT", "KO")))) < min_cells) return(NULL)
  Idents(sub) <- "genotype"
  FindMarkers(sub, ident.1 = "KO", ident.2 = "WT", features = genes, logfc.threshold = 0, min.pct = 0, verbose = FALSE) %>%
    tibble::rownames_to_column("gene") %>% dplyr::mutate(sex = sx, tested_in = label)
}))
fc_scatter <- function(d, stem) {
  w <- d %>% dplyr::left_join(sig_tbl, by = "gene") %>% dplyr::mutate(pct = 100 * pmax(pct.1, pct.2)) %>%
    dplyr::select(gene, signature, sex, avg_log2FC, pct, p_val_adj) %>%
    tidyr::pivot_wider(names_from = sex, values_from = c(avg_log2FC, pct, p_val_adj)) %>%
    dplyr::mutate(detected = pmax(pct_M, pct_F) >= 10, signature = factor(signature, levels = names(sig_cols)))
  wcsv(w, paste0(stem, ".csv"))
  w <- dplyr::filter(w, detected)
  lim <- max(abs(c(w$avg_log2FC_M, w$avg_log2FC_F))) * 1.1
  p <- ggplot(w, aes(avg_log2FC_F, avg_log2FC_M)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey70") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey45") +
    geom_point(aes(colour = signature), size = 1.8) +
    ggrepel::geom_text_repel(aes(label = gene), size = 2.2, fontface = "italic", family = "Arial", max.overlaps = Inf,
                             min.segment.length = 0, segment.size = 0.2) +
    scale_colour_manual(values = sig_cols) + coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) + theme_ms() +
    labs(x = "Females: log2 fold change (KO versus WT)", y = "Males: log2 fold change (KO versus WT)")
  save_plot(p, stem, 10, 10.5)
}
fc_mature <- fc_sex(mature, sig_tbl$gene, "mature oligodendrocytes")
fc_scatter(fc_mature, "Fig_F_myelin_DOL_genes_male_vs_female_scatter")

## Suppl Fig 16L: genotype effect within each state, by sex. Stage genes are tested in the cells of that stage, so
## differences in state proportions (panel J) do not enter the fold changes (Supplemental Table S15d):
##   OPC and early-differentiation genes (Marques et al. 2016: OPC, COP, NFOL sets) in OPC;
##   MOL and myelin genes (Marques MOL set + myelin genes) in MOL. COP (15 cells) cannot be tested (< min_cells).
f2_sets <- dplyr::bind_rows(
  tibble(gene = unique(c(genes_state$OPC, genes_state$COP, genes_state$NFOL)), set = "OPC and differentiation genes (in OPC)", cells = "OPC"),
  tibble(gene = unique(c(genes_state$MOL, genes_myelin)), set = "MOL and myelin genes (in MOL)", cells = "MOL"))
f2_cols <- c("OPC and differentiation genes (in OPC)" = unname(state_cols["OPC"]),
             "MOL and myelin genes (in MOL)" = unname(state_cols["MOL"]))
fc_f2 <- dplyr::bind_rows(
  fc_sex(colnames(ol)[ol$oligo_state == "OPC"], f2_sets$gene[f2_sets$cells == "OPC"], "OPC"),
  fc_sex(mature, f2_sets$gene[f2_sets$cells == "MOL"], "MOL"))
w2 <- fc_f2 %>% dplyr::mutate(cells = tested_in, pct = 100 * pmax(pct.1, pct.2)) %>%
  dplyr::left_join(f2_sets, by = c("gene", "cells")) %>%
  dplyr::select(gene, set, cells, sex, avg_log2FC, pct, p_val_adj) %>%
  tidyr::pivot_wider(names_from = sex, values_from = c(avg_log2FC, pct, p_val_adj)) %>%
  dplyr::mutate(detected = pmax(pct_M, pct_F) >= 10, set = factor(set, levels = names(f2_cols)))
wcsv(w2, "Fig_F2_state_genes_male_vs_female_scatter.csv"); print(tibble::as_tibble(w2), n = Inf)
w2d <- dplyr::filter(w2, detected); lim2 <- max(abs(c(w2d$avg_log2FC_M, w2d$avg_log2FC_F))) * 1.1
pF2 <- ggplot(w2d, aes(avg_log2FC_F, avg_log2FC_M)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey70") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey45") +
  geom_point(aes(colour = set), size = 1.8) +
  ggrepel::geom_text_repel(aes(label = gene), size = 2.2, fontface = "italic", family = "Arial", max.overlaps = Inf,
                           min.segment.length = 0, segment.size = 0.2) +
  scale_colour_manual(values = f2_cols) + coord_equal(xlim = c(-lim2, lim2), ylim = c(-lim2, lim2)) + theme_ms() +
  guides(colour = guide_legend(nrow = 2)) +
  labs(x = "Females: log2 fold change (KO versus WT)", y = "Males: log2 fold change (KO versus WT)")
save_plot(pF2, "Fig_F2_state_genes_male_vs_female_scatter", 10, 11)

## Panel L at print size (53.173 x 34.749 mm): legend on top, black ring = adjusted P < 0.05 in both sexes
w2d <- w2d %>% dplyr::mutate(sig_both = p_val_adj_M < 0.05 & p_val_adj_F < 0.05)
pF2_print <- ggplot(w2d, aes(avg_log2FC_F, avg_log2FC_M)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") + geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey45") +
  geom_point(aes(colour = set), size = 0.8) +
  geom_point(data = dplyr::filter(w2d, sig_both), shape = 1, size = 1.6, stroke = 0.3, colour = "black") +
  ggrepel::geom_text_repel(aes(label = gene, fontface = ifelse(sig_both, "bold.italic", "italic")), size = 4 / .pt,
                           family = "Arial", max.overlaps = Inf, min.segment.length = 0, segment.size = 0.1,
                           box.padding = 0.12, point.padding = 0.05) +
  scale_colour_manual(values = f2_cols, labels = c("OPC genes (in OPC)", "MOL/myelin genes (in MOL)")) +
  coord_cartesian(xlim = c(-lim2, lim2), ylim = c(-lim2, lim2)) + guides(colour = guide_legend(nrow = 1)) +
  labs(x = "Females: log2FC (KO vs WT)", y = "Males: log2FC (KO vs WT)", colour = NULL) +
  theme_classic(base_size = 5) +
  theme(text = element_text(family = "Arial", colour = "black", size = 5), axis.text = element_text(colour = "black", size = 5),
        axis.line = element_line(linewidth = 0.2), axis.ticks = element_line(linewidth = 0.2), axis.ticks.length = unit(0.5, "mm"),
        legend.position = "top", legend.text = element_text(size = 5), legend.key.size = unit(2, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -3, 0), plot.margin = margin(1, 1, 1, 1))
ggsave(file.path(out_dir, "Fig_F2_print_53x35mm.pdf"), pF2_print, device = cairo_pdf, width = 53.173, height = 34.749, units = "mm")
ggsave(file.path(out_dir, "Fig_F2_print_53x35mm.png"), pF2_print, width = 53.173, height = 34.749, units = "mm", dpi = 600, bg = "white")

## Supplemental Table S15e: genome-wide KO vs WT within each sex, in OPC and in MOL (all genes detected in >= 10% of cells of
## the state). Each gene carries flags so that library-related genes can be recognised; no gene is removed.
##   library_flag   : marker of another hippocampal cell type in the atlas (ambient), Marsh 2022 dissociation gene, mt-/Rp gene
##   gene_class     : ribosomal / mitochondrial-encoded / OXPHOS (Nduf, Cox, Atp5, Uqcr, Sdh) / immediate-early (Marsh list) / other
atlas_mk0 <- read.csv(file.path(data_dir, "celltype_markers.csv"))       # atlas cell-type markers (Suppl Table S2b)
lin_mk0 <- atlas_mk0$gene[atlas_mk0$cluster %in% c("Oligo", "OPC")]
excluded_genes_lib <- unique(c(setdiff(unique(atlas_mk0$gene[!atlas_mk0$cluster %in% c("Oligo", "OPC") & atlas_mk0$avg_log2FC > 1]), lin_mk0),
                               exvivo_genes, grep("^mt-|^Rp[sl]", rownames(ol), value = TRUE)))
de_state <- function(cells, label) dplyr::bind_rows(lapply(c("M", "F"), function(sx) {
  sub <- subset(ol, cells = intersect(cells, colnames(ol)[ol$sex == sx])); Idents(sub) <- "genotype"
  FindMarkers(sub, ident.1 = "KO", ident.2 = "WT", logfc.threshold = 0, min.pct = 0.1, verbose = FALSE) %>%
    tibble::rownames_to_column("gene") %>% dplyr::mutate(sex = sx, state = label)
}))
s15e <- dplyr::bind_rows(de_state(colnames(ol)[ol$oligo_state == "OPC"], "OPC"), de_state(mature, "MOL")) %>%
  dplyr::select(state, gene, sex, avg_log2FC, pct.1, pct.2, p_val, p_val_adj) %>%
  tidyr::pivot_wider(names_from = sex, values_from = c(avg_log2FC, pct.1, pct.2, p_val, p_val_adj)) %>%
  dplyr::rename_with(~ sub("pct.1", "pct_KO", sub("pct.2", "pct_WT", .x))) %>%
  dplyr::mutate(sig_both_sexes = !is.na(p_val_adj_M) & !is.na(p_val_adj_F) & p_val_adj_M < 0.05 & p_val_adj_F < 0.05,
                library_flag = gene %in% excluded_genes_lib,
                gene_class = dplyr::case_when(grepl("^Rp[sl]", gene) ~ "ribosomal", grepl("^mt-", gene) ~ "mitochondrial-encoded",
                                              grepl("^(Nduf|Cox[0-9]|Atp5|Uqcr|Sdh)", gene) ~ "OXPHOS",
                                              gene %in% exvivo_genes ~ "immediate-early (dissociation)", TRUE ~ "other")) %>%
  dplyr::arrange(state, dplyr::desc(sig_both_sexes), p_val_adj_M)
wcsv(s15e, "S15e_genomewide_KOvsWT_OPC_MOL_by_sex.csv")
print(s15e %>% dplyr::group_by(state) %>% dplyr::summarise(genes_tested = dplyr::n(), sig_both = sum(sig_both_sexes),
        sig_both_library_flag = sum(sig_both_sexes & library_flag),
        sig_both_ribo_mito_oxphos_ieg = sum(sig_both_sexes & gene_class != "other"), .groups = "drop"))

## =========================================================================
## 8b) DOL at the cell level, independent of clustering: mature oligodendrocytes with Serpina3n AND C4b detected
##     (the two genes shared by the DOL and DA1 definitions; smFISH markers in Kenigsbuch et al. 2022 and Pandey et al. 2022)
## =========================================================================
cnt_m <- cnt[, mature]
dol_cell <- tibble(cell = mature, group = as.character(ol$group[mature]),
                   Serpina3n = cnt_m["Serpina3n", ] > 0, C4b = cnt_m["C4b", ] > 0) %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(n_MOL = dplyr::n(), n_Serpina3n = sum(Serpina3n), n_C4b = sum(C4b), n_both = sum(Serpina3n & C4b),
                   pct_both = 100 * mean(Serpina3n & C4b), .groups = "drop")
wcsv(dol_cell, "S8b_DOL_cell_level_Serpina3n_C4b.csv"); print(dol_cell)
## Suppl Fig 16K: % of MOL co-expressing Serpina3n and C4b per group
e2 <- dol_cell %>% dplyr::mutate(sex_lab = factor(ifelse(substr(group, 1, 1) == "M", "Males", "Females"), levels = c("Males", "Females")),
                                 geno_lab = factor(ifelse(grepl("KO", group), "AppNL-G-F/Esr2KO", "AppNL-G-F"), levels = names(geno_fill)))
pE2 <- ggplot(e2, aes(sex_lab, pct_both / 100, fill = geno_lab)) + geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = paste0(n_both, "/", n_MOL)), position = position_dodge(width = 0.8), vjust = -0.4, size = 2.2) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 0.1), expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = geno_fill, labels = geno_labs) +
  labs(x = NULL, y = expression("% MOL "*italic(Serpina3n)^"+"*italic(C4b)^"+"), fill = NULL) + theme_ms()
save_plot(pE2, "Fig_E2_Serpina3n_C4b_coexpressing_MOL", 7, 7)
## Panel K at print size (45 x 35.781 mm, same height as panel J); labels above bars = number of co-expressing cells
## (totals per group in S8b)
pE2_print <- ggplot(e2 %>% dplyr::mutate(panel = "italic(Serpina3n)^'+'*italic(C4b)^'+'*' MOL'"),
                    aes(sex_lab, pct_both / 100, fill = geno_lab)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n_both), position = position_dodge(width = 0.8), vjust = -0.4, size = 4.5 / .pt, family = "Arial") +
  facet_wrap(~ panel, labeller = label_parsed) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 0.1), expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = geno_fill, labels = geno_labs) +
  labs(x = NULL, y = "% of MOL", fill = NULL) +
  theme_classic(base_size = 5) +
  theme(text = element_text(family = "Arial", colour = "black", size = 5), axis.text = element_text(colour = "black", size = 5),
        axis.line = element_line(linewidth = 0.2), axis.ticks = element_line(linewidth = 0.2), axis.ticks.length = unit(0.5, "mm"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 5.5, margin = margin(0, 0, 1, 0)),
        strip.clip = "off",
        legend.position = "right", legend.text = element_text(size = 5), legend.key.size = unit(2, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, -3), plot.margin = margin(1, 1, 1, 1))
ggsave(file.path(out_dir, "Fig_E2_print_45x36mm.pdf"), pE2_print, device = cairo_pdf, width = 45, height = 35.781, units = "mm")
ggsave(file.path(out_dir, "Fig_E2_print_45x36mm.png"), pE2_print, width = 45, height = 35.781, units = "mm", dpi = 600, bg = "white")

## =========================================================================
## 9) Save
## =========================================================================
app_oligo6m <- ol
save(app_oligo6m, file = file.path(obj_dir, "app_oligo6m_states.RData"))
writeLines(c(paste("integration_method:", integration_method), paste("drop_clusters:", paste(drop_clusters, collapse = ", ")),
             paste("rescue_fine:", paste(rescue_fine, collapse = ", ")), paste("cells retained:", ncol(ol)),
             paste("high-quality reference UMI:", hq_umi), paste("qc_res:", qc_res), paste("final_res:", final_res),
             paste("PCs:", max(pcs_use)), paste("state_override:", paste(names(state_override), state_override, collapse = "; ")),
             "ex vivo list: Marsh et al. 2022, All CNS cells activation score (19 genes)"),
           file.path(out_dir, "parameters_used.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done. Outputs -> ", out_dir)

