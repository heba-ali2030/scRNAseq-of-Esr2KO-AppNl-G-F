## Vasculature manuscript figures
## Produces all vasculature panels for:
##   Fig. 5A          — UMAP coloured by cell type
##   Fig. 5B          — Marker DotPlot
##   Fig. 5C          — Volcano: EC2 vs other ECs (AppNL-G-F WT only)
##   Fig. 5D          — Volcano: EC4 vs other ECs (AppNL-G-F WT only)

##   Suppl. Fig. 10E  — UMAP split by group
##   Suppl. Fig. 10F  — Cell-type proportion bar chart
##   Suppl. Fig. 10G  — Cell-type marker heatmap
##   Suppl. Fig. 11A  — EC2 GO enrichment (focused, non-redundant)
##   Suppl. Fig. 11B  — EC4 GO enrichment (focused, non-redundant)
##   Suppl. Fig. 11A_full — EC2 GO standard dotplot (all enriched terms)
##   Suppl. Fig. 11B_full — EC4 GO standard dotplot
##
## Input:  data/app_vasc6m_v2.RData   (from 14_vasculature_preprocessing.R)
## Output: figures/
##         data/DE_EC2_vs_otherECs_WT.csv
##         data/DE_EC4_vs_otherECs_WT.csv
##         data/GO_BP_EC2_enriched.csv
##         data/GO_BP_EC4_enriched.csv
##         data/EC2_focused_GO_terms.csv
##         data/EC4_focused_GO_terms.csv
##         data/celltype_markers.csv
##
## GO method: enrichGO ORA, BP ontology, BH, pvalueCutoff/qvalueCutoff = 0.05,
##   no background universe — identical to astrocyte GO (script 13).
##
## DE method: FindMarkers(KO vs WT, logfc.threshold = 0) per sex per cell type.
##   logfc.threshold = 0 retains all genes for Spearman rho calculation.
##


# Clean environment =======================
rm(list = ls(all.names = TRUE))
gc()

options(
  max.print = .Machine$integer.max,
  scipen = 0,
  stringsAsFactors = FALSE,
  dplyr.summarise.inform = FALSE
)
set.seed(1)

# libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
  library(ggrastr)
  library(EnhancedVolcano)
  library(pheatmap)
  library(readr)
  library(ggpubr)
  library(rstatix)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(stringr)    # str_wrap() in plot_go_terms_vasc()
  library(forcats)    # fct_reorder() in plot_go_terms_vasc()
})


# Directories
setwd("~/Downloads/scRNA/mHPC_6m_2025/vasculature")
figures_dir <- "figures"
data_dir <- "data"

# load data
load(file.path(data_dir, "app_vasc6m_v2.RData"))

DefaultAssay(app_vasc6m) <- "RNA"
app_vasc6m <- tryCatch(JoinLayers(app_vasc6m), error = function(e) app_vasc6m)

app_vasc6m$sex      <- factor(app_vasc6m$sex,      levels = c("M", "F"))
app_vasc6m$genotype <- factor(app_vasc6m$genotype, levels = c("WT", "KO"))
app_vasc6m$group    <- factor(app_vasc6m$group,    levels = c("M_WT", "M_KO", "F_WT", "F_KO"))
app_vasc6m$celltype <- factor(app_vasc6m$celltype,
                              levels = c("EC1", "EC2", "EC3", "EC4", "PC", "FLC", "VSMC"))



# Save helper (pdf + png)
save_plot <- function(plot, stem, width, height, dir = figures_dir) {
  ggsave(file.path(dir, paste0(stem, ".pdf")),
         plot, device = cairo_pdf, width = width, height = height,
         units = "cm", dpi = 600)
  ggsave(file.path(dir, paste0(stem, ".png")),
         plot, width = width, height = height, units = "cm",
         dpi = 600, bg = "white")
}


# ── Nature-style volcano

theme_volcano <- function(base_size = 7) {
  theme_classic(base_size = base_size) +
    theme(
      text            = element_text(family = "Helvetica", colour = "black"),
      plot.title      = element_text(face = "bold", size = base_size + 2, hjust = 0),
      plot.subtitle   = element_text(size = base_size + 1, colour = "grey25"),
      axis.title      = element_text(size = base_size + 1),
      axis.text       = element_text(size = base_size, colour = "black"),
      legend.position = "top",
      legend.title    = element_blank(),
      legend.text     = element_text(size = base_size),
      legend.key.size = unit(0.32, "cm"),
      plot.margin     = margin(4, 4, 4, 4)
    )
}

volcano_ec_plot <- function(deg, title, subtitle, target_label,
                            other_label = "Other ECs",
                            fc_cutoff = 0.25, p_cutoff = 0.05, top_n = 30) {
  pal_sig <- c(
    "Other ECs"       = "#3E5F8A",
    "Not significant" = "#C9CDD1"
  )
  pal_sig[[target_label]] <- "#B9413B"
  
  d <- deg %>%
    mutate(
      p_val_adj_plot = pmax(p_val_adj, .Machine$double.xmin),
      status = case_when(
        p_val_adj < p_cutoff & avg_log2FC >= fc_cutoff  ~ target_label,
        p_val_adj < p_cutoff & avg_log2FC <= -fc_cutoff ~ other_label,
        TRUE ~ "Not significant"
      ),
      label_score = abs(avg_log2FC) * -log10(pmax(p_val_adj, .Machine$double.xmin))
    )
  
  top_labels <- d %>%
    filter(status != "Not significant") %>%
    arrange(desc(label_score)) %>%
    slice_head(n = top_n)
  
  ggplot(d, aes(avg_log2FC, -log10(p_val_adj_plot), colour = status)) +
    rasterise(geom_point(size = 0.45, alpha = 0.72), dpi = 600) +
    geom_vline(xintercept = c(-fc_cutoff, fc_cutoff),
               linewidth = 0.25, linetype = "dashed", colour = "grey55") +
    geom_hline(yintercept = -log10(p_cutoff),
               linewidth = 0.25, linetype = "dashed", colour = "grey55") +
    geom_text_repel(data = top_labels, aes(label = gene), colour = "black",
                    size = 2.1, min.segment.length = 0,
                    box.padding = 0.25, segment.size = 0.22,
                    max.overlaps = Inf) +
    scale_colour_manual(values = pal_sig,
                        breaks = c(other_label, "Not significant", target_label)) +
    theme_volcano() +
    labs(title = title, subtitle = subtitle,
         x = expression(log[2]~"fold change"),
         y = expression(-log[10]~"adjusted P value"))
}


# ── Supplemental GO theme 
theme_original_supp <- theme(
  text            = element_text(family = "Arial", colour = "black"),
  plot.title      = element_text(hjust = 0.5, size = 7.8),
  axis.text       = element_text(size = 5.4, colour = "black"),
  axis.title      = element_text(size = 6.2, colour = "black"),
  legend.title    = element_text(size = 5.8),
  legend.text     = element_text(size = 5.3),
  legend.key.size = unit(0.22, "cm"),
  plot.margin     = margin(2, 2, 2, 2)
)



theme_go <- function(base_size = 7) {
  theme_bw(base_size = base_size) +
    theme(
      text = element_text(family = "Arial", colour = "black"),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.text = element_text(family = "Arial", colour = "black", size = 6),
      axis.text.y = element_text(family = "Arial", colour = "black", size = 5),
      axis.title = element_text(family = "Arial", colour = "black", size = 7),
      plot.title = element_text(family = "Arial", hjust = 0.5, size = 8),
      legend.title = element_text(family = "Arial", size = 7),
      legend.text = element_text(family = "Arial", size = 6),
      legend.key.size = unit(0.38, "cm"),
      plot.margin = margin(5, 5, 5, 5)
    )
}



## Fig. 5A — Vasculature UMAP (cell identity) ==============
Idents(app_vasc6m) <- "celltype"

fig5A <- rasterise(
  DimPlot(app_vasc6m, reduction = "umap", group.by = "celltype",
          label = FALSE, repel = TRUE, pt.size = 0.9, alpha = 0.85),
  dpi = 600
) +
  theme_classic(base_size = 16) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold")) +
  labs(title = "Vasculature subtypes")

save_plot(fig5A, "Fig5A_VascSubtypes_UMAP", 16, 12)



## Fig. 5B — Marker DotPlot ==================

vascular_markers <- c(
  "Pecam1", "Cldn5", "Flt1", "Kdr", "Cdh5", "Esam", "Ly6c1",   # EC
  "Pdgfrb", "Rgs5", "Abcc9", "Kcnj8", "Vtn",                    # PC
  "Acta2", "Myh11", "Tagln", "Notch3", "Myl9", "Smtn",           # VSMC
  "Pdgfra", "Col1a1", "Dcn", "Lum", "Fbln1", "Mfap4", "Col3a1"  # FLC
)

fig5B <- DotPlot(app_vasc6m, features = vascular_markers,
                 group.by = "celltype", dot.scale = 6) +
  RotatedAxis() +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        plot.title  = element_text(hjust = 0.5, face = "bold")) +
  labs(title = "Vasculature identity markers", x = NULL, y = NULL)

save_plot(fig5B, "Fig5B_DotPlot_VascMarkers", 24, 12)



## supp10E — Vasculature UMAP split by group ==============
Idents(app_vasc6m) <- "celltype"

supp10E <- rasterise(
  DimPlot(app_vasc6m, reduction = "umap", group.by = "celltype", split.by = "group",
          label = FALSE, repel = TRUE, pt.size = 0.9, alpha = 0.85),
  dpi = 600
) +
  theme_classic(base_size = 16) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold")) +
  labs(title = "Vasculature subtypes across groups")

save_plot(supp10E, "SupplFig10E_CellTypes_UMAP_groups", 28, 10)


## Suppl. Fig. 10F — Cell-type proportion bar chart ===========
prop_df <- app_vasc6m@meta.data %>%
  dplyr::count(group, celltype) %>%
  dplyr::group_by(group) %>%
  dplyr::mutate(prop = n / sum(n))


supp10F <- ggplot(prop_df, aes(x = group, y = prop, fill = celltype)) +
  geom_bar(stat = "identity", position = "fill") +
  theme_classic(base_size = 14) +
  labs(y = "Cell proportion", x = NULL,
       title = "Vasculature subtype proportions")

save_plot(supp10F, "SupplFig10F_CellProportions", 18, 14)

## Suppl. Fig. 10G — Cell-type marker heatmap ==========
## Verification: cell-type marker DE (Table S1) ========
## Parameters: min.pct = 0.25, logfc.threshold = 0.25,
##   Wilcoxon, BH correction (standard marker detection).

Idents(app_vasc6m) <- "celltype"
celltype_markers <- FindAllMarkers(
  app_vasc6m,
  only.pos        = TRUE,
  min.pct         = 0.25,
  logfc.threshold = 0.25,
  test.use        = "wilcox")
  
write_csv(celltype_markers %>% arrange(cluster, desc(avg_log2FC)),
          file.path(data_dir, "celltype_markers.csv"))

top10_markers <- celltype_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

# AverageExpression replaces underscores with dashes in column names.
# Use underscore separator so names become e.g. "EC1-F-WT" after AverageExpression.
app_vasc6m$celltype_group <- paste(app_vasc6m$celltype, app_vasc6m$group, sep = "_")
avg_expr <- AverageExpression(app_vasc6m, assays = "RNA", slot = "data",
                              group.by = "celltype_group")$RNA

genes_hm  <- unique(top10_markers$gene)
genes_use <- intersect(genes_hm, rownames(avg_expr))
genes_use <- genes_use[apply(as.matrix(avg_expr[genes_use, , drop = FALSE]), 1, sd) > 0]

# Column order matches manuscript (Suppl 10G):
#   Celltype order : EC1, EC2, EC3, EC4, FLC, PC, VSMC  (FLC before PC)
#   Within celltype: F before M for EC1/EC3/EC4/FLC/VSMC; M before F for PC
#   EC2 and EC4 have only WT columns — WT-restricted subclusters by biology.
#   EC1-F-KO and FLC-M-KO absent because those group/celltype combinations
#   had insufficient cells in the data; they will simply not appear in avg_expr.
col_order <- c(
  "EC1-F-WT", "EC1-M-WT", "EC1-M-KO", "EC1-F-KO",
  "EC2-F-WT", "EC2-M-WT",
  "EC3-F-WT", "EC3-F-KO", "EC3-M-WT", "EC3-M-KO",
  "EC4-F-WT", "EC4-M-WT",
  "FLC-F-WT", "FLC-F-KO", "FLC-M-WT", "FLC-M-KO",
  "PC-F-WT",  "PC-F-KO",  "PC-M-WT",  "PC-M-KO",
  "VSMC-F-WT","VSMC-F-KO","VSMC-M-WT","VSMC-M-KO"
)
col_order <- intersect(col_order, colnames(avg_expr))

if (length(genes_use) > 1 && length(col_order) > 1) {
  # Pre-scale rows so we can use scale="none" + breaks together without conflict.
  # ComplexHeatmap masks pheatmap() in some sessions; pheatmap::pheatmap() forces
  # the original package which supports silent=TRUE and $gtable.
  mat_hm <- as.matrix(avg_expr[genes_use, col_order, drop = FALSE])
  mat_hm <- t(scale(t(mat_hm)))
  mat_hm[!is.finite(mat_hm)] <- 0
  mat_hm <- pmax(pmin(mat_hm, 2.5), -2.5)
  
  p_hm <- pheatmap::pheatmap(
    mat_hm,
    cluster_cols = FALSE,
    cluster_rows = TRUE,
    scale        = "none",
    breaks       = seq(-2.5, 2.5, length.out = 101),
    color        = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
    fontsize_row = 7,
    fontsize_col = 8,
    main         = "Cell-type–resolved expression across sex and genotype",
    silent       = TRUE
  )
  cairo_pdf(file.path(figures_dir, "SupplFig11B_CelltypeHeatmap.pdf"),
            width = 10, height = 14)
  grid::grid.newpage()
  grid::grid.draw(p_hm$gtable)
  dev.off()
} else {
  message("Skipping heatmap: insufficient genes or groups after filtering")
}


# DE Analysis EC2/ EC4 and Go enrichment ==================
##  EC2 and EC4 DE vs other ECs (WT only) 
## EC2 and EC4 are present almost exclusively in AppNL-G-F
## WT animals. Their transcriptional identity is defined
## by comparison against the remaining EC subclusters
## within WT samples only:
## "differential expression analyses were restricted to
## AppNL-G-F samples and compared against all remaining
## endothelial cells").
##
## Parameters: min.pct = 0.25, logfc.threshold = 0.25,
##   Wilcoxon, BH correction.

message("Running EC2 and EC4 DE vs other ECs (WT only)")
vasc_WT <- subset(app_vasc6m, subset = group %in% c("M_WT", "F_WT"))
Idents(vasc_WT) <- "celltype"

DE_EC2 <- FindMarkers(
  vasc_WT,
  ident.1         = "EC2",
  ident.2         = c("EC1", "EC3", "EC4"),
  test.use        = "wilcox",
  assay           = "RNA",
  only.pos        = FALSE,
  logfc.threshold = 0.25,
  min.pct         = 0.25
) %>%
  rownames_to_column("gene") %>%
  arrange(p_val_adj, desc(abs(avg_log2FC)))

DE_EC4 <- FindMarkers(
  vasc_WT,
  ident.1         = "EC4",
  ident.2         = c("EC1", "EC2", "EC3"),
  test.use        = "wilcox",
  assay           = "RNA",
  only.pos        = FALSE,
  logfc.threshold = 0.25,
  min.pct         = 0.25
) %>%
  rownames_to_column("gene") %>%
  arrange(p_val_adj, desc(abs(avg_log2FC)))

write_csv(DE_EC2, file.path(data_dir, "DE_EC2_vs_otherECs_WT.csv"))
write_csv(DE_EC4, file.path(data_dir, "DE_EC4_vs_otherECs_WT.csv"))

message(sprintf(
  "EC2 DE: %d genes tested, %d sig (FDR < 0.05) | EC4 DE: %d genes tested, %d sig",
  nrow(DE_EC2), sum(DE_EC2$p_val_adj < 0.05),
  nrow(DE_EC4), sum(DE_EC4$p_val_adj < 0.05)
))


## Fig. 5C — Volcano: EC2 vs other ECs (AppNL-G-F WT only) ========
fig5C <- volcano_ec_plot(
  DE_EC2,
  title        = "EC2 versus other ECs",
  subtitle     = "WT endothelial cells only",
  target_label = "EC2 enriched",
  top_n        = 30
)
save_plot(fig5C, "Fig5C_Volcano_EC2", 8, 7)

## Fig. 5D — Volcano: EC4 vs other ECs (AppNL-G-F WT only) ========
fig5D <- volcano_ec_plot(
  DE_EC4,
  title        = "EC4 versus other ECs",
  subtitle     = "WT endothelial cells only",
  target_label = "EC4 enriched",
  top_n        = 30
)
save_plot(fig5D, "Fig5D_Volcano_EC4", 8, 7)

# GO enrichment ==============
# GO enrichment — matches vascular_downstream_from_processed_RData.R exactly:
# no background universe, qvalueCutoff = 0.05 (same as astrocyte GO).
run_go <- function(deg, fc_cutoff = 0.5, padj_cutoff = 0.05) {
  sig_genes <- deg %>%
    filter(p_val_adj < padj_cutoff, avg_log2FC > fc_cutoff) %>%
    pull(gene)
  if (length(sig_genes) < 5) {
    warning("Fewer than 5 significant genes; GO skipped for this contrast")
    return(NULL)
  }
  gene_ids <- suppressMessages(
    bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID",
         OrgDb = org.Mm.eg.db)
  )$ENTREZID
  
  enrichGO(
    gene          = gene_ids,
    OrgDb         = org.Mm.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}

message("Running EC2 GO enrichment...")
ego_ec2 <- run_go(DE_EC2)

message("Running EC4 GO enrichment...")
ego_ec4 <- run_go(DE_EC4)

# Save full GO tables
if (!is.null(ego_ec2)) {
  write_csv(as.data.frame(ego_ec2),
            file.path(data_dir, "GO_BP_EC2_enriched.csv"))
}
if (!is.null(ego_ec4)) {
  write_csv(as.data.frame(ego_ec4),
            file.path(data_dir, "GO_BP_EC4_enriched.csv"))
}

# GO dotplots — standard enrichplot::dotplot() — saved as _full
# (showCategory=12, theme_go). The focused non-redundant panels below
# are the SupplFig11A/B versions used in the manuscript assembly.
p_go_ec2_full <- if (!is.null(ego_ec2)) {
  dotplot(ego_ec2, showCategory = 12, font.size = 5.8) +
    ggtitle("EC2 vs other ECs - GO biological processes") +
    theme_go()
} else {
  ggplot() + theme_void() + labs(title = "EC2 GO: no significant terms")
}

save_plot(p_go_ec2_full, "SupplFig11A_GO_EC2_full", 8.5, 8.5, dir = figures_dir)

p_go_ec4_full <- if (!is.null(ego_ec4)) {
  dotplot(ego_ec4, showCategory = 12, font.size = 5.8) +
    ggtitle("EC4 vs other ECs - GO biological processes") +
    theme_go()
} else {
  ggplot() + theme_void() + labs(title = "EC4 GO: no significant terms")
}

save_plot(p_go_ec4_full, "SupplFig11B_GO_EC4_full", 8.5, 8.5, dir = figures_dir)



# ── GO enrichment: pick_first_available() — same approach as astrocyte focused panels ──
# Source: vascular_EC2_EC4_interesting_nonredundant_GO.R (confirmed manuscript)
# One representative term per biological concept eliminates GO term redundancy.

ego_to_df <- function(ego) {
  if (is.null(ego)) return(tibble())
  as.data.frame(ego) %>%
    as_tibble() %>%
    mutate(
      GeneRatioValue = vapply(strsplit(GeneRatio, "/"),
                              function(x) as.numeric(x[1]) / as.numeric(x[2]),
                              numeric(1))
    )
}

pick_first_available <- function(df, concept_groups) {
  bind_rows(lapply(concept_groups, function(terms) {
    df %>%
      filter(Description %in% terms) %>%
      mutate(.rank = match(Description, terms)) %>%
      arrange(.rank, p.adjust, desc(Count)) %>%
      slice_head(n = 1)
  })) %>%
    dplyr::select(-.rank) %>%
    distinct(ID, .keep_all = TRUE)
}

plot_go_terms_vasc <- function(df, title, wrap_width = 34, base_size = 8) {
  if (nrow(df) == 0) return(ggplot() + theme_void() + labs(title = title))
  plot_df <- df %>%
    mutate(
      term_label = stringr::str_wrap(Description, width = wrap_width),
      term_label = forcats::fct_reorder(term_label, GeneRatioValue)
    )
  ggplot(plot_df, aes(GeneRatioValue, term_label, size = Count, colour = p.adjust)) +
    geom_point(alpha = 0.95) +
    scale_colour_gradient(low = "#3C5488", high = "#D95F5F",
                          trans = "reverse", name = "p.adjust") +
    scale_size(range = c(2.0, 5.5), name = "Count") +
    theme_go(base_size = base_size) +
    labs(title = title, x = "GeneRatio", y = NULL)
}

# EC2 concept groups — confirmed from vascular_EC2_EC4_interesting_nonredundant_GO.R
ec2_concepts <- list(
  oxidative_phosphorylation = c("oxidative phosphorylation"),
  cellular_respiration      = c("cellular respiration", "aerobic respiration"),
  electron_transport        = c("electron transport chain",
                                "respiratory electron transport chain",
                                "aerobic electron transport chain"),
  atp_synthesis             = c("ATP synthesis coupled electron transport",
                                "proton motive force-driven ATP synthesis",
                                "mitochondrial ATP synthesis coupled electron transport"),
  mitochondrion_org         = c("mitochondrion organization",
                                "regulation of mitochondrion organization"),
  amino_acid_transport      = c("aromatic amino acid transport", "amino acid transport",
                                "L-alpha-amino acid transmembrane transport"),
  organic_acid_transport    = c("organic anion transport", "organic acid transport",
                                "carboxylic acid transmembrane transport"),
  metal_detoxification      = c("detoxification of inorganic compound",
                                "response to metal ion", "stress response to metal ion"),
  oxygen_oxidative_stress   = c("response to oxygen levels",
                                "response to decreased oxygen levels",
                                "response to oxidative stress"),
  protein_folding           = c("protein refolding", "protein folding"),
  endothelial_migration     = c("endothelial cell migration",
                                "blood vessel endothelial cell migration",
                                "regulation of endothelial cell migration"),
  vascular_morphogenesis    = c("vasculogenesis", "endothelial tube morphogenesis")
)

# EC4 concept groups — confirmed from vascular_EC2_EC4_interesting_nonredundant_GO.R
ec4_concepts <- list(
  calcium_response      = c("response to calcium ion", "calcium ion homeostasis",
                            "intracellular calcium ion homeostasis"),
  metal_ion_response    = c("response to metal ion", "cellular response to metal ion"),
  t_cell_immunity       = c("positive regulation of T cell mediated immunity",
                            "T cell mediated immunity",
                            "regulation of T cell mediated immunity",
                            "positive regulation of adaptive immune response"),
  antigen_presentation  = c("antigen processing and presentation",
                            "antigen processing and presentation of peptide antigen",
                            "antigen processing and presentation via MHC class Ib"),
  wound_response        = c("wound healing", "regulation of response to wounding",
                            "regulation of wound healing",
                            "inflammatory response to wounding"),
  hemostasis            = c("hemostasis", "blood coagulation",
                            "coagulation", "regulation of hemostasis"),
  platelet_activation   = c("platelet activation", "regulation of platelet activation",
                            "platelet aggregation"),
  lps_response          = c("response to molecule of bacterial origin",
                            "response to lipopolysaccharide",
                            "cellular response to lipopolysaccharide"),
  endothelial_migration = c("endothelial cell migration",
                            "blood vessel endothelial cell migration",
                            "regulation of endothelial cell migration"),
  endocytosis           = c("regulation of endocytosis", "receptor-mediated endocytosis"),
  cell_adhesion         = c("cell-substrate adhesion", "homotypic cell-cell adhesion",
                            "regulation of homotypic cell-cell adhesion"),
  ecm_remodeling        = c("extracellular matrix organization",
                            "regulation of extracellular matrix disassembly"),
  vasculature_dev       = c("regulation of vasculature development",
                            "endothelial cell differentiation"),
  apoptotic_signaling   = c("positive regulation of apoptotic signaling pathway",
                            "regulation of apoptotic signaling pathway",
                            "extrinsic apoptotic signaling pathway")
)

df_ec2 <- ego_to_df(ego_ec2)
df_ec4 <- ego_to_df(ego_ec4)

ec2_focus <- pick_first_available(df_ec2, ec2_concepts) %>% filter(p.adjust < 0.05)
ec4_focus <- pick_first_available(df_ec4, ec4_concepts) %>% filter(p.adjust < 0.05)

write_csv(ec2_focus, file.path(data_dir, "EC2_focused_GO_terms.csv"))
write_csv(ec4_focus, file.path(data_dir, "EC4_focused_GO_terms.csv"))

p_go_ec2 <- plot_go_terms_vasc(ec2_focus, "EC2 vs other ECs\nGO biological processes")
p_go_ec4 <- plot_go_terms_vasc(ec4_focus, "EC4 vs other ECs\nGO biological processes")

save_plot(p_go_ec2, "SupplFig11A_GO_EC2", 8.5, 9.0, dir = figures_dir)
save_plot(p_go_ec4, "SupplFig11B_GO_EC4", 8.5, 9.5, dir = figures_dir)


message("Done. Figures written to: ", normalizePath(figures_dir))




















