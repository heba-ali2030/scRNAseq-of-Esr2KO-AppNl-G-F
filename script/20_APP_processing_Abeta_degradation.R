
## APP processing, APP trafficking and Abeta degradation genes across hippocampal cell types
##
## Gene groups (primary references in Methods):
##   APP family; alpha-secretases (Kuhn et al. 2010); beta-secretases (Vassar et al. 1999);
##   gamma-secretase complex (Edbauer et al. 2003); APP trafficking (Andersen et al. 2005);
##   Abeta-degrading enzymes (Iwata et al. 2001; Farris et al. 2003); Abeta clearance/binding genes
##   are included in the tables but not in the figures.
##
## Produces:
##   Suppl Fig 15A  - dot plot, genes x cell types (all groups pooled)
##   Suppl Fig 15B  - heat map of KO vs WT log2 fold changes per cell type and sex
##   Detection table per gene x cell type x group (Supplemental Table S13a)
##   KO vs WT log2 fold changes per cell type and sex (Supplemental Table S13b)
##
## Each group is one pooled library (3 mice), so KO vs WT values are effect sizes; genotype
## effects for App, Bace1, Adam10 and Psen1 in individual animals come from qPCR (Suppl Fig 2).
##
## Input:  data/lognorm_filtmtx.RData  (app_filtered; annotated atlas, script 05)
## Output: APP_Abeta/  (CSV tables, PDF/PNG figures)


suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(patchwork) })
if ("package:plyr" %in% search()) detach("package:plyr", unload = TRUE)
set.seed(1)

## --- paths ---------------------------------------------------------------
scrna_dir <- "~/Downloads/scRNA/mHPC_6m_2025/data"
out_dir   <- path.expand("~/Downloads/scRNA/mHPC_6m_2025/APP_Abeta")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

load(file.path(scrna_dir, "lognorm_filtmtx.RData"))   # -> app_filtered
DefaultAssay(app_filtered) <- "RNA"
app_filtered <- tryCatch(JoinLayers(app_filtered), error = function(e) app_filtered)

g <- as.character(app_filtered$group)
app_filtered$sex      <- ifelse(substr(g, 1, 1) == "M", "M", "F")
app_filtered$genotype <- ifelse(grepl("KO", g), "KO", "WT")
app_filtered$group    <- factor(g, levels = intersect(c("M_WT","M_KO","F_WT","F_KO","MWT","MKO","FWT","FKO"), unique(g)))
ct_levels <- c("ExN","InN","Astro","Micro","Oligo","OPC","Endo","Mural","Ependy","Fibro")
app_filtered$cell_type_short <- factor(app_filtered$cell_type_short, levels = ct_levels)

## --- gene panel ---
panel <- tribble(
  ~gene,      ~category,
  "App","APP family", "Aplp1","APP family", "Aplp2","APP family",
  "Adam10","α-secretase", "Adam17","α-secretase",
  "Bace1","β-secretase", "Bace2","β-secretase",
  "Psen1","γ-secretase", "Psen2","γ-secretase", "Ncstn","γ-secretase",
  "Aph1a","γ-secretase", "Aph1b","γ-secretase", "Aph1c","γ-secretase", "Psenen","γ-secretase",
  "Sorl1","APP trafficking", "Sort1","APP trafficking", "Apbb1","APP trafficking",
  "Apba1","APP trafficking", "Apba2","APP trafficking", "Snx27","APP trafficking",
  "Gga1","APP trafficking", "Gga3","APP trafficking", "Itm2b","APP trafficking", "Clstn1","APP trafficking",
  "Mme","Aβ degradation", "Ide","Aβ degradation", "Ece1","Aβ degradation", "Ece2","Aβ degradation",
  "Mmp2","Aβ degradation", "Mmp9","Aβ degradation", "Mmp14","Aβ degradation",
  "Ctsb","Aβ degradation", "Plat","Aβ degradation", "Plau","Aβ degradation", "Ace","Aβ degradation",
  "Apoe","Aβ clearance/binding", "Clu","Aβ clearance/binding", "Lrp1","Aβ clearance/binding",
  "Lrp2","Aβ clearance/binding", "Ldlr","Aβ clearance/binding", "Abca1","Aβ clearance/binding",
  "Abcb1a","Aβ clearance/binding", "Trem2","Aβ clearance/binding", "Tyrobp","Aβ clearance/binding",
  "Cst3","Aβ clearance/binding", "A2m","Aβ clearance/binding"
)
missing <- setdiff(panel$gene, rownames(app_filtered))
if (length(missing)) message("Not in object (skipped): ", paste(missing, collapse = ", "))
panel <- dplyr::filter(panel, gene %in% rownames(app_filtered))
req_cats <- c("APP family", "α-secretase", "β-secretase", "γ-secretase", "APP trafficking", "Aβ degradation")
cat_levels <- unique(panel$category)
safe_name <- function(x) gsub("[^A-Za-z0-9]+", "_", gsub("\u03B1", "alpha", gsub("\u03B2", "beta", gsub("\u03B3", "gamma", x))))
write_csv(panel, file.path(out_dir, "panel_genes.csv"))

## =========================================================================
## 1) Expression by cell type x group (detection and mean)
## =========================================================================
expr <- FetchData(app_filtered, vars = c(panel$gene, "cell_type_short", "group", "sex", "genotype"))
det <- expr %>%
  pivot_longer(all_of(panel$gene), names_to = "gene", values_to = "x") %>%
  dplyr::group_by(gene, cell_type_short, group, sex, genotype) %>%
  dplyr::summarise(n = dplyr::n(), pct_detected = 100 * mean(x > 0), mean_logexpr = mean(x), .groups = "drop") %>%
  dplyr::left_join(panel, by = "gene")
write_csv(det, file.path(out_dir, "panel_detection_by_celltype_group.csv"))

## which cell types express each gene most (all groups pooled)
top_ct <- expr %>%
  pivot_longer(all_of(panel$gene), names_to = "gene", values_to = "x") %>%
  dplyr::group_by(gene, cell_type_short) %>% dplyr::summarise(pct = 100 * mean(x > 0), .groups = "drop") %>%
  dplyr::group_by(gene) %>% dplyr::slice_max(pct, n = 2, with_ties = FALSE) %>%
  dplyr::summarise(top_celltypes = paste0(cell_type_short, " (", round(pct), "%)", collapse = ", "), .groups = "drop") %>%
  dplyr::left_join(panel, by = "gene") %>% dplyr::arrange(factor(category, cat_levels))
write_csv(top_ct, file.path(out_dir, "panel_top_expressing_celltypes.csv"))

## dot plots per category
for (k in cat_levels) {
  gs <- panel$gene[panel$category == k]
  p <- DotPlot(app_filtered, features = gs, group.by = "cell_type_short", split.by = "group", cols = "RdBu") +
    RotatedAxis() + ggtitle(k) + theme(axis.text.y = element_text(size = 7))
  ggsave(file.path(out_dir, paste0("dotplot_", safe_name(k), ".pdf")), p, device = cairo_pdf,
         width = 4 + 0.45 * length(gs), height = 9)
}

## =========================================================================
## 1b) Pooled dot plot: genes (grouped by category) x cell types, all groups pooled
## =========================================================================
dot_pooled <- function(cats, stem, width) {
  feats <- lapply(cats, function(k) panel$gene[panel$category == k]); names(feats) <- cats
  p <- DotPlot(app_filtered, features = feats, group.by = "cell_type_short", dot.scale = 4) +
    scale_colour_gradient(low = "grey88", high = "#2B2F8F", name = "Average\nexpression") +
    guides(size = guide_legend(title = "% expressing")) +
    labs(x = NULL, y = NULL) +
    theme(text = element_text(family = "Arial", size = 7),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 6),
          axis.text.y = element_text(size = 7), strip.text = element_text(size = 6, angle = 0),
          legend.title = element_text(size = 6), legend.text = element_text(size = 6),
          strip.clip = "off",                                   # keep full category names (α-/β-secretase)
          panel.spacing.x = unit(0.4, "cm"), plot.margin = margin(10, 6, 4, 6))
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, device = cairo_pdf, width = width, height = 8, units = "cm")
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = width, height = 8, units = "cm", dpi = 600, bg = "white")
}
dot_pooled(req_cats, "SupplFig15A_APP_Abeta_dotplot", 20)
dot_pooled(cat_levels, "SupplFig_APP_Abeta_dotplot_with_clearance", 24)

## =========================================================================
## 1c) Detection table (% cells with >=1 transcript) per gene x cell type x group
## =========================================================================
grp_lv <- levels(app_filtered$group)
det_tbl <- det %>% dplyr::mutate(cnt = pct_detected / 100 * n) %>%
  dplyr::group_by(category, gene, cell_type_short) %>%
  dplyr::summarise(dplyr::across(c(n, cnt), sum), .groups = "drop") %>%
  dplyr::mutate(pct_all_groups = round(100 * cnt / n, 2)) %>% dplyr::select(-cnt, -n) %>%
  dplyr::left_join(det %>% dplyr::select(gene, cell_type_short, group, pct_detected) %>%
                     dplyr::mutate(pct_detected = round(pct_detected, 2), group = paste0("pct_", group)) %>%
                     tidyr::pivot_wider(names_from = group, values_from = pct_detected),
                   by = c("gene", "cell_type_short")) %>%
  dplyr::left_join(det %>% dplyr::select(gene, cell_type_short, group, n) %>%
                     dplyr::mutate(group = paste0("n_cells_", group)) %>%
                     tidyr::pivot_wider(names_from = group, values_from = n),
                   by = c("gene", "cell_type_short")) %>%
  dplyr::mutate(in_figure = category %in% req_cats) %>%
  dplyr::arrange(factor(category, cat_levels), factor(gene, panel$gene), cell_type_short) %>%
  dplyr::rename(cell_type = cell_type_short)
write_csv(det_tbl, file.path(out_dir, "SupplTable_APP_Abeta_detection.csv"))

## =========================================================================
## 2) Esr2KO vs App^NL-G-F within each cell type x sex (panel genes only)
## =========================================================================
min_cells <- 20
de <- list()
for (ct in ct_levels) for (sx in c("M", "F")) {
  cells <- colnames(app_filtered)[app_filtered$cell_type_short %in% ct & app_filtered$sex == sx]
  if (!length(cells)) next
  sub <- subset(app_filtered, cells = cells)
  n_ko <- sum(sub$genotype == "KO"); n_wt <- sum(sub$genotype == "WT")
  if (n_ko < min_cells || n_wt < min_cells) { message("skip ", ct, "-", sx, " (KO ", n_ko, ", WT ", n_wt, ")"); next }
  Idents(sub) <- "genotype"
  r <- tryCatch(FindMarkers(sub, ident.1 = "KO", ident.2 = "WT", features = panel$gene,
                            logfc.threshold = 0, min.pct = 0, verbose = FALSE),
                error = function(e) NULL)
  if (is.null(r) || !nrow(r)) next
  de[[paste(ct, sx)]] <- r %>% rownames_to_column("gene") %>%
    dplyr::mutate(cell_type = ct, sex = sx, n_KO = n_ko, n_WT = n_wt,
                  fdr_panel = p.adjust(p_val, "BH"))
}
de_tbl <- bind_rows(de) %>% dplyr::left_join(panel, by = "gene") %>%
  dplyr::select(category, gene, cell_type, sex, avg_log2FC, pct.1, pct.2, p_val, fdr_panel, n_KO, n_WT)
write_csv(de_tbl, file.path(out_dir, "panel_KOvsWT_by_celltype_sex.csv"))

## 2b) Suppl Fig 15B - heat map of KO vs WT log2FC, effect sizes only (one pooled library per group)
hm15 <- de_tbl %>% dplyr::filter(category %in% req_cats) %>%
  dplyr::mutate(sex_lab = ifelse(sex == "M", "M", "F"),
                col = factor(paste(cell_type, sex_lab), levels = as.vector(t(outer(ct_levels, c("M", "F"), paste)))),
                gene = factor(gene, levels = rev(panel$gene)),
                category = factor(category, levels = req_cats),
                lfc = pmax(pmin(avg_log2FC, 2), -2),
                lfc = ifelse(pmax(pct.1, pct.2) >= 0.10, lfc, NA))   # grey = detected in <10% of cells in both groups
p15b <- ggplot(hm15, aes(col, gene, fill = lfc)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-2, 2),
                       na.value = "grey85", name = "log2FC\nKO vs WT") +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") +
  theme_minimal(base_size = 7) +
  theme(text = element_text(family = "Arial"),
        axis.text.x = element_text(angle = 60, hjust = 1, size = 6),
        axis.text.y = element_text(face = "italic", size = 6), panel.grid = element_blank(),
        strip.text.y = element_text(angle = 0, hjust = 0, size = 6), strip.clip = "off",
        legend.title = element_text(size = 6), legend.text = element_text(size = 6)) +
  labs(x = NULL, y = NULL)
ggsave(file.path(out_dir, "SupplFig15B_APP_Abeta_KOvsWT_heatmap.pdf"), p15b, device = cairo_pdf, width = 14, height = 14, units = "cm")
ggsave(file.path(out_dir, "SupplFig15B_APP_Abeta_KOvsWT_heatmap.png"), p15b, width = 14, height = 14, units = "cm", dpi = 600, bg = "white")

message("Done. Outputs -> ", out_dir)
