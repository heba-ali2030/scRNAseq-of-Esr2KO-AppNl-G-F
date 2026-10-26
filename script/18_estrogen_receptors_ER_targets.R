
## Estrogen receptor detection and estrogen-responsive gene programmes
##
## Part 1: Esr1, Esr2 and Gper1 detection (% cells, mean expression) per cell type and group
##         (Supplemental Table S12a).
## Part 2: estrogen-responsive gene programmes, KO - WT difference in mean module score per cell type
##         and sex (Supplemental Table S12b). Two published gene sets:
##           - hippocampal genes induced by the ERbeta agonist DPN, Sarvari et al. 2016 (Table 1)
##           - MSigDB Hallmark ESTROGEN_RESPONSE_EARLY / _LATE, Liberzon et al. 2015
##         Each set is also scored without Ttr, and the Sarvari set without choroid plexus genes.
##         One pooled library per group, so differences are reported as effect sizes without tests.
##
## Input:  data/lognorm_filtmtx.RData  (app_filtered; annotated hippocampal atlas, script 05)
## Output: estrogen_receptors/  (CSV tables, PDF figures)


suppressPackageStartupMessages({
  library(Seurat); library(tidyverse); library(patchwork)
})

# Directories
scrna_dir <- "~/Downloads/scRNA/mHPC_6m_2025/data"
out_dir   <- "~/Downloads/scRNA/mHPC_6m_2025/estrogen_receptors"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

load(file.path(scrna_dir, "lognorm_filtmtx.RData"))   # app_filtered
DefaultAssay(app_filtered) <- "RNA"

# Sex and genotype from group (MWT / MKO / FWT / FKO)
md <- app_filtered@meta.data
app_filtered$sex      <- ifelse(substr(md$group, 1, 1) == "M", "Male", "Female")
app_filtered$genotype <- ifelse(grepl("KO", md$group), "AppNLGF_Esr2KO", "AppNLGF")
app_filtered$group    <- factor(md$group, levels = intersect(c("MWT","MKO","FWT","FKO","M_WT","M_KO","F_WT","F_KO"), unique(as.character(md$group))))

ct_levels <- c("ExN","InN","Astro","Micro","Oligo","OPC","Endo","Mural","Ependy","Fibro")
app_filtered$cell_type_short <- factor(app_filtered$cell_type_short, levels = ct_levels)

# 1) ER detection per cell type x group ==========================================
er_genes <- c("Esr1", "Esr2", "Gper1")             # Gper1: membrane estrogen receptor
er_genes <- er_genes[er_genes %in% rownames(app_filtered)]

expr <- FetchData(app_filtered, vars = c(er_genes, "cell_type_short", "group", "sex", "genotype"))

detect_tbl <- expr %>%
  pivot_longer(all_of(er_genes), names_to = "gene", values_to = "logexpr") %>%
  group_by(gene, cell_type_short, group, sex, genotype) %>%
  summarise(n_cells      = n(),
            pct_detected = 100 * mean(logexpr > 0),
            mean_logexpr = mean(logexpr),
            mean_in_pos  = ifelse(any(logexpr > 0), mean(logexpr[logexpr > 0]), 0),
            .groups = "drop")
write_csv(detect_tbl, file.path(out_dir, "Esr1_Esr2_detection_by_celltype_group.csv"))

# Overall detection per gene and group
detect_overall <- expr %>%
  pivot_longer(all_of(er_genes), names_to = "gene", values_to = "logexpr") %>%
  group_by(gene, group) %>%
  summarise(pct_detected = 100 * mean(logexpr > 0), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = pct_detected)
write_csv(detect_overall, file.path(out_dir, "Esr1_Esr2_detection_overall.csv"))
print(detect_overall)

p_dot <- DotPlot(app_filtered, features = er_genes, group.by = "cell_type_short",
                 split.by = "group", cols = "RdBu") +
  RotatedAxis() + ggtitle("ER subtype expression by cell type and group")
ggsave(file.path(out_dir, "Esr1_Esr2_dotplot_by_group.pdf"), p_dot, width = 9, height = 7)

p_esr1 <- VlnPlot(app_filtered, features = "Esr1", group.by = "cell_type_short",
                  split.by = "sex", pt.size = 0) + ggtitle("Esr1 by cell type and sex")
ggsave(file.path(out_dir, "Esr1_violin_by_sex.pdf"), p_esr1, width = 10, height = 4)

# 2) Estrogen-responsive gene programmes =========================================
# KO - WT difference in mean module score per cell type x sex
app_filtered$sex2 <- ifelse(substr(as.character(app_filtered$group), 1, 1) == "M", "Male", "Female")
app_filtered$geno2 <- ifelse(grepl("KO", as.character(app_filtered$group)), "KO", "WT")
cts <- c("ExN","InN","Astro","Micro","Oligo","OPC","Endo","Mural","Fibro")   # ependymal cells: too few

score_deltas <- function(genes, label) {
  genes <- intersect(genes, rownames(app_filtered))
  sc <- AddModuleScore(app_filtered, features = list(genes), name = "S", assay = "RNA", seed = 1)$S1
  tibble(score = sc, cell_type = as.character(app_filtered$cell_type_short),
         sex = app_filtered$sex2, genotype = app_filtered$geno2) %>%
    dplyr::filter(cell_type %in% cts) %>%
    dplyr::group_by(cell_type, sex) %>%
    dplyr::summarise(delta = mean(score[genotype == "KO"]) - mean(score[genotype == "WT"]), .groups = "drop") %>%
    dplyr::mutate(set = label, n_genes = length(genes))
}

# Sarvari et al. 2016, Table 1 (upregulated, FC > 2.7); rat symbols, current mouse symbols where renamed
sarvari_up <- c("Ttr","Cldn2","Kl","Igfbp2","Scgb1c1","Folr1","Prlr","Sostdc1","Snrpg","Ptgds","Igf2","Mlec",
                "Sec63","Mfrp","Sptbn4","Mdk","Ace","Nectin1","Hnrnpf","Slc13a4","Hist2h2aa3","F5","Gigyf2",
                "Ccar1","Sec3l1","Yipf1","Mllt6","Arhgap32","Rpsa","Tbl1x","Stx6","Kcne2","Pds5b","Klc3","Ssr1",
                "Inpp5f","Phip","Agtpbp1","Hapln2","Fibcd1","Mrps27","Nup58","Baz2b","Adam11","Hk1","Prkag2",
                "Slc9a1","Pcbd2","Gtpbp6","Lrrc4b","Acbd4","Atp5l","Eif3d","Col8a2","Adcyap1r1","Stk25","Pbx1",
                "Pgrmc2","Amt")
cp_genes <- c("Ttr","Cldn2","Kl","Igfbp2","Folr1","Prlr","Sostdc1","Igf2","Mfrp","Ace","Slc13a4","F5","Kcne2","Col8a2")
message("Sarvari genes found: ", sum(sarvari_up %in% rownames(app_filtered)), " / ", length(sarvari_up))

# MSigDB Hallmark estrogen response (mouse orthologs, msigdbr)
m <- tryCatch(msigdbr::msigdbr(species = "Mus musculus", collection = "H"),
              error = function(e) msigdbr::msigdbr(species = "Mus musculus", category = "H"))
hall <- split(m$gene_symbol, m$gs_name)[c("HALLMARK_ESTROGEN_RESPONSE_EARLY", "HALLMARK_ESTROGEN_RESPONSE_LATE")]

sets <- list(
  list(sarvari_up,                               "Hippocampal ER\u03b2-agonist (DPN) induced genes",                      "S\u00e1rv\u00e1ri et al. 2016"),
  list(setdiff(sarvari_up, "Ttr"),               "Hippocampal ER\u03b2-agonist induced genes, without Ttr",               "S\u00e1rv\u00e1ri et al. 2016"),
  list(setdiff(sarvari_up, cp_genes),            "Hippocampal ER\u03b2-agonist induced genes, without choroid plexus genes", "S\u00e1rv\u00e1ri et al. 2016"),
  list(hall[[1]],                                "Hallmark estrogen response, early",                                    "Liberzon et al. 2015"),
  list(hall[[2]],                                "Hallmark estrogen response, late",                                     "Liberzon et al. 2015"),
  list(setdiff(unique(unlist(hall)), "Ttr"),     "Hallmark estrogen response, early + late, without Ttr",                "Liberzon et al. 2015"))

s12 <- purrr::map_dfr(sets, function(x) score_deltas(x[[1]], x[[2]]) %>% dplyr::mutate(source = x[[3]])) %>%
  tidyr::pivot_wider(names_from = sex, values_from = delta) %>%
  dplyr::transmute(gene_set = set, source, genes_scored = n_genes, cell_type,
                   delta_KO_minus_WT_female = round(Female, 4), delta_KO_minus_WT_male = round(Male, 4),
                   opposite_direction = ifelse(Female * Male < 0, "yes", "no"))
write_csv(s12, file.path(out_dir, "SupplTable_S12b_ERtarget_scores.csv"))
print(s12 %>% dplyr::group_by(gene_set) %>%
        dplyr::summarise(opposite_in = paste0(sum(opposite_direction == "yes"), "/", dplyr::n())), width = Inf)

message("Done. Outputs -> ", out_dir)
