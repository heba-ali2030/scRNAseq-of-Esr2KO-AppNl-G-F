
## Astrocyte state DEGs and manuscript figures
##
## States are taken from 12_astrocyte_preprocessing.R (cluster-based; reactive = the
## high-reactivity cluster at Harmony resolution 0.2).
##
## Produces:
##   Fig 4A      - UMAP astrocyte states
##   Fig 4B      - State marker dot plot
##   Fig 4C      - Homeostatic and reactive proportions per group (separate panels)
##   Fig 4D      - Volcano, reactive astrocytes, KO vs WT
##   Fig 4E      - Volcano, homeostatic astrocytes, KO vs WT
##   Fig 4F      - Focused GO, homeostatic KO-enriched genes
##   Fig 4G/H    - Sex-concordance scatter, reactive (G) and homeostatic (H)
##   Suppl 8A-G  - QC, clusters, states by group, marker feature plots, state volcano, state GO
##   Suppl 9A-C  - Full GO dot plots (reactive KO-up, homeostatic KO-up, homeostatic WT-up)
##   Suppl 9D-G  - Sex-concordant and sex-divergent lollipops (reactive, homeostatic)
##   Assembled Suppl Fig 8 and 9 pages
##
## DE: Wilcoxon rank-sum (Seurat FindMarkers), min.pct = 0.1, logfc.threshold = 0.25,
##     Bonferroni-adjusted P values (Seurat default).
## Sex effects: KO vs WT within each sex; sex-concordant = |delta| < 0.3, |log2FC| > 0.5 in both
##     sexes, same sign; sex-divergent = top 30 genes by |delta log2FC|.
##
## Input:  data/app_astro6m_v2.RData  (from 12_astrocyte_preprocessing.R)
## Output: figures/  (pdf + png, CSV tables)

rm(list = ls(all.names = TRUE))
gc()

set.seed(1)

options(
  max.print = .Machine$integer.max,
  scipen = 999,
  stringsAsFactors = FALSE,
  dplyr.summarise.inform = FALSE
)

# Directories
setwd("~/Downloads/scRNA/mHPC_6m_2025/astrocytes")
data_dir    <- "data"
figures_dir <- "figures"
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)
if ("package:plyr" %in% search()) detach("package:plyr", unload = TRUE)  # plyr masks dplyr verbs

# Libraries
library(Seurat)
library(ggplot2)
library(dplyr)
library(tibble)
library(patchwork)
library(ggrepel)
library(ggrastr)
library(clusterProfiler)
library(org.Mm.eg.db)
options(scipen = 0)

# Arial for all text (titles, axes, legends, gene labels)
update_geom_defaults("text", list(family = "Arial"))
update_geom_defaults(ggrepel::GeomTextRepel,  list(family = "Arial"))
update_geom_defaults(ggrepel::GeomLabelRepel, list(family = "Arial"))
to_arial <- function(p) p & theme(text = element_text(family = "Arial"))

# Load analysis-ready object
load(file.path(data_dir, "app_astro6m_v2.RData"))   # app_astro6m, from 12
DefaultAssay(app_astro6m) <- "RNA"
app_astro6m <- tryCatch(JoinLayers(app_astro6m), error = function(e) app_astro6m)

# sex (M/F) and genotype (WT/KO) coding used in this script
grp <- as.character(app_astro6m$group)
app_astro6m$sex      <- factor(ifelse(substr(grp, 1, 1) == "M", "M", "F"), levels = c("M", "F"))
app_astro6m$genotype <- factor(ifelse(grepl("KO", grp), "KO", "WT"),        levels = c("WT", "KO"))
# cluster-based states and clusters (script 12)
stopifnot(all(c("astro_state_v2", "astro_cluster_v2") %in% colnames(app_astro6m@meta.data)))
app_astro6m$astro_state     <- as.character(app_astro6m$astro_state_v2)
app_astro6m$seurat_clusters <- app_astro6m$astro_cluster_v2
app_astro6m$group    <- factor(app_astro6m$group,
                               levels = c("M_WT", "M_KO", "F_WT", "F_KO"))
app_astro6m$astro_state <- factor(app_astro6m$astro_state,
                                  levels = c("Homeostatic", "Reactive"))
stopifnot(!anyNA(app_astro6m$sex), !anyNA(app_astro6m$genotype), !anyNA(app_astro6m$astro_state))

# nuclei per state x sex x genotype
n_tbl <- as.data.frame(table(state = app_astro6m$astro_state, sex = app_astro6m$sex,
                             genotype = app_astro6m$genotype))
write.csv(n_tbl, file.path(figures_dir, "nuclei_per_state_sex_genotype.csv"), row.names = FALSE)
print(n_tbl)


# ── Shared theme ──────────────────────────────────────────────────────────────
theme_ms <- function(base_size = 7) {
  theme_classic(base_size = base_size) +
    theme(
      text         = element_text(family = "Arial", colour = "black"),
      axis.text    = element_text(colour = "black", size = base_size),
      axis.title   = element_text(colour = "black", size = base_size + 1),
      plot.title   = element_text(face = "bold", hjust = 0, size = base_size + 2),
      legend.position  = "top",
      legend.title     = element_blank(),
      legend.text      = element_text(size = base_size),
      legend.key.size  = unit(0.35, "cm"),
      plot.margin      = margin(4, 4, 4, 4)
    )
}

save_pdf_png <- function(plot, stem, width, height) {
  plot <- to_arial(plot)
  ggsave(file.path(figures_dir, paste0(stem, ".pdf")), plot,
         device = cairo_pdf, width = width, height = height, units = "cm", dpi = 600)
  ggsave(file.path(figures_dir, paste0(stem, ".png")), plot,
         width = width, height = height, units = "cm", dpi = 600, bg = "white")
}

# ── Volcano colour palette ─────────────────────────────────────────────────────
pal_sig <- c(
  "Down in KO"      = "#3E5F8A",
  "Not significant" = "#C9CDD1",
  "Up in KO"        = "#B9413B",
  "Reactive"        = "#B9413B",
  "Homeostatic"     = "#3E5F8A"
)

# ── Volcano theme (Nature style, Arial 7 pt) ───────────────────────────────
theme_volcano <- function(base_size = 7) {
  theme_classic(base_size = base_size) +
    theme(
      text            = element_text(family = "Arial", colour = "black"),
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

# ── DE wrapper ─────────────────────────────────────────────────────────────────
# Wilcoxon rank-sum, logfc.threshold=0.25, min.pct=0.1
run_deg <- function(seurat_obj, group_col, ident_1, ident_2, out_csv,
                    out_dir = figures_dir) {
  Idents(seurat_obj) <- group_col
  deg <- FindMarkers(
    seurat_obj,
    ident.1         = ident_1,
    ident.2         = ident_2,
    assay           = "RNA",
    test.use        = "wilcox",
    logfc.threshold = 0.25,
    min.pct         = 0.1,
    only.pos        = FALSE
  ) |>
    rownames_to_column("gene") |>
    arrange(p_val_adj, desc(abs(avg_log2FC)))
  write.csv(deg, file.path(out_dir, out_csv), row.names = FALSE)
  deg
}

# ── Volcano plot ───────────────────────────────────────────────────────────────
# Points rasterised at dpi=600 (size=0.45, alpha=0.72).
# Labels: top_n genes ranked by abs(log2FC) * -log10(FDR).
volcano_plot <- function(deg, title, subtitle = NULL,
                         up_label = "Up in KO", down_label = "Down in KO",
                         fc_cutoff = 0.5, fdr_cutoff = 0.05,
                         top_n = 40, x_limits = NULL) {
  d <- deg |>
    mutate(
      p_val_adj_plot = pmax(p_val_adj, .Machine$double.xmin),
      status = case_when(
        p_val_adj < fdr_cutoff & avg_log2FC >= fc_cutoff  ~ up_label,
        p_val_adj < fdr_cutoff & avg_log2FC <= -fc_cutoff ~ down_label,
        TRUE ~ "Not significant"
      ),
      label_score = abs(avg_log2FC) * -log10(p_val_adj_plot)
    )
  top_labels <- d |>
    filter(status != "Not significant") |>
    arrange(desc(label_score)) |>
    slice_head(n = top_n)
  p <- ggplot(d, aes(avg_log2FC, -log10(p_val_adj_plot), colour = status)) +
    rasterise(geom_point(size = 0.45, alpha = 0.72), dpi = 600) +
    geom_vline(xintercept = c(-fc_cutoff, fc_cutoff),
               linewidth = 0.25, linetype = "dashed", colour = "grey55") +
    geom_hline(yintercept = -log10(fdr_cutoff),
               linewidth = 0.25, linetype = "dashed", colour = "grey55") +
    geom_text_repel(data = top_labels, aes(label = gene), family = "Arial",
                    size = 2.1, min.segment.length = 0,
                    box.padding = 0.25, segment.size = 0.22,
                    max.overlaps = Inf, colour = "black") +
    scale_colour_manual(values = pal_sig,
                        breaks = c(down_label, "Not significant", up_label)) +
    theme_volcano() + theme(plot.caption = element_text(hjust = 0.5, size = 7)) +
    labs(title = title, subtitle = subtitle,
         caption = paste0("total = ", nrow(d), " variables"),
         x = "Log2 fold change",
         y = expression("-"*log[10]*" (adjusted P value)"))   # quoted minus and literal spaces keep Arial
  if (!is.null(x_limits)) p <- p + coord_cartesian(xlim = x_limits)
  p
}

# ── Volcano save (PDF + PNG) ───────────────────────────────────────────────────
save_volcano <- function(plot, name, width = 8, height = 10,
                         out_dir = figures_dir) {
  plot <- to_arial(plot)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), plot,
         device = cairo_pdf, width = width, height = height, units = "cm")
  ggsave(file.path(out_dir, paste0(name, ".png")), plot,
         device = "png", width = width, height = height,
         units = "cm", dpi = 600, bg = "white")
}


# ── Suppl Fig 8A — QC (no additional filtering) ======================
figS8A <- 
  VlnPlot(app_astro6m, 
          features = c( "nFeature_RNA", 
                        "nCount_RNA", 
                        "percent.mt" ), 
          group.by = "group", 
          pt.size = 0.3, ncol = 3) +
  plot_annotation( title = "Astrocytes – QC metrics (no additional filtering)", 
                   theme = theme(plot.title = element_text(family = "Arial", face = "bold", hjust = 0.5))) 

ggsave(file.path(figures_dir, "SupplFig_S8A_QC_ViolinPlots.pdf"), 
       plot = to_arial(figS8A), device = cairo_pdf, 
       width = 24, height = 18, units = "cm", dpi = 600 )


# ── Suppl Fig 8B — UMAP group by seurat clusters ======================
figS8B <- rasterise(
  DimPlot(
    app_astro6m,
    reduction = "umap.harmony",
    group.by = "seurat_clusters",
    label = FALSE,
    repel = TRUE,
    pt.size = 0.9,
    alpha = 0.85
  ),
  dpi = 600
) +
  theme_ms(base_size = 7) +
  labs(title = "Astrocyte clusters")


save_pdf_png(figS8B, "SupplFig_S8B_Astroclusters_UMAP", 9, 8)


# ── Suppl Fig 8C — UMAP states split by group ======================
Idents(app_astro6m) <- "astro_state"
figS8C <- rasterise(
  DimPlot(
    app_astro6m,
    reduction = "umap.harmony",
    split.by  = "group",
    label     = FALSE,
    pt.size   = 0.7
  ),
  dpi = 600
) +
  scale_color_manual(values = c("Homeostatic" = "#4DBBD5", "Reactive" = "#E64B35")) +   # same state colours as Fig 4A
  theme_ms(base_size = 7) +
  labs(title = "States by group")

save_pdf_png(figS8C, "SupplFig_S8C_split_by_Group_UMAP", 14, 8)


# ── Fig 4A — UMAP coloured by astrocyte state ==========================
fig4A <- rasterise(
  DimPlot(
    app_astro6m,
    reduction = "umap.harmony",
    group.by  = "astro_state",
    label     = FALSE,
    repel = TRUE,
    pt.size   = 0.9,
    alpha     = 0.85
  ),
  dpi = 600
) +
  scale_color_manual(
    values = c("Homeostatic" = "#4DBBD5", "Reactive" = "#E64B35")
  ) +
  theme_ms(base_size = 7) +
  labs(title = "Astrocyte states")

save_pdf_png(fig4A, "Fig4A_AstroState_UMAP", 9, 8)


# ── Fig 4B — DotPlot state markers==============
# Gene panel: https://www.nature.com/articles/s41593-020-0624-8/figures/1

markers_state <- c(
  "Aldh1l1", "Slc1a3", "Glul", "Luzp2", "Slc7a10", "Mfge8",  # pan / homeostatic
  "Gfap", "Id3", "Aqp4",
  "Myoc", "Id1", "Ctsb", "Vim", "Osmr", "Gsn", "Ggta1"         # reactive
)

fig4B <- DotPlot(
  app_astro6m,
  features  = markers_state,
  group.by  = "astro_state",
  dot.scale = 6
) +
  RotatedAxis() +
  theme_ms(base_size = 7) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(title = "Astrocyte identity and reactivity markers", x = NULL, y = NULL)

save_pdf_png(fig4B, "Fig4B_DotPlot_StateMarkers", 18, 8)


# ── Fig 4C — State proportions, homeostatic and reactive in separate panels ==============
# One pooled library per group (3 mice): descriptive, no intervals or tests. Cell numbers on bars.
prop_df <- app_astro6m@meta.data %>%
  dplyr::count(group, sex, genotype, astro_state) %>%
  dplyr::group_by(group) %>%
  dplyr::mutate(total = sum(n), prop = n / total) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(sex_lab = factor(ifelse(sex == "M", "Males", "Females"), levels = c("Males", "Females")),
                geno_lab = factor(ifelse(genotype == "KO", "AppNL-G-F/Esr2KO", "AppNL-G-F"),
                                  levels = c("AppNL-G-F", "AppNL-G-F/Esr2KO")))
write.csv(prop_df, file.path(figures_dir, "Fig4C_StateProportions.csv"), row.names = FALSE)

p_prop <- ggplot(prop_df, aes(x = sex_lab, y = prop, fill = geno_lab)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n), position = position_dodge(width = 0.8), vjust = -0.4, size = 2.2, family = "Arial") +
  facet_wrap(~ astro_state, scales = "free_y") +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = c("AppNL-G-F" = "#C9C9C9", "AppNL-G-F/Esr2KO" = "#4A4A4A"),
                    labels = c("AppNL-G-F" = expression(italic(App)^italic("NL-G-F")),
                               "AppNL-G-F/Esr2KO" = expression(italic(App)^italic("NL-G-F")*"/"*italic(Esr2)*"KO"))) +
  labs(x = NULL, y = "% of astrocytes", fill = NULL) +
  theme_ms() + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))

ggsave(
  file.path(figures_dir, "Fig4C_StateProportions.pdf"),
  plot = to_arial(p_prop),
  device = cairo_pdf,
  width = 10,
  height = 8,
  units = "cm"
)

# ── Suppl Fig 8D — FeaturePlot Astrocyte markers ======================
figS8D_astroMarkers <- rasterise(
  FeaturePlot(
    app_astro6m,
    features = c(
      "Aldh1l1","Slc1a3","Glul","Aqp4",
      "Gfap","Cd44","Serpina3n", "Myoc"
    ),
    reduction = "umap.harmony",
    ncol = 4,
    pt.size = 0.3
  ),
  dpi = 600
) 
figS8D_astroMarkers <- figS8D_astroMarkers +
  plot_annotation(
    title = "Astrocyte identity and reactive markers after cleaning",
    theme = theme(plot.title = element_text(family = "Arial", face = "bold", hjust = 0.5))
  )

ggsave(
  file.path(figures_dir, "SupplFig_S8D_AstroMarkers_PostRemoval.pdf"),
  plot = to_arial(figS8D_astroMarkers),
  device = cairo_pdf,
  width = 28,
  height = 20,
  units = "cm",
  dpi = 600
)



# ── DE analyses =========
astro_state_DE <- run_deg(
  app_astro6m,
  group_col = "astro_state",
  ident_1   = "Reactive",
  ident_2   = "Homeostatic",
  out_csv   = "DEG_Reactive_vs_Homeostatic.csv",
  out_dir   = figures_dir
)

homeo_sub <- subset(app_astro6m, subset = astro_state == "Homeostatic")
deg_homeo <- run_deg(
  homeo_sub,
  group_col = "genotype",
  ident_1   = "KO",
  ident_2   = "WT",
  out_csv   = "DEG_Homeostatic_KO_vs_WT.csv",
  out_dir   = figures_dir
)

reactive_sub <- subset(app_astro6m, subset = astro_state == "Reactive")
deg_reactive <- run_deg(
  reactive_sub,
  group_col = "genotype",
  ident_1   = "KO",
  ident_2   = "WT",
  out_csv   = "DEG_Reactive_KO_vs_WT.csv",
  out_dir   = figures_dir
)

# ── Suppl Fig 8E — Volcano: Reactive vs Homeostatic =============
figS8E <- volcano_plot(
  astro_state_DE,
  title      = "Reactive versus homeostatic astrocytes",
  subtitle   = "Astrocyte state-associated transcriptional shift",
  up_label   = "Reactive",
  down_label = "Homeostatic",
  fc_cutoff  = 0.25,
  top_n      = 20
)
save_volcano(figS8E, "SupplFig8E_Volcano_State", out_dir = figures_dir)

# ── Fig 4D — Volcano: KO vs WT in Reactive astrocytes ===========
fig4D <- volcano_plot(
  deg_reactive,
  title      = "Reactive astrocytes",
  subtitle   = expression(italic(App)^italic("NL-G-F")*"/"*italic(Esr2)*"KO versus "*italic(App)^italic("NL-G-F")),
  up_label   = "Up in KO",
  down_label = "Down in KO",
  fc_cutoff  = 0.5,
  top_n      = 30
)
save_volcano(fig4D, "Fig4D_Volcano_Reactive_KOvsWT", out_dir = figures_dir)

# ── Fig 4E — Volcano: KO vs WT in Homeostatic astrocytes =============
fig4F <- volcano_plot(
  deg_homeo,
  title      = "Homeostatic astrocytes",
  subtitle   = expression(italic(App)^italic("NL-G-F")*"/"*italic(Esr2)*"KO versus "*italic(App)^italic("NL-G-F")),
  up_label   = "Up in KO",
  down_label = "Down in KO",
  fc_cutoff  = 0.5,
  top_n      = 30
)
save_volcano(fig4F, "Fig4E_Volcano_Homeostatic_KOvsWT", out_dir = figures_dir)


# ── Fig 4G/H, Suppl 9D-G — Sex-effect scatter and lollipops ────────────────────────

compute_sex_effects <- function(state) {
  run_sex_de <- function(sex_val) {
    fc_col   <- paste0("fc_",   sex_val)
    padj_col <- paste0("padj_", sex_val)
    sub <- subset(app_astro6m,
                  subset = astro_state == state & sex == sex_val)
    Idents(sub) <- "genotype"
    FindMarkers(sub, ident.1 = "KO", ident.2 = "WT") %>%
      rownames_to_column("gene") %>%
      transmute(gene,
                !!fc_col   := avg_log2FC,
                !!padj_col := p_val_adj)
  }
  deg_F <- run_sex_de("F")
  deg_M <- run_sex_de("M")
  effects <- full_join(deg_F, deg_M, by = "gene") %>%
    mutate(
      delta     = fc_F - fc_M,
      mean_fc   = rowMeans(cbind(fc_F, fc_M), na.rm = TRUE),
      abs_delta = abs(delta)
    )
  
  # Sex-concordant: consistent direction + strong effect in both sexes
  concordant_genes <- effects %>%
    filter(abs(delta) < 0.3, abs(fc_F) > 0.5, abs(fc_M) > 0.5,
           sign(fc_F) == sign(fc_M)) %>%
    arrange(desc(abs(mean_fc))) %>%
    pull(gene)
  
  # Sex-divergent: top 30 genes by absolute sex difference in effect size
  divergent_genes <- effects %>%
    arrange(desc(abs_delta)) %>%
    slice_head(n = 30) %>%
    pull(gene)
  
  effects %>%
    mutate(class = case_when(
      gene %in% concordant_genes            ~ "Sex-concordant",
      gene %in% divergent_genes & delta < 0 ~ "Male-biased divergent",
      gene %in% divergent_genes & delta > 0 ~ "Female-biased divergent",
      TRUE                                  ~ "Other"
    ),
    class = factor(class, levels = c(
      "Sex-concordant", "Male-biased divergent",
      "Female-biased divergent", "Other"
    )))
}

effects_reactive    <- compute_sex_effects("Reactive")
effects_homeostatic <- compute_sex_effects("Homeostatic")

# Save tables for reference
write.csv(effects_reactive,    file.path(figures_dir, "sex_effects_Reactive.csv"),    row.names = FALSE)
write.csv(effects_homeostatic, file.path(figures_dir, "sex_effects_Homeostatic.csv"), row.names = FALSE)

# Sex-stratified genotype effects of the reactive DEGs and Gfap in both states
focus_tbl <- bind_rows(
  effects_reactive    %>% filter(gene %in% c("Apoe","Gfap","Clu","Cpe","Atp1b1","AY036118")) %>% mutate(state = "Reactive"),
  effects_homeostatic %>% filter(gene %in% c("Apoe","Gfap","Clu","Cpe","Atp1b1","AY036118")) %>% mutate(state = "Homeostatic")
) %>% dplyr::select(state, gene, fc_F, padj_F, fc_M, padj_M, delta, class)
write.csv(focus_tbl, file.path(figures_dir, "focus_genes_sex_effects.csv"), row.names = FALSE)
print(focus_tbl)


# Scatter plot function 
focus_genes <- c("Apoe", "Gfap", "Clu", "AY036118", "Ttr")   # always labelled on Fig 4G/H
plot_scatter <- function(effects, state, n_concordant = 15, n_divergent = 15) {
  plot_df <- effects %>% filter(!is.na(fc_F), !is.na(fc_M))
  rho     <- suppressWarnings(
    cor(plot_df$fc_F, plot_df$fc_M, use = "complete.obs", method = "spearman"))
  
  labels <- bind_rows(
    plot_df %>% filter(class == "Sex-concordant") %>%
      arrange(desc(abs(mean_fc))) %>% slice_head(n = n_concordant),
    plot_df %>% filter(grepl("divergent", class)) %>%
      arrange(desc(abs_delta)) %>% slice_head(n = n_divergent),
    plot_df %>% filter(gene %in% focus_genes)
  ) %>% distinct(gene, .keep_all = TRUE) %>%
    mutate(focus = gene %in% focus_genes)
  
  ggplot(plot_df, aes(fc_F, fc_M)) +
    geom_hline(yintercept = 0, linewidth = 0.35, colour = "grey75") +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey75") +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", linewidth = 0.45, colour = "grey45") +
    geom_point(aes(colour = class), alpha = 0.78, size = 1.55) +
    geom_text_repel(
      data = labels, aes(label = gene), family = "Arial",
      colour = "black", size = 3.4,
      max.overlaps = Inf, min.segment.length = 0,
      segment.size = 0.28, box.padding = 0.34, point.padding = 0.18
    ) +
    scale_colour_manual(
      values = c(
        "Sex-concordant"         = "#2E7D32",
        "Male-biased divergent"  = "#B33A3A",
        "Female-biased divergent" = "#D8902F",
        "Other"                  = "#C9C9C9"
      ),
      breaks = c("Sex-concordant", "Male-biased divergent",
                 "Female-biased divergent", "Other")
    ) +
    coord_equal() +
    theme_classic(base_size = 12) +
    labs(
      x        = "Female AppNL-G-F/Esr2KO vs AppNL-G-F (log2FC)",
      y        = "Male AppNL-G-F/Esr2KO vs AppNL-G-F (log2FC)",
      title    = paste0(state, " astrocytes"),
      subtitle = paste0("Spearman rho = ", round(rho, 2))
    )
}

fig4G  <- plot_scatter(effects_reactive,    "Reactive")
figS9E <- plot_scatter(effects_homeostatic, "Homeostatic")

save_pdf_png(fig4G,  "Fig4G_SexConcordance_Reactive_scatter", 16, 15)
save_pdf_png(figS9E, "Fig4H_SexConcordance_Homeostatic_scatter", 16, 15)   # panel 4H


# Lollipop functions 
plot_concordant_lollipop <- function(effects, state, n = 30) {
  d <- effects %>%
    filter(class == "Sex-concordant") %>%
    arrange(desc(abs(mean_fc))) %>%
    slice_head(n = n) %>%
    mutate(gene = reorder(gene, mean_fc))
  
  ggplot(d, aes(mean_fc, gene)) +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey60") +
    geom_segment(aes(x = 0, xend = mean_fc, yend = gene),
                 linewidth = 0.55, colour = "grey60") +
    geom_point(aes(fill = mean_fc > 0), shape = 21, size = 3.1,
               colour = "black", stroke = 0.25) +
    scale_fill_manual(
      values = c("TRUE" = "#2E7D32", "FALSE" = "#3D6FB6"),
      breaks = c("TRUE", "FALSE"),
      labels = c("TRUE" = "Higher in KO", "FALSE" = "Lower in KO"),
      name = NULL                                   # no "mean_fc > 0" legend title
    ) +
    theme_classic(base_size = 10) +
    labs(
      x     = "Mean log2FC across sexes (KO vs WT)",
      y     = NULL,
      title = paste0(state, ": top sex-concordant genes")
    )
}

plot_divergent_lollipop <- function(effects, state, n = 30) {
  d <- effects %>%
    filter(grepl("divergent", class)) %>%
    arrange(desc(abs_delta)) %>%
    slice_head(n = n) %>%
    mutate(gene = reorder(gene, delta))
  
  ggplot(d, aes(delta, gene)) +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey60") +
    geom_segment(aes(x = 0, xend = delta, yend = gene),
                 linewidth = 0.55, colour = "grey60") +
    geom_point(aes(fill = class), shape = 21, size = 3.1,
               colour = "black", stroke = 0.25) +
    scale_fill_manual(values = c(
      "Male-biased divergent"   = "#B33A3A",
      "Female-biased divergent" = "#D8902F"
    ), name = NULL) +                               # no "class" legend title
    theme_classic(base_size = 10) +
    labs(
      x     = "Delta log2FC (Female - Male)",
      y     = NULL,
      title = paste0(state, ": top sex-divergent genes")
    )
}

figS9A <- plot_concordant_lollipop(effects_reactive,    "Reactive")
figS9B <- plot_divergent_lollipop(effects_reactive,     "Reactive")
figS9C <- plot_concordant_lollipop(effects_homeostatic, "Homeostatic")
figS9D <- plot_divergent_lollipop(effects_homeostatic,  "Homeostatic")

save_pdf_png(figS9A, "SupplFig_S9D_Reactive_concordant_lollipop",    16, 20)   # panel 9D
save_pdf_png(figS9B, "SupplFig_S9E_Reactive_divergent_lollipop",     16, 20)   # panel 9E
save_pdf_png(figS9C, "SupplFig_S9F_Homeostatic_concordant_lollipop", 16, 20)   # panel 9F
save_pdf_png(figS9D, "SupplFig_S9G_Homeostatic_divergent_lollipop",  16, 20)   # panel 9G


# ── GO enrichment ==================
# Focused panels (Fig 4E, 4G) =========
# Supplemental panels (Suppl 9A–9C)=====================

library(stringr)
library(forcats)
library(AnnotationDbi)

# ── GO theme  ──────────────────────────────────────────────────────
theme_go <- function(base_size = 8) {
  theme_bw(base_size = base_size) +
    theme(
      text             = element_text(family = "Arial", colour = "black"),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.text        = element_text(colour = "black"),
      axis.title       = element_text(colour = "black"),
      plot.title       = element_text(hjust = 0.5, size = base_size + 0.6),
      legend.title     = element_text(size = base_size),
      legend.text      = element_text(size = base_size - 0.3),
      legend.key.size  = unit(0.34, "cm"),
      plot.margin      = margin(3, 4, 3, 3)
    )
}

# ── Supplemental GO theme ───────
theme_original_supp <- theme(
  text          = element_text(family = "Arial", colour = "black"),
  plot.title    = element_text(hjust = 0.5, size = 7.8),
  axis.text     = element_text(size = 5.4, colour = "black"),
  axis.title    = element_text(size = 6.2, colour = "black"),
  legend.title  = element_text(size = 5.8),
  legend.text   = element_text(size = 5.3),
  legend.key.size = unit(0.22, "cm"),
  plot.margin   = margin(2, 2, 2, 2)
)

# ── Helpers ───────────────────────────────────────────────────────────────────
get_sig_genes <- function(deg, direction, fc_cutoff = 0.5) {
  if (direction == "up") {
    deg %>% filter(p_val_adj < 0.05, avg_log2FC >  fc_cutoff) %>% pull(gene) %>% unique()
  } else {
    deg %>% filter(p_val_adj < 0.05, avg_log2FC < -fc_cutoff) %>% pull(gene) %>% unique()
  }
}

run_GO <- function(gene_symbols, out_csv) {
  if (length(gene_symbols) < 1) return(NULL)
  entrez <- suppressMessages(
    bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  )
  if (nrow(entrez) < 1) return(NULL)
  ego <- enrichGO(
    gene          = entrez$ENTREZID,
    OrgDb         = org.Mm.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
  write.csv(as.data.frame(ego), file.path(figures_dir, out_csv), row.names = FALSE)
  ego
}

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

# ── pick_first_available(): one representative term per concept group ──────────
pick_first_available <- function(df, term_groups) {
  bind_rows(lapply(term_groups, function(terms) {
    df %>%
      filter(Description %in% terms) %>%
      mutate(.rank = match(Description, terms)) %>%
      arrange(.rank, p.adjust, desc(Count)) %>%
      slice_head(n = 1)
  })) %>%
    dplyr::select(-.rank) %>%
    distinct(ID, .keep_all = TRUE)
}

# ── plot_go_terms() ─────────────────────

plot_go_terms <- function(df, title, width_cm, height_cm, wrap_width = 34, base_size = 8) {
  plot_df <- df %>%
    mutate(
      term_label = str_wrap(Description, width = wrap_width),
      term_label = fct_reorder(term_label, GeneRatioValue)
    )
  ggplot(plot_df, aes(GeneRatioValue, term_label, size = Count, colour = p.adjust)) +
    geom_point(alpha = 0.95) +
    scale_colour_gradient(
      low   = "#D95F5F",
      high  = "#3C5488",
      trans = "reverse",
      name  = "p.adjust"
    ) +
    scale_size(range = c(2.0, 5.5), name = "Count") +
    theme_go(base_size = base_size) +
    labs(title = title, x = "GeneRatio", y = NULL)
}

# ── Concept groups for focused panels ─────────────────────────────────────────
reactive_focus_groups <- list(
  amyloid_clearance = c(
    "regulation of amyloid-beta clearance",
    "amyloid-beta clearance"
  ),
  amyloid_fibril = c(
    "regulation of amyloid fibril formation",
    "negative regulation of amyloid fibril formation",
    "amyloid fibril formation"
  ),
  app_amyloid_processing = c(
    "amyloid-beta metabolic process",
    "amyloid precursor protein catabolic process",
    "regulation of amyloid precursor protein catabolic process"
  ),
  inclusion_body = c(
    "regulation of inclusion body assembly",
    "inclusion body assembly"
  ),
  nitric_oxide = c(
    "positive regulation of nitric oxide biosynthetic process",
    "positive regulation of nitric oxide metabolic process"
  ),
  proteolysis = c(
    "positive regulation of proteolysis"
  ),
  glial_activation = c(
    "glial cell activation"
  )
)

homeo_focus_groups <- list(
  vesicle_transport = c(
    "vesicle-mediated transport in synapse"
  ),
  synaptic_vesicle_cycle = c(
    "synaptic vesicle cycle"
  ),
  endocytosis = c(
    "regulation of endocytosis",
    "receptor-mediated endocytosis"
  ),
  synaptic_vesicle_recycling = c(
    "synaptic vesicle recycling",
    "regulation of synaptic vesicle recycling"
  ),
  neurotransmitter = c(
    "neurotransmitter transport"
  ),
  synaptic_plasticity = c(
    "regulation of synaptic plasticity",
    "regulation of synapse structure or activity"
  ),
  app_metabolism = c(
    "amyloid precursor protein metabolic process"
  )
)

# ── Run GO enrichment ─────────────────────────────────────────────────────────
ego_reactive_up <- run_GO(get_sig_genes(deg_reactive, "up"), "GO_KO_up_Reactive.csv")
ego_homeo_up    <- run_GO(get_sig_genes(deg_homeo,    "up"), "GO_KO_up_Homeostatic.csv")
ego_homeo_down  <- run_GO(get_sig_genes(deg_homeo,  "down"), "GO_AppNLGF_up_Homeostatic.csv")

df_reactive_up <- ego_to_df(ego_reactive_up)
df_homeo_up    <- ego_to_df(ego_homeo_up)
df_homeo_down  <- ego_to_df(ego_homeo_down)

# ── Fig 4F — Focused GO: Homeostatic KO-enriched (vesicle trafficking) ================
homeo_focus <- pick_first_available(df_homeo_up, homeo_focus_groups) %>%
  filter(p.adjust < 0.05)

fig4G_go <- plot_go_terms(
  homeo_focus,
  title      = "Focused GO biological processes",
  width_cm   = 8.2,
  height_cm  = 6.0,
  wrap_width = 31,
  base_size  = 8
)
save_pdf_png(fig4G_go, "Fig4F_GO_homeo_focused", 8.2, 6.0)

# ── Suppl 9A–9C — Full GO dotplots (one row, enrichplot::dotplot) ===================
p_reactive_ko <- dotplot(ego_reactive_up, showCategory = 15, font.size = 5.8) +
  ggtitle("Reactive KO-up") +
  theme_original_supp

p_homeo_ko <- dotplot(ego_homeo_up, showCategory = 15, font.size = 5.8) +
  ggtitle("Homeostatic KO-up") +
  theme_original_supp

p_homeo_wt <- dotplot(ego_homeo_down, showCategory = 15, font.size = 5.8) +
  ggtitle("Homeostatic WT-up") +
  theme_original_supp

figS9_go <- p_reactive_ko + p_homeo_ko + p_homeo_wt + plot_layout(nrow = 1)
save_pdf_png(figS9_go, "SupplFig9ABC_GO_dotplots_one_row", 22, 10)

# ── State comparison GO (Suppl 8F / 8G) ======================

ego_state_reactive <- run_GO(get_sig_genes(astro_state_DE, "up"),  "GO_state_Reactive_enriched.csv")
ego_state_homeo    <- run_GO(get_sig_genes(astro_state_DE, "down"), "GO_state_Homeostatic_enriched.csv")

figS8F_go <- dotplot(ego_state_reactive, showCategory = 15, font.size = 5.8) +
  ggtitle("Reactive-enriched") +
  theme_original_supp

figS8G_go <- dotplot(ego_state_homeo, showCategory = 15, font.size = 5.8) +
  ggtitle("Homeostatic-enriched") +
  theme_original_supp

figS8FG_go <- figS8F_go + figS8G_go + plot_layout(nrow = 1)
save_pdf_png(figS8FG_go, "SupplFig8FG_GO_state_comparison", 22, 10)



# ══════════════════════════════════════════════════════════════════════════════
# Assembled supplemental pages (Suppl Fig 8 and 9)
# Uses the panel objects created above; each panel is wrapped so its own layout,
# legends and rasterised layers are kept, and tags A, B, C ... follow the legend order.
# ══════════════════════════════════════════════════════════════════════════════
panel <- function(p) wrap_elements(full = to_arial(p))
tag_theme <- theme(plot.tag = element_text(family = "Arial", face = "bold", size = 10))

## Suppl Fig 8: A QC | B clusters | C states by group | D marker feature plots | E state volcano | F, G state GO
supp8 <- panel(figS8A) /
  (panel(figS8B) | panel(figS8C)) /
  panel(figS8D_astroMarkers) /
  (panel(figS8E) | panel(figS8F_go) | panel(figS8G_go)) +
  plot_layout(heights = c(1, 0.9, 1.3, 1)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_pdf_png(supp8, "SupplFig8_Astrocytes_assembled", 21, 29.7)

## Suppl Fig 9: A-C GO dot plots | D, E reactive lollipops | F, G homeostatic lollipops
supp9 <- (panel(p_reactive_ko) | panel(p_homeo_ko) | panel(p_homeo_wt)) /
  (panel(figS9A) | panel(figS9B)) /
  (panel(figS9C) | panel(figS9D)) +
  plot_layout(heights = c(0.8, 1.2, 1.2)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_pdf_png(supp9, "SupplFig9_Astrocytes_assembled", 21, 29.7)

message("Assembled pages: SupplFig8_Astrocytes_assembled, SupplFig9_Astrocytes_assembled -> ", figures_dir)

