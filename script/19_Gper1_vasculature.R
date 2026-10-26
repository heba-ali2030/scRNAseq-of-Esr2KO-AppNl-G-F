
## Gper1 in the vascular subset
##
## Gper1 (GPER, membrane estrogen receptor) across vascular subtypes (EC1-EC4, PC, VSMC, FLC;
## mural = PC + VSMC): detection, mean expression and plots by subtype and group.
##
## Input:  vasculature/data/app_vasc6m_v2.RData  (app_vasc6m, script 14)
## Output: estrogen_receptors/  (CSV tables, PDF figures)


suppressPackageStartupMessages({ library(Seurat); library(tidyverse) })

# Directories
scrna_dir <- "~/Downloads/scRNA/mHPC_6m_2025/vasculature/data"
out_dir   <- "~/Downloads/scRNA/mHPC_6m_2025/estrogen_receptors"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

load(file.path(scrna_dir, "app_vasc6m_v2.RData"))   # app_vasc6m
DefaultAssay(app_vasc6m) <- "RNA"
stopifnot("Gper1" %in% rownames(app_vasc6m))

# Sex, genotype and vascular compartment
g <- app_vasc6m$group
app_vasc6m$sex      <- ifelse(substr(g,1,1)=="M","Male","Female")
app_vasc6m$genotype <- ifelse(grepl("KO", g),"AppNLGF_Esr2KO","AppNLGF")
ct_levels <- c("EC1","EC2","EC3","EC4","PC","VSMC","FLC")
app_vasc6m$celltype <- factor(as.character(app_vasc6m$celltype), levels = ct_levels)
app_vasc6m$compartment <- dplyr::case_when(
  app_vasc6m$celltype %in% c("EC1","EC2","EC3","EC4") ~ "Endothelial",
  app_vasc6m$celltype %in% c("PC","VSMC")             ~ "Mural",
  TRUE                                                ~ "Fibroblast-like")
app_vasc6m$group <- factor(g, levels = intersect(c("MWT","MKO","FWT","FKO","M_WT","M_KO","F_WT","F_KO"), unique(as.character(g))))

# 1) Detection and mean expression ===============================================
d <- FetchData(app_vasc6m, vars = c("Gper1","celltype","compartment","group","sex","genotype"))

by_ct <- d %>% group_by(celltype, compartment) %>%
  summarise(n=n(), pct_detected=100*mean(Gper1>0), mean_logexpr=mean(Gper1), .groups="drop") %>%
  arrange(desc(mean_logexpr))
write_csv(by_ct, file.path(out_dir,"Gper1_by_vascular_celltype.csv"))
print(by_ct)

by_ct_group <- d %>% group_by(celltype, compartment, group, sex, genotype) %>%
  summarise(n=n(), pct_detected=100*mean(Gper1>0), mean_logexpr=mean(Gper1), .groups="drop")
write_csv(by_ct_group, file.path(out_dir,"Gper1_by_vascular_celltype_group.csv"))

# 2) Plots =======================================================================
p1 <- VlnPlot(app_vasc6m, "Gper1", group.by="celltype", pt.size=0) +
  theme(legend.position="none") + ggtitle("Gper1 across vascular subtypes")
ggsave(file.path(out_dir,"Gper1_vln_by_celltype.pdf"), p1, width=6, height=4)

p2 <- DotPlot(app_vasc6m, features="Gper1", group.by="celltype", split.by="group", cols="RdBu") +
  RotatedAxis() + ggtitle("Gper1 by vascular subtype and group")
ggsave(file.path(out_dir,"Gper1_dotplot_by_group.pdf"), p2, width=6, height=6)

red <- if ("umap.harmony" %in% Reductions(app_vasc6m)) "umap.harmony" else Reductions(app_vasc6m)[1]
p3 <- FeaturePlot(app_vasc6m, "Gper1", reduction=red, order=TRUE) + ggtitle("Gper1 (vascular UMAP)")
ggsave(file.path(out_dir,"Gper1_featureplot.pdf"), p3, width=5, height=4)

p4 <- d %>% filter(compartment=="Mural") %>%
  ggplot(aes(group, Gper1, fill=group)) +
  geom_violin(scale="width", trim=TRUE) +
  geom_boxplot(width=0.12, outlier.shape=NA, fill="white") +
  facet_wrap(~celltype) + theme_classic(base_size=10) + theme(legend.position="none") +
  labs(title="Gper1 in mural cells (PC, VSMC) by group", y="Gper1 (log-norm)", x=NULL)
ggsave(file.path(out_dir,"Gper1_mural_by_group.pdf"), p4, width=7, height=4)

# 3) KO vs WT within each sex in mural subtypes (cell-level, descriptive) ========
stat <- d %>% filter(compartment=="Mural") %>% group_by(celltype, sex) %>%
  group_modify(~{
    wt <- .x$Gper1[grepl("WT",.x$group)]; ko <- .x$Gper1[grepl("KO",.x$group)]
    if(length(wt)>2 & length(ko)>2) tibble(p=wilcox.test(ko,wt)$p.value, delta=mean(ko)-mean(wt))
    else tibble(p=NA_real_, delta=NA_real_)
  }) %>% ungroup() %>% mutate(p_adj=p.adjust(p,"BH"))
write_csv(stat, file.path(out_dir,"Gper1_mural_KOvsWT_bysex.csv"))
print(stat, n=Inf)

message("Done. Outputs -> ", out_dir)
