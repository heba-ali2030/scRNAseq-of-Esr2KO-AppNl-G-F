# 10_cellchat_manuscript_figures.R

# Final CellChat manuscript figures

# 0) Setup ================================================

library(CellChat)
library(patchwork)
library(ggplot2)

setwd("~/Downloads/scRNA/mHPC_6m_2025/cellchat")
working_dir <- getwd()

figures_dir <- "figures_manuscript"
dir.create(figures_dir, showWarnings = FALSE)

data_dir <- "data"

# 1) Load precomputed CellChat objects =====================

# Male
cellchat_mwt <- readRDS(file.path(data_dir, "cellchat_mwt.rds"))
cellchat_mko <- readRDS(file.path(data_dir, "cellchat_mko.rds"))

object.list_male <- list(MWT = cellchat_mwt, MKO = cellchat_mko)
cellchat_male <- mergeCellChat(object.list_male, add.names = names(object.list_male))

# Female
cellchat_fwt <- readRDS(file.path(data_dir, "cellchat_fwt.rds"))
cellchat_fko <- readRDS(file.path(data_dir, "cellchat_fko.rds"))

object.list_female <- list(FWT = cellchat_fwt, FKO = cellchat_fko)
cellchat_female <- mergeCellChat(object.list_female, add.names = names(object.list_female))

# Combined list for all groups
object.list_all <- list(
  MWT = cellchat_mwt,
  MKO = cellchat_mko,
  FWT = cellchat_fwt,
  FKO = cellchat_fko
)

cellchat_all <- mergeCellChat(object.list_all, add.names = names(object.list_all))

# 2) Define final pathway panels ===========================

# MAIN pathways (vasculature + astrocytes)
pathways.main <- c(
  "PTN",
  "NOTCH",
  "VEGF",
  "PDGF",
  "APP",
  "ApoE",
  "PSAP", 
  "NRG",
  "CSF", 
  "FLRT",
  "VTN",
  "PECAM1",
  "COLLAGEN", 
  "CX3C"
)


pathways.main2 <- c(
  "PTN",
  "NOTCH",
  "VEGF",
  "PDGF",
  "APP",
  "ApoE",
  "PSAP", #main
  "PECAM1",
  "ESAM",
  "LAMININ",
  "COLLAGEN",
  "FN1",
  "CLDN",
  "ICAM" ,# pathways.vascular_support
  "CX3C",
  "CCL",
  "GRN",
  "IGF",
  "CD39" # pathways.astro_immune
)


pathways.main <- c(
  "CSF",
  "CCL",
  "CX3C",
  "C3",
  "APP",
  "ApoE",
  "TGFb", 
  "CD39",
  "GRN", 
  "SPP1"
)


# 3) Main figure - male ===================================

### Figure 4A — Global communication strength =======

pA1 <- compareInteractions(cellchat_male, group = c(1, 2))
pA2 <- compareInteractions(cellchat_male, group = c(1, 2), measure = "weight")
pA <- pA1 + pA2

ggsave(
  file.path(figures_dir, "Fig4A_GlobalCommunication_Male.pdf"),
  plot = pA,
  width = 10, height = 8
)

### Figure 4A — Global communication strength male and female =======
gg1 <- compareInteractions(cellchat_all, show.legend = FALSE, group = c(1, 2, 3, 4))
gg2 <- compareInteractions(cellchat_all, show.legend = FALSE, group = c(1, 2, 3, 4), measure = "weight")
pA <- gg1 + gg2

ggsave(
  file.path(figures_dir, "Fig4A_GlobalCommunication_MaleFemale.pdf"),
  plot = pA,
  width = 10, height = 8
)

### Figure 4B — Centrality scatter (endothelial hub collapse) ======

object.list_male <- lapply(object.list_male, netAnalysis_computeCentrality)

pB <- wrap_plots(
  lapply(names(object.list_male), function(nm) {
    netAnalysis_signalingRole_scatter(
      object.list_male[[nm]],
      title = nm
    )
  })
)

ggsave(
  file.path(figures_dir, "Fig4B_CentralityScatter_Male.pdf"),
  plot = pB,
  width = 14, height = 8
)

### Figure 4B — Same x and y axis manually =====

library(CellChat)
library(ggplot2)
library(patchwork)

# 1) Compute centrality (required)
object.list_male <- lapply(object.list_male, netAnalysis_computeCentrality)

# 2) Build plots
p_mwt <- netAnalysis_signalingRole_scatter(object.list_male$MWT, title = "MWT")
p_mko <- netAnalysis_signalingRole_scatter(object.list_male$MKO, title = "MKO")

# 3) Compute shared axis limits from the plotted data (most robust)
#    This reads the x/y ranges from the ggplot build so it matches what the function actually uses.
b_mwt <- ggplot_build(p_mwt)
b_mko <- ggplot_build(p_mko)

# layer 1 is the points layer in this plot; use [[1]] safely 
x_all <- c(b_mwt$data[[1]]$x, b_mko$data[[1]]$x)
y_all <- c(b_mwt$data[[1]]$y, b_mko$data[[1]]$y)

x_lim <- c(0, max(x_all, na.rm = TRUE) * 1.05)
y_lim <- c(0, max(y_all, na.rm = TRUE) * 1.05)

# 4) Apply fixed axes
p_mwt_fix <- p_mwt + coord_cartesian(xlim = x_lim, ylim = y_lim)
p_mko_fix <- p_mko + coord_cartesian(xlim = x_lim, ylim = y_lim)

pB <- p_mwt_fix + p_mko_fix

# 5) SHOW in RStudio (important!)
print(pB)

# 6) SAVE to Illustrator-friendly PDF (important: print() inside pdf device)
pdf("CentralityScatter_Male_fixedAxes.pdf", width = 14, height = 8, useDingbats = FALSE)
print(pB)
dev.off()

### Figure 4C — Focused pathway ranking =======

pC <- rankNet(
  cellchat_male,
  mode = "comparison",
  measure = "weight",
  signaling = pathways.main,
  stacked = TRUE,
  do.stat = TRUE
)

ggsave(
  file.path(figures_dir, "Fig4C_PathwayRanking_Male.pdf"),
  plot = pC,
  width = 10, height = 8
)

### Figure 4D — Endothelium ↔ Astrocyte communication =====

pD <- netVisual_bubble(
  cellchat_male,
  signaling = pathways.main,
  sources.use = c("Endo", "Astro", "Mural"),
  targets.use = c("Astro", "Endo", "Mural", "Micro", "Oligo", "OPC", "ExN", "InN"),
  comparison = c(1, 2),
  remove.isolate = TRUE,
  angle.x = 90
)

ggsave(
  file.path(figures_dir, "Fig4D_EndoAstro_Bubble_Male.pdf"),
  plot = pD,
  width = 18, height = 12
)


### Figure 4E — Signaling pathways network =====

#### MWT ===========
pdf(
  file = file.path(figures_dir, "Fig4E_MWT_PTN_PSAP_APP_PDGF_circle.pdf"),
  width = 16,
  height = 8,
  useDingbats = FALSE
)

par(mfrow = c(1, 4), cex = 1.4, lwd = 1.8, xpd = TRUE)

pathways.show <- c("PTN", "PSAP", "APP", "PDGF")

for (pw in pathways.show) {
  netVisual_aggregate(
    cellchat_mwt,
    signaling = pw,
    layout = "circle",
    edge.width.max = 5,
    arrow.size = 0.3,
    color.use = NULL,
    sources.use = NULL,
    targets.use = NULL,
    idents.use = NULL,
    signaling.name = pw
  )
}
dev.off()

#### MKO ===========
pdf(
  file = file.path(figures_dir, "Fig4E_MKO_PTN_PSAP_APP_PDGF_circle.pdf"),
  width = 16,
  height = 8,
  useDingbats = FALSE
)

par(mfrow = c(1, 4), cex = 1.4, lwd = 1.8, xpd = TRUE)

for (pw in pathways.show) {
  netVisual_aggregate(
    cellchat_mko,
    signaling = pw,
    layout = "circle",
    edge.width.max = 5,
    arrow.size = 0.3,
    color.use = NULL,
    sources.use = NULL,
    targets.use = NULL,
    idents.use = NULL,
    signaling.name = pw
  )
}
dev.off()

# 4) Supplementary figure - female =========================

### FigSA — Get number of interaction, individual cells =======

weight.max <- getMaxWeight(object.list_all, attribute = c("idents", "count"))

pdf(
  file = file.path(figures_dir, "FigS_CirclePlot_NumberInteractions_AllGroups.pdf"),
  width = 14,
  height = 7,
  useDingbats = FALSE
)

par(mfrow = c(2, 2), xpd = TRUE)

for (i in seq_along(object.list_all)) {
  netVisual_circle(
    object.list_all[[i]]@net$count,
    weight.scale = TRUE,
    label.edge = FALSE,
    edge.weight.max = weight.max[2],
    edge.width.max = 8,
    arrow.size = 0.03,
    title.name = paste0("Number of interactions - ", names(object.list_all)[i])
  )
}
dev.off()

### FigSA — Global communication strength =======

sA1 <- compareInteractions(cellchat_female, group = c(1, 2))
sA2 <- compareInteractions(cellchat_female, group = c(1, 2), measure = "weight")
sA <- sA1 + sA2

ggsave(
  file.path(figures_dir, "FigSA_GlobalCommunication_Female.pdf"),
  plot = sA,
  width = 10, height = 8
)

### FigSB — Centrality scatter =======

object.list_female <- lapply(object.list_female, netAnalysis_computeCentrality)

sB <- wrap_plots(
  lapply(names(object.list_female), function(nm) {
    netAnalysis_signalingRole_scatter(
      object.list_female[[nm]],
      title = nm
    )
  })
)

ggsave(
  file.path(figures_dir, "FigSB_CentralityScatter_Female.pdf"),
  plot = sB,
  width = 14, height = 8
)

### FigSB — Same x and y axis manually =====
library(CellChat)
library(ggplot2)
library(patchwork)

# 1) Compute centrality (required)
object.list_female <- lapply(object.list_female, netAnalysis_computeCentrality)

# 2) Build plots
p_fwt <- netAnalysis_signalingRole_scatter(object.list_female$FWT, title = "FWT")
p_fko <- netAnalysis_signalingRole_scatter(object.list_female$FKO, title = "FKO")

# 3) Compute shared axis limits from the plotted data (most robust)
#    This reads the x/y ranges from the ggplot build so it matches what the function actually uses.
b_fwt <- ggplot_build(p_fwt)
b_fko <- ggplot_build(p_fko)

# layer 1 is the points layer in this plot; use [[1]] safely
x_all <- c(b_fwt$data[[1]]$x, b_fko$data[[1]]$x)
y_all <- c(b_fwt$data[[1]]$y, b_fko$data[[1]]$y)

x_lim <- c(0, max(x_all, na.rm = TRUE) * 1.05)
y_lim <- c(0, max(y_all, na.rm = TRUE) * 1.05)

# 4) Apply fixed axes
p_fwt_fix <- p_fwt + coord_cartesian(xlim = x_lim, ylim = y_lim)
p_fko_fix <- p_fko + coord_cartesian(xlim = x_lim, ylim = y_lim)

pB <- p_fwt_fix + p_fko_fix

# 5) SHOW in RStudio (important!)
print(pB)

# 6) SAVE to Illustrator-friendly PDF (important: print() inside pdf device)
pdf("CentralityScatter_Female_fixedAxes.pdf", width = 14, height = 8, useDingbats = FALSE)
print(pB)
dev.off()

### FigSC — Focused pathway ranking =====

pC <- rankNet(
  cellchat_female,
  mode = "comparison",
  measure = "weight",
  signaling = pathways.main,
  stacked = TRUE,
  do.stat = TRUE
)

ggsave(
  file.path(figures_dir, "FigSC_PathwayRanking_Female.pdf"),
  plot = pC,
  width = 10, height = 8
)

### FigSD — Endothelium ↔ Astrocyte communication =====

sD <- netVisual_bubble(
  cellchat_female,
  signaling = pathways.main,
  sources.use = c("Endo", "Astro", "Mural"),
  targets.use = c("Astro", "Endo", "Mural", "Micro", "Oligo", "OPC", "ExN", "InN"),
  comparison = c(1, 2),
  remove.isolate = TRUE,
  angle.x = 90
)

ggsave(
  file.path(figures_dir, "FigSD_EndoAstro_Bubble_Female.pdf"),
  plot = sD,
  width = 18, height = 12
)


### FigSE — Signaling pathways network =====

#### FWT ===========
pdf(
  file = file.path(figures_dir, "FigSE_FWT_PTN_PSAP_APP_PDGF_circle.pdf"),
  width = 16,
  height = 8,
  useDingbats = FALSE
)

par(mfrow = c(1, 4), cex = 1.4, lwd = 1.8, xpd = TRUE)

for (pw in pathways.show) {
  netVisual_aggregate(
    cellchat_fwt,
    signaling = pw,
    layout = "circle",
    edge.width.max = 5,
    arrow.size = 0.3,
    color.use = NULL,
    sources.use = NULL,
    targets.use = NULL,
    idents.use = NULL,
    signaling.name = pw
  )
}
dev.off()

#### FKO ===========
pdf(
  file = file.path(figures_dir, "FigSE_FKO_PTN_PSAP_APP_PDGF_circle.pdf"),
  width = 16,
  height = 8,
  useDingbats = FALSE
)

par(mfrow = c(1, 4), cex = 1.4, lwd = 1.8, xpd = TRUE)

for (pw in pathways.show) {
  netVisual_aggregate(
    cellchat_fko,
    signaling = pw,
    layout = "circle",
    edge.width.max = 5,
    arrow.size = 0.3,
    color.use = NULL,
    sources.use = NULL,
    targets.use = NULL,
    idents.use = NULL,
    signaling.name = pw
  )
}
dev.off()

# 5) Optional separate bubble plots ========================

## Male
cellchat_mwt@idents <- factor(
  cellchat_mwt@idents,
  levels = c("Astro", "Endo", "Mural", "Micro", "Oligo", "OPC", "ExN", "InN")
)

cellchat_mko@idents <- cellchat_mwt@idents

pD_MWT <- netVisual_bubble(
  cellchat_mwt,
  signaling = pathways.main,
  sources.use = c("Endo", "Astro"),
  targets.use = c("Astro", "Endo", "Mural", "Micro", "Oligo", "OPC", "ExN", "InN"),
  remove.isolate = TRUE,
  angle.x = 90
)

ggsave(
  file.path(figures_dir, "Fig4D_EndoAstro_Bubble_MWT.pdf"),
  plot = pD_MWT,
  width = 14,
  height = 10
)

pD_MKO <- netVisual_bubble(
  cellchat_mko,
  signaling = pathways.main,
  sources.use = c("Endo", "Astro"),
  targets.use = c("Astro", "Endo", "Mural", "Micro", "Oligo", "OPC", "ExN", "InN"),
  remove.isolate = TRUE,
  angle.x = 90
)

ggsave(
  file.path(figures_dir, "Fig4D_EndoAstro_Bubble_MKO.pdf"),
  plot = pD_MKO,
  width = 14,
  height = 10
)

(pD_MWT + pD_MKO) +
  plot_annotation(tag_levels = "A")

(pD_MWT + pD_MKO) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave(
  file.path(figures_dir, "Fig4D_EndoAstro_Bubble_MWT_vs_MKO.pdf"),
  width = 18,
  height = 10
)

# 6) APP signaling role networks ===========================

### MWT
cellchat_mwt <- netAnalysis_computeCentrality(cellchat_mwt, slot.name = "netP")
pdf(
  file.path(figures_dir, "APP_SignalingRoleNetwork_MWT.pdf"),
  width = 8,
  height = 3,
  useDingbats = FALSE
)
netAnalysis_signalingRole_network(
  cellchat_mwt,
  signaling = "APP",
  width = 8,
  height = 2.5,
  font.size = 10
)
dev.off()

### MKO
cellchat_mko <- netAnalysis_computeCentrality(cellchat_mko, slot.name = "netP")
pdf(
  file.path(figures_dir, "APP_SignalingRoleNetwork_MKO.pdf"),
  width = 8,
  height = 3,
  useDingbats = FALSE
)
netAnalysis_signalingRole_network(
  cellchat_mko,
  signaling = "APP",
  width = 8,
  height = 2.5,
  font.size = 10
)
dev.off()

### FWT
cellchat_fwt <- netAnalysis_computeCentrality(cellchat_fwt, slot.name = "netP")
pdf(
  file.path(figures_dir, "APP_SignalingRoleNetwork_FWT.pdf"),
  width = 8,
  height = 3,
  useDingbats = FALSE
)
netAnalysis_signalingRole_network(
  cellchat_fwt,
  signaling = "APP",
  width = 8,
  height = 2.5,
  font.size = 10
)
dev.off()

### FKO
cellchat_fko <- netAnalysis_computeCentrality(cellchat_fko, slot.name = "netP")
pdf(
  file.path(figures_dir, "APP_SignalingRoleNetwork_FKO.pdf"),
  width = 8,
  height = 3,
  useDingbats = FALSE
)
netAnalysis_signalingRole_network(
  cellchat_fko,
  signaling = "APP",
  width = 8,
  height = 2.5,
  font.size = 10
)
dev.off()




