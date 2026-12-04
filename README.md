# scRNAseq-of-Esr2KO-AppNl-G-F

Analysis code for:

> Ali HG, Demetriou A, Rossiter MP, Varshney M, Lindqvist B, Antonson P, Nilsson P, Nalvarte I. Single-cell analysis reveals sex-specific ERβ regulation of neurovascular protection
> in the *App*<sup>NL-G-F</sup> mouse model of Alzheimer's disease. *Alzheimer's Research & Therapy* (accepted, 2026).

Single-cell RNA sequencing of the hippocampus of male and female *App*<sup>NL-G-F</sup> and
*App*<sup>NL-G-F</sup>/*Esr2*KO mice at six months of age (one pooled library of three mice per
sex and genotype).

## Data
Raw and processed data are available at GEO under accession [GSE350656](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE350656).

## Software
R 4.x, Seurat v5. Additional packages are listed in the header of each script
(harmony, scDblFinder, DoubletFinder, CellChat, clusterProfiler, org.Mm.eg.db, UCell, clustree,
mclust, cluster, msigdbr, ggrastr, ggrepel; optional SeuratWrappers and batchelor for FastMNN).

## Analysis pipeline

| Script | Content |
|---|---|
| 01_load_merge_qc_filter.R | Load Cell Ranger outputs, merge libraries, QC filtering |
| 02_doublet_detection_scDblFinder_DoubletFinder.R | Doublet detection (scDblFinder, DoubletFinder) |
| 03_lognorm_pca_clustering_umap.R | Normalisation, PCA, clustering, UMAP |
| 04_Harmony_integration.R | Harmony integration |
| 05_cluster_annotation.R | Cell-type annotation and cell-type markers (`celltype_markers.csv`) |
| 06_subset_cell_types.R | Cell-type subsets used downstream |
| 07_main_and_supplementary_figures.R | Atlas-level figures (Fig 2, Suppl Figs 5–6) |
| 08–11 | CellChat per group, male and female comparisons, figures (Fig 3, Suppl Fig 7) |
| 12_astrocyte_preprocessing.R | Astrocyte QC, contaminant removal, Harmony, clustering; reactivity scoring (UCell) and cluster-level state assignment |
| 13_astrocyte_DEGs_and_figures.R | Astrocyte DEGs, sex effects, GO and figures (Fig 4, Suppl Figs 8–9) |
| 14_vasculature_preprocessing.R | Vascular cell QC, clustering, annotation |
| 15_vasculature_DEGs_and_figures.R | Vascular DEGs and GO (Fig 5A–D, Suppl Figs 10–11) |
| 16_vasculature_sex_effects_scatter_lollipop.R | Vascular sex effects (Fig 5E–F, Suppl Figs 11–12) |
| 17_Ttr_figures.R | Ttr analyses (Fig 6, Suppl Figs 13–14) |
| 18_estrogen_receptors_ER_targets.R | Esr1, Esr2 and Gper1 detection; estrogen-responsive programmes (Suppl Table S12) |
| 19_Gper1_vasculature.R | Gper1 in vascular subtypes |
| 20_APP_processing_Abeta_degradation.R | APP-processing and Aβ-degradation genes across cell types (Suppl Fig 15, Suppl Table S13) |
| 21_microglia_states.R | Microglia QC, integration benchmark, states and genotype effects (Suppl Fig 16A–F, Suppl Table S14) |
| 22_oligodendrocyte_states.R | Oligodendrocyte-lineage QC, states and genotype effects (Suppl Fig 16G–L, Suppl Table S15) |
| 22a_oligodendrocyte_QC_identity_tests.R | Identity tests for the oligodendrocyte QC clusters (ambient similarity, depth-matched identity, Malat1) |

## How to run
1. Download the Cell Ranger outputs (`filtered_feature_bc_matrix.h5`, one per library) from GEO.
2. Each script starts with `setwd()` and the input paths used on the author's machine
   (`~/Downloads/scRNA/...`). Change these to your own folders before running.
3. Run the scripts in numerical order. 01–06 build the annotated object and the cell-type subsets
   that all later scripts load. 08–11 (CellChat), 12–13 (astrocytes), 14–16 (vasculature) and
   21–22 (microglia, oligodendrocytes) can then be run independently of each other. 17 needs the
   outputs of 12 and 14.
4. Before 21 and 22, copy the two CSV files from `resources/` into `microglia/data/`.
5. Script 05 uses a custom ScType marker database (`custom_ScTypeDB_full4.xlsx`).

## Resources
`resources/` contains the gene lists from Marsh et al. 2022 (Nat Neurosci 25:306,
Supplementary Table 4) used by 21 and 22: the ex vivo activation genes and the microglial
identity genes. 

## Design note
Each sex × genotype group was sequenced as one pooled library of three mice. Cell proportions and
genotype effect sizes are reported descriptively; cell-level P values are not used as evidence of
group differences.
