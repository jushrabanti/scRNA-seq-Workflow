

################################################################################

############       Build UMAP for Non-neutrophil Immune Cells       ############

################################################################################




###########   Load Required Libraries   ###########


library(Seurat)
library(matrixStats)
library(dplyr)
library(ggplot2)
library(SingleR)
library(SeuratExtend)



###########   Load Seurat Object (RBC Removed)   ########### 

int_wRBC = readRDS("int_wRBC_excluding_cl_9_10.rds")


###########   Subset Non-Neutrophil Immune Cells   ###########

#####   Separate clusters and retain non-neutrophil immune cells 

### Separate the clusters

Imm_cl = subset(int_wRBC, idents = c(6, 8, 11, 12, 14, 17)) 
Imm_cl$seurat_clusters = droplevels(Imm_cl$seurat_clusters)

### Separate non-neutrophil immune cells

Idents(Imm_cl) = "HPC_labels"

Imm_cells = subset(Imm_cl, idents = c("B_cell", "DC", "Macrophage",
                                      "Monocyte", "NK_cell", "T_cells"))


###########   Integrate Non-Neutrophil Immune Cells   ###########

### Split assay by sample

Imm_cells[["RNA"]] = split(
  Imm_cells[["RNA"]],
  f = Imm_cells$orig.ident
)

### Preprocessing: Normalization, HVG selection, scaling and PCA

Other_Imm_stdwf = Imm_cells %>%
  NormalizeData() %>%
  FindVariableFeatures(nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA()

### CCA-based layer integration 

Int_Other_Imm_30 <- IntegrateLayers(object = Other_Imm_stdwf, method = CCAIntegration,
                                    orig.reduction = "pca", new.reduction = "integrated.cca",
                                    verbose = TRUE)

### re-join layers after integration

Int_Other_Imm_30[["RNA"]] <- JoinLayers(Int_Other_Imm_30[["RNA"]])

### UMAP embedding 

int.CCA_30_0.7 = Int_Other_Imm_30 %>%
  FindNeighbors(reduction = "integrated.cca", dims = 1:30) %>%
  FindClusters(resolution = 0.7) %>%
  RunUMAP(dims = 1:30, reduction = "integrated.cca")


### Visualization of UMAP by cluster and cell-type

DimPlot(int.CCA_30_0.7, label = T) + DimPlot(int.CCA_30_0.7, label = T, group.by = "HPC_labels") 



###########   Rename Monocyte/Macrophage Clusters   ###########

Idents(int.CCA_30_0.7)

int.CCA_30_0.7$Renamed_cl = ifelse(int.CCA_30_0.7$seurat_clusters == 4, "Monocytes",
                            ifelse(int.CCA_30_0.7$seurat_clusters == 2, "M2 Macrophages (Transitioning)",
                            ifelse(int.CCA_30_0.7$seurat_clusters == 1, "M1 Macrophages",
                            ifelse(int.CCA_30_0.7$seurat_clusters == 10, "M2b Macrophages",
                            ifelse(int.CCA_30_0.7$seurat_clusters == 11, "M2d (TAM) Macrophages",
                            ifelse(int.CCA_30_0.7$seurat_clusters == 6, "M2a Macrophages",
                            ifelse(int.CCA_30_0.7$seurat_clusters == 8, "B_cell",
                            ifelse(int.CCA_30_0.7$seurat_clusters == 12, "DC",
                            int.CCA_30_0.7$HPC_labels))))))))

DimPlot(int.CCA_30_0.7, group.by = "Renamed_cl")


###########   Rename CD4 and CD8 T cell Clusters   ###########

######   Customize SingleR Reference (Utilizing fine labels)   

HPCA = celldex::HumanPrimaryCellAtlasData()

unique(HPCA$label.main)
table(HPCA$label.fine)

colData(HPCA)$custom_label <- ifelse(HPCA$label.fine %in% c("T_cell:CD4+", "T_cell:CD4+_central_memory", 
                                                            "T_cell:CD4+_effector_memory", "T_cell:CD4+_Naive"), "T_cell:CD4+",
                              ifelse(HPCA$label.fine %in% c("T_cell:CD8+", "T_cell:CD8+_Central_memory", 
                                                            "T_cell:CD8+_effector_memory", "T_cell:CD8+_effector_memory_RA", "T_cell:CD8+_naive"), "T_cell:CD8+",
                              HPCA$label.main))

###   Remove SingleR reference cells labeled as "T-cells"

HPCA <- HPCA[, HPCA$custom_label != "T_cells"]

#####   Annotate non-neutrophil immune cells by SingleR custom labels 

non_imm_HPCA = SingleR(test = as.SingleCellExperiment(int.CCA_30_0.7),
                       ref = HPCA, label = HPCA$custom_label)

int.CCA_30_0.7$HPCA_custom = non_imm_HPCA$labels

#####  Rename T cells as CD4 and CD8 T cells by custom SingleR labels

Idents(int.CCA_30_0.7) = "Renamed_cl"

int.CCA_30_0.7$Renamed_cl = ifelse(int.CCA_30_0.7$Renamed_cl == "T_cells", int.CCA_30_0.7$HPCA_custom,
                                  int.CCA_30_0.7$Renamed_cl)

DimPlot(int.CCA_30_0.7, group.by = "Renamed_cl", label = T)

###########   Final Non-Neutrophil Seurat Object (Filtered)  ###########  

int.CCA_30_0.7 = subset(int.CCA_30_0.7, idents = c("T_cells", "M2 Macrophages (Transitioning)",
                "DC", "NK_cell", "M2a Macrophages", "Monocytes", "M2b Macrophages",
                "M1 Macrophages", "B_cell", "M2d (TAM) Macrophages"))

saveRDS(int.CCA_30_0.7, "Non_neutro_seurat.object")

