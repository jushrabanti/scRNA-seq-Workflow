

#######################################################################################

### Neutrophil Subset Analysis: Re-integration, QC Filtering and UMAP Re-clustering ###

#######################################################################################



###########   Required Libraries   #######

library(Seurat)
library(matrixStats)
library(dplyr)
library(ggplot2)
library(SingleR)



###########   Load Seurat Object   ###########
##### Data set containing all annotated cell types

rcl_wRBC = readRDS("rcl_wRBC.rds")


###########   Subset Neutrophils   ###########

Idents(rcl_wRBC) = "HPC_labels"
sep_neu = subset(rcl_wRBC, idents = "Neutrophils") 


###########   Split RNA Assay by Sample   ###########    

sep_neu[["RNA"]] = split(sep_neu[["RNA"]], f = sep_neu$orig.ident)

  
###########   Standard Pre-integration Workflow   ###########

neu_stdwf = sep_neu %>%
  NormalizeData() %>%
  FindVariableFeatures(nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA()

ElbowPlot(neu_stdwf, ndims = 50)  

neu_umap_30 = neu_stdwf %>%
 FindNeighbors(dims = 1:30, reduction = "pca") %>%
FindClusters() %>%
RunUMAP(dims = 1:30, reduction = "pca")

DimPlot(neu_umap_30)


###########   Batch Effect Correction Using CCA   ###########

int.neu_dim_30 <- IntegrateLayers(object = neu_umap_30, method = CCAIntegration,
                                  orig.reduction = "pca", new.reduction = "integrated.cca",
                                  verbose = TRUE)

int.neu_dim_30[["RNA"]] <- JoinLayers(int.neu_dim_30[["RNA"]])

int.neu.CCA_30 = int.neu_dim_30 %>%
  FindNeighbors(reduction = "integrated.cca", dims = 1:30) %>%
  FindClusters(resolution = 0.8) %>%
  RunUMAP(dims = 1:30, reduction = "integrated.cca")

DimPlot(int.neu.CCA_30, label = T) +
  ggtitle("Integrated Neutrophils, No. of Dimension 30 & Resolution 0.8")


###########   Removing rRNA-enriched Clusters   ###########

#####           Checking for rRNA   

FeaturePlot(int.neu.CCA_30, features = c("RPS8", "RPS18"), label = T) + 
  ggtitle("Checking the Expression of rRNA")

#### Removing rRNA and noises (Cluster 11, 12, 13)

Idents(int.neu.CCA_30)

Fil_neu = subset(int.neu.CCA_30, idents = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10))

DimPlot(Fil_neu, label = T) 


###########   Re-cluster Neutrophils   ###########

neu_rcl_35_r0.9 = Fil_neu %>%
  FindNeighbors(dims = 1:35, reduction = "integrated.cca") %>%
  FindClusters(resolution = 0.9) %>%
  RunUMAP(dims = 1:35, reduction = "integrated.cca")

DimPlot(neu_rcl_35_r0.9, label = T) +
  ggtitle("UMAP of the Neutrophils")

table(neu_rcl_35_r0.9$seurat_clusters)

saveRDS(neu_rcl_35_r0.9, "neu_rcl_35_r0.9.rds")




