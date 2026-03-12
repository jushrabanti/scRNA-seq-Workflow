

#####################################################################################

##########  Batch Correction, UMAP Generation, Annotation & RBC Filtering  ##########

#####################################################################################



##########   Load Required Libraries   #############

library(Seurat)
library(matrixStats)
library(dplyr)
library(ggplot2)
library(SingleR)
library(scCustomize)


##########   Load Merged Samples (QC Completed)   ##########

Merged_Samples = readRDS("Merged_Filtered_12.samples.rds")



##########   Run Standard Seurat Workflow & Generate UMAP   ##########

Merged_Samples_sw = Merged_Samples %>%
  NormalizeData() %>%
  FindVariableFeatures(nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA()

ElbowPlot(Merged_Samples_sw, ndims = 50) 

Merged_Samples_UMAP = Merged_Samples_sw %>%
  FindNeighbors(dims = 1:30, reduction = "pca") %>%
  FindClusters(cluster.name = "unintegrated_clusters") %>%
  RunUMAP(dims = 1:30, reduction = "pca", umap.method = "uwot", metric = "cosine")



##########   Perform CCA Integration For Batch Correction   ##########

int.obj <- IntegrateLayers(object = Merged_Samples_UMAP, method = CCAIntegration,
      orig.reduction = "pca", new.reduction = "integrated.cca",
                        verbose = TRUE)

int.obj[["RNA"]] <- JoinLayers(int.obj[["RNA"]])

int.obj.CCA = int.obj %>%
  FindNeighbors(reduction = "integrated.cca", dims = 1:35) %>%
  FindClusters(resolution = 1) %>%
  RunUMAP(dims = 1:35, reduction = "integrated.cca")



##########   Annotate Cells by SingleR   ##########

HPC = celldex::HumanPrimaryCellAtlasData()

HPC_int.obj.CCA = SingleR(test = as.SingleCellExperiment(int.obj.CCA),
                         ref = HPC, labels = HPC$label.main)

int.obj.CCA$HPC_labels = HPC_int.obj.CCA$labels



##########   Identify & Remove RBC Clusters   ##########

#####   Examine expression of RBC marker genes

FeaturePlot(int.obj.CCA, features = c("HBA1","HBA2", "HBM", "HBB"), label = T)
Percent_Expressing(int.obj.CCA, features = c("HBA1","HBA2", "HBM", "HBB"))

#####   Remove RBC-enriched clusters

int_wRBC = subset(int.obj.CCA, idents = c(0, 1, 2, 3, 4, 5, 6, 7, 8,
                                          11, 12, 13, 14, 15, 16, 17, 18))

saveRDS(int_wRBC, "int_wRBC.rds")



##########   Re-cluster After RBC Removal   ##########

rcl_wRBC = int_wRBC %>%
  FindNeighbors(dims = 1:35, reduction = "integrated.cca") %>%
  FindClusters() %>%
  RunUMAP(dims = 1:35, reduction = "integrated.cca")

(DimPlot(rcl_wRBC, label = T) +
  ggtitle("UMAP of Reclustered Cells With Default Resolution")) 

(DimPlot(rcl_wRBC, group.by = "HPC_labels") +
  ggtitle("UMAP of Different Cell Types After Removing Noises") + scale_fill_hue())

saveRDS(rcl_wRBC, "rcl_wRBC.rds")
